import ast
import unittest
from functools import partial
from pathlib import Path
from tempfile import TemporaryDirectory
from unittest.mock import patch

import pandas as pd
from openpyxl import load_workbook

from vase_ui import reference_data
from vase_ui.gene_statistics import (
    calculate_gene_proband_stats,
    concatenate_dfs,
    generate_per_gene_df,
    get_go_enrichments,
)


def family_frame(sample, rows):
    """Construct the paired display and raw fields produced by report preparation."""
    frame = pd.DataFrame(rows, columns=["Gene", "pos", "GT"])
    calls = frame.pop("GT")
    frame["chrom"] = "X"
    frame["ref"] = "A"
    frame["alts"] = "C,G"
    frame[sample] = calls + "<br>DP 20"
    frame[f"{sample}%raw"] = calls + ":20"
    return frame


class GeneStatisticsTests(unittest.TestCase):
    def setUp(self):
        self.sheets = {
            "F1": family_frame("P1", [("B", 1, "1/1"), ("A", 2, "0/1"), ("A", 2, "./.")]),
            "F2": family_frame("P2", [("B", 1, "0/1"), ("C", 3, "0/2")]),
        }
        self.summarize = partial(
            concatenate_dfs,
            proband_ids={"P1", "P2"},
            male_probands={"P1"},
            x_genes={"B"},
            gene_map={"A": "UA", "B": "UB", "C": "UC"},
            uniprot_db={
                "UA": {"gene_name": "Protein A", "length": 100},
                "UB": {"gene_name": "Protein B", "length": 200},
            },
        )

    def test_workbook_counts_literal_genotypes_and_repeated_proband_keys(self):
        calls = [
            {"P": "1/1:20", "parent": "0/1:8"},
            {"P": "1|1:30"},
            {"P": "0/0:14", "Q": "0/1:10"},
            {"P": "./.:.", "Q": "0/2:12"},
        ]
        frame = pd.DataFrame({"merged2": [str(row) for row in calls]})
        self.assertEqual(
            calculate_gene_proband_stats(frame, {"P", "Q"}, {"P"}, True),
            (1, 1, 4, 1),
        )

    def test_combined_rows_keep_sample_text_and_count_recurrent_sites_per_gene(self):
        variants, stats, genes, missing = self.summarize(self.sheets)
        self.assertEqual((genes, missing), (3, ""))
        self.assertEqual(variants["Gene"].tolist(), ["B", "A", "A", "B", "C"])
        self.assertEqual(ast.literal_eval(variants.loc[0, "merged2"]), {"P1": "1/1:20"})
        self.assertEqual(variants.loc[0, "merged_proband_columns"], "<b>P1</b>: 1/1<br>DP 20")
        self.assertNotIn("P1%raw", variants)
        self.assertNotIn("P2", variants)
        self.assertIn("merged2", self.sheets["F1"])
        self.assertEqual(stats["A"]["total_n_variants"], 2)
        self.assertEqual(stats["A"]["n_recurrent"], 1)
        self.assertEqual(stats["B"]["n_recurrent"], 1)
        self.assertEqual(stats["B"]["n_chrX_hemizygotes"], 1)
        self.assertEqual(stats["C"]["gene_length"], 0)
        self.assertEqual(stats["C"]["n_het_probands"], 0)

    def test_first_go_match_zero_missing_and_unsupplied_scores(self):
        scores = pd.DataFrame({
            "Key": ["UB", "UA", "UA", None],
            "F_enrichment_norm": [0.3, 0, 1, 1],
            "P_enrichment_norm": [0.6, 0.6, 1, 1],
            "C_enrichment_norm": [0.9, 0.9, 1, 1],
        }, index=[1, 4, 1, 3])
        self.assertEqual(get_go_enrichments("UA", scores), (0, 0.6, 0.9, None))
        self.assertEqual(get_go_enrichments(None, scores), ("", "", "", None))
        _, stats, _, missing = self.summarize(self.sheets, go_enrichments_df=scores)
        self.assertEqual(stats["A"]["mean_go_enrichment"], 0)
        self.assertAlmostEqual(stats["B"]["mean_go_enrichment"], 0.6)
        self.assertEqual(stats["C"]["f_enrichment"], "")
        self.assertEqual(missing, "UC")
        _, without_go, _, missing = self.summarize(self.sheets)
        self.assertEqual(without_go["A"]["mean_go_enrichment"], "N/A")
        self.assertEqual(missing, "")

    def test_workbook_interleaves_subset_counts_and_appends_peer_columns(self):
        with TemporaryDirectory() as directory:
            output = Path(directory) / "genes.xlsx"
            variants, frame, subset, subset_frame = generate_per_gene_df(
                self.sheets, ["F1"], output,
                {"z.xlsx": {"A": 1}, "a.xlsx": {"B": 1}}, summarize=self.summarize,
            )
            book = load_workbook(output, read_only=True)
            try:
                header, *rows = list(book.active.values)
            finally:
                book.close()
        self.assertEqual(header, tuple(frame.columns))
        self.assertEqual(header[-2:], ("n_isec_z.xlsx", "n_isec_a.xlsx"))
        self.assertEqual([row[0] for row in rows], ["A", "B", "C"])
        self.assertEqual([row[-2:] for row in rows], [(1, 0), (0, 1), (0, 0)])
        self.assertEqual(frame["total_n_variants_undiagnosed"].tolist(), [2, 1, 0])
        for column in header:
            if column.endswith("_undiagnosed"):
                self.assertEqual(header[header.index(column) - 1], column.removesuffix("_undiagnosed"))
        self.assertNotIn("gene_length_undiagnosed", header)
        self.assertEqual(subset["Gene"].tolist(), ["B", "A", "A"])
        self.assertEqual(subset_frame["Gene"].tolist(), ["A", "B"])
        # The B site is shared, but only the row with the selected sample text matches.
        self.assertEqual(variants["undiagnosed_variant"].tolist(), [True, True, True, False, False])

    def test_unmatched_family_ids_keep_the_empty_subset_frames(self):
        with TemporaryDirectory() as directory:
            variants, frame, subset, subset_frame = generate_per_gene_df(
                self.sheets, ["absent"], Path(directory) / "genes.xlsx", summarize=self.summarize
            )
        self.assertNotIn("undiagnosed_variant", variants)
        self.assertFalse(any(column.endswith("_undiagnosed") for column in frame))
        self.assertEqual(subset.shape, (0, 0))
        self.assertEqual(subset_frame.shape, (0, 0))

    def test_empty_sheets_do_not_load_reference_databases(self):
        with (
            patch.object(reference_data, "load_gene_map", side_effect=AssertionError),
            patch.object(reference_data, "load_uniprot_db", side_effect=AssertionError),
            patch.object(reference_data, "load_x_genes", side_effect=AssertionError),
        ):
            variants, stats, count, missing = concatenate_dfs({"F": pd.DataFrame()}, [], [])
        self.assertEqual(list(variants), ["Gene"])
        self.assertEqual((stats, count, missing), ({}, 0, ""))
