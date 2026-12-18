import ast
import unittest
import warnings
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
    gene_carriers,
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

    def test_workbook_counts_distinct_heterozygous_sites_per_proband(self):
        calls = [
            {"P": "1/1:20", "parent": "0/1:8"},
            {"P": "1|1:30"},
            {"P": "0/0:14", "Q": "0/1:10"},
            {"P": "./.:.", "Q": "0/2:12"},
        ]
        frame = pd.DataFrame({"merged2": [str(row) for row in calls]}).assign(
            chrom="X", pos=[1, 2, 3, 4], ref="A", alts="C,G"
        )
        self.assertEqual(
            calculate_gene_proband_stats(frame, {"P", "Q"}, {"P"}, True),
            (2, 2, 1, 2),
        )
        frame.loc[3, "pos"] = 3
        self.assertEqual(
            calculate_gene_proband_stats(frame, {"P", "Q"}, {"P"}, True),
            (2, 1, 0, 2),
        )

    def test_families_and_alleles_are_distinct_from_site_and_proband_counts(self):
        rows = pd.DataFrame([
            ("A", 1, "0/1", "2|0"),
            ("A", 1, "0/1", "2|0"),
            ("A", 2, "1/0", "0/0"),
            ("A", 3, "./.", "0/."),
        ], columns=["SYMBOL", "pos", "P1", "P2"]).assign(chrom="1", ref="A", alts="C,G")
        second = rows.iloc[:1].assign(P1="0/0", P2="./.", P3="1|2")
        reference = rows.assign(P1="0/0", P2="1/.", parent="1/1")
        by_gene = gene_carriers({"F1": rows, "F2": second, "F3": reference}, {"P1", "P2", "P3"})
        gene = by_gene["A"]
        self.assertEqual(gene.probands, {"P1", "P2", "P3"})
        self.assertEqual(gene.families, {"F1", "F2"})
        self.assertEqual(len(gene.sites), 3)
        self.assertEqual(gene.alleles, {
            ("1", "1", "A", "C"), ("1", "1", "A", "G"), ("1", "2", "A", "C"),
        })
        self.assertEqual(gene.genotype_counts(set(), False), (0, 4, 1, 0))

    def test_distinct_heterozygous_sites_ignore_phase_and_exclude_homozygotes(self):
        frame = family_frame("P1", [
            ("A", 1, "0/1"), ("A", 2, "0/1"), ("A", 3, "1|0"),
            ("B", 4, "2/2"), ("B", 5, "1/2"),
            ("C", 6, "0|2"), ("C", 6, "0|2"),
        ])
        frame.loc[6, "alts"] = "G,T"
        _, stats, _, _ = self.summarize({"F1": frame})
        self.assertEqual(stats["A"]["n_comp_het_probands"], 1)
        self.assertEqual(stats["B"]["n_comp_het_probands"], 0)
        self.assertEqual(stats["B"]["n_hom_probands"], 1)
        self.assertEqual(stats["B"]["n_het_probands"], 1)
        self.assertEqual(stats["C"]["n_comp_het_probands"], 0)
        self.assertEqual(stats["C"]["n_unique_variants"], 2)

    def test_workbook_uses_ped_sample_columns_even_without_html_raw_fields(self):
        rows = pd.DataFrame([
            ("A", 1, "DP:GT", "12:2/2"), ("A", 2, "GT:DP", "0|2:9"),
            ("A", 3, "DP:GT", "15:1|2"), ("A", 4, "GT", "1/."),
        ], columns=["Gene", "pos", "FORMAT", "P1"]).assign(chrom="1", ref="A", alts="C,G")
        _, stats, _, _ = self.summarize({"F1": rows})
        self.assertEqual(stats["A"]["n_het_probands"], 2)
        self.assertEqual(stats["A"]["n_hom_probands"], 1)
        self.assertEqual(stats["A"]["n_unique_variants"], 4)
        self.assertEqual(stats["A"]["n_unique_alleles"], 4)
        self.assertEqual(stats["A"]["n_families"], 1)

    def test_recurrence_resolves_alleles_before_comparing_distinct_families(self):
        first = family_frame("P1", [("A", 1, "0/1"), ("A", 2, "1/2"), ("A", 3, "0/1"),
                                    ("A", 4, "0/1"), ("A", 5, "0/1"), ("A", 6, "0/1")])
        first["Sibling"] = "0/1"
        second = family_frame("P2", [("A", 1, "0/2"), ("A", 2, "2|1"), ("A", 3, "2|0"),
                                     ("A", 4, "1"), ("A", 5, "1/."), ("A", 6, "1/3")])
        second["alts"] = ["C,G", "C,G", "G,C", "C", "C,G", "C,G"]
        third = family_frame("P3", [("A", 4, "0/1")])
        _, stats, _, _ = self.summarize(
            {"F1": first, "F2": second, "F3": third}, proband_ids={"P1", "Sibling", "P2", "P3"}
        )
        # Two ALTs recur at 2, C recurs at 3 and C occurs in all three families at 4.
        self.assertEqual(stats["A"]["n_recurrent"], 4)

    def test_combined_rows_keep_sample_text_and_count_recurrent_alleles_per_gene(self):
        original = {family: frame.copy() for family, frame in self.sheets.items()}
        variants, stats, genes, missing = self.summarize(self.sheets)
        self.assertEqual((genes, missing), (3, ""))
        self.assertEqual(variants["Gene"].tolist(), ["B", "A", "A", "B", "C"])
        self.assertEqual(ast.literal_eval(variants.loc[0, "merged2"]), {"P1": "1/1:20"})
        self.assertEqual(variants.loc[0, "merged_proband_columns"], "<b>P1</b>: 1/1<br>DP 20")
        self.assertNotIn("P1%raw", variants)
        self.assertNotIn("P2", variants)
        for family, frame in self.sheets.items():
            pd.testing.assert_frame_equal(frame, original[family])
        self.assertEqual(stats["A"]["total_n_variants"], 2)
        self.assertEqual(stats["A"]["n_recurrent"], 0)
        self.assertEqual(stats["B"]["n_recurrent"], 1)
        self.assertEqual(stats["B"]["n_chrX_hemizygotes"], 1)
        self.assertEqual(stats["C"]["gene_length"], 0)
        self.assertEqual(stats["C"]["n_het_probands"], 1)
        self.assertEqual(stats["B"]["n_families"], 2)
        self.assertEqual(stats["B"]["n_unique_variants"], 1)
        self.assertEqual(stats["B"]["n_unique_alleles"], 1)
        self.assertEqual(stats["C"]["n_clinvar_pathogenic"], 0)

    def test_fragmented_annotations_preserve_sample_order_and_both_cohorts_without_warnings(self):
        sheets = {}
        for i, (family, frame) in enumerate(self.sheets.items(), 1):
            # Alternate dtypes in separately allocated blocks as in wide VEP sheets.
            fields = [
                pd.Series([j if j % 2 else f"CSQ{j}"] * len(frame), name=f"VEP_{j}")
                for j in range(180)
            ]
            frame = frame.assign(Dad="Reference", **{"Dad%raw": "0/0:33"})
            sheets[family] = pd.concat([frame, *fields], axis=1)
            sheets[family].index = [i] * len(frame)
        with TemporaryDirectory() as directory, warnings.catch_warnings():
            warnings.simplefilter("error", pd.errors.PerformanceWarning)
            variants, stats, subset, _ = generate_per_gene_df(
                sheets, ["F2"], Path(directory) / "wide.xlsx", summarize=self.summarize,
            )
        self.assertEqual(variants.undiagnosed_variant.tolist(), [False] * 3 + [True] * 2)
        self.assertEqual(stats.n_recurrent.tolist(), [0, 1, 0])
        self.assertEqual(stats.n_recurrent_undiagnosed.tolist(), [0, 0, 0])
        self.assertEqual(variants.VEP_178.tolist(), ["CSQ178"] * 5)
        self.assertEqual(variants.VEP_179.tolist(), [179] * 5)
        self.assertEqual(subset.merged2.tolist(), variants.merged2.tolist()[-2:])
        self.assertEqual(ast.literal_eval(subset.merged2.iloc[-1]), {"P2": "0/2:20", "Dad": "0/0:33"})
        self.assertEqual(subset.merged_proband_columns.iloc[0], "<b>P2</b>: 0/1<br>DP 20 <b>Dad</b>: Reference")

    def test_clinvar_counts_distinct_sites_with_exact_pathogenic_labels(self):
        first = family_frame("P1", [("A", pos, "0/1") for pos in range(1, 7)])
        first["Clinical Significance"] = [
            " Pathogenic ", "likely_pathogenic", "Pathogenic / Likely_pathogenic",
            "conflicting_interpretations_of_pathogenicity", "not pathogenic", None,
        ]
        second = family_frame("P2", [("A", 1, "0/1"), ("A", 7, "0/1"), ("B", 1, "0/1")])
        second["Clinical Significance"] = [
            "pathogenic", "pathogenic&likely_pathogenic", "Likely pathogenic",
        ]
        with TemporaryDirectory() as directory:
            output = Path(directory) / "genes.xlsx"
            generate_per_gene_df({"F1": first, "F2": second}, ["F1"], output, summarize=self.summarize)
            genes = pd.read_excel(output, index_col="Gene")
        self.assertEqual(genes["n_clinvar_pathogenic"].to_dict(), {"A": 4, "B": 1})
        self.assertEqual(genes["n_clinvar_pathogenic_undiagnosed"].to_dict(), {"A": 3, "B": 0})

    def test_clinvar_accepts_original_column_name(self):
        self.sheets["F1"]["CLIN_SIG"] = ["pathogenic", ".", "benign"]
        _, stats, _, _ = self.summarize(self.sheets)
        self.assertEqual(stats["B"]["n_clinvar_pathogenic"], 1)
        self.assertEqual(stats["A"]["n_clinvar_pathogenic"], 0)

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
        self.assertEqual(stats["A"]["mean_go_enrichment"], 0.5)
        self.assertIsNone(stats["C"]["mean_go_enrichment"])
        self.assertAlmostEqual(stats["B"]["mean_go_enrichment"], 0.6)
        self.assertEqual(stats["C"]["f_enrichment"], "")
        self.assertEqual(missing, "UC")
        _, without_go, _, missing = self.summarize(self.sheets)
        self.assertEqual(without_go["A"]["mean_go_enrichment"], "N/A")
        self.assertEqual(missing, "")

    def test_de_novo_counts_distinct_sites_and_calls_in_each_family_selection(self):
        pedigree = pd.DataFrame(
            [
                ("F1", "P1", "D1", "M1", 2), ("F1", "D1", "0", "0", 1),
                ("F1", "M1", "0", "0", 1), ("F2", "P2", "D2", "M2", 2),
                ("F2", "D2", "0", "0", 1), ("F2", "M2", "0", "0", 1),
            ],
            columns=["family_id", "individual_id", "father_id", "mother_id", "affected"],
        )
        # The B site is de novo in both families. A is inherited, and C has a missing parent call.
        for number, sheet in enumerate(self.sheets.values(), start=1):
            for parent in (f"D{number}", f"M{number}"):
                sheet[parent] = "Reference"
                sheet[f"{parent}%raw"] = "0/0:20"
        self.sheets["F1"].loc[1, "M1%raw"] = "0/1:20"
        self.sheets["F2"].loc[1, "D2%raw"] = "./.:."
        self.sheets["F1"] = pd.concat([self.sheets["F1"], self.sheets["F1"].iloc[:1]])
        with TemporaryDirectory() as directory:
            output = Path(directory) / "genes.xlsx"
            generate_per_gene_df(
                self.sheets, ["F1"], output, summarize=partial(self.summarize, pedigree=pedigree)
            )
            genes = pd.read_excel(output, index_col="Gene")
        self.assertEqual(genes["n_de_novo_variants"].to_dict(), {"A": 0, "B": 1, "C": 0})
        self.assertEqual(genes["n_de_novo_calls"].to_dict(), {"A": 0, "B": 2, "C": 0})
        self.assertEqual(genes["n_de_novo_variants_undiagnosed"].tolist(), [0, 1, 0])
        self.assertEqual(genes["n_de_novo_calls_undiagnosed"].tolist(), [0, 1, 0])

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
        self.assertEqual(frame["n_families_undiagnosed"].tolist(), [1, 1, 0])
        self.assertEqual(frame["n_unique_variants_undiagnosed"].tolist(), [1, 1, 0])
        self.assertEqual(frame["n_unique_alleles_undiagnosed"].tolist(), [1, 1, 0])
        self.assertEqual(frame["n_recurrent"].tolist(), [0, 1, 0])
        self.assertEqual(frame["n_recurrent_undiagnosed"].tolist(), [0, 0, 0])
        self.assertEqual(frame["shared_gene_z.xlsx"].tolist(), [True, False, False])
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
            self.assertTrue(pd.read_excel(
                Path(directory) / "genes.xlsx", sheet_name="Candidate_genes_undiagnosed"
            ).empty)
        self.assertFalse(variants["undiagnosed_variant"].any())
        self.assertFalse(any(column.endswith("_undiagnosed") for column in frame))
        self.assertEqual(subset.shape, (0, 0))
        self.assertEqual(list(subset_frame), ["Gene"])
        self.assertTrue(subset_frame.empty)

    def test_selected_families_without_retained_sites_still_get_zero_counts(self):
        sheets = {"F1": self.sheets["F1"].iloc[:0], "F2": self.sheets["F2"]}
        with TemporaryDirectory() as directory:
            output = Path(directory) / "genes.xlsx"
            generate_per_gene_df(sheets, ["F1"], output, summarize=self.summarize)
            stats = pd.read_excel(output, index_col="Gene")
        self.assertEqual(stats["n_families"].tolist(), [1, 1])
        self.assertEqual(stats["n_families_undiagnosed"].tolist(), [0, 0])

    def test_empty_sheets_do_not_load_reference_databases(self):
        with (
            patch.object(reference_data, "load_gene_map", side_effect=AssertionError),
            patch.object(reference_data, "load_uniprot_db", side_effect=AssertionError),
            patch.object(reference_data, "load_x_genes", side_effect=AssertionError),
        ):
            variants, stats, count, missing = concatenate_dfs({"F": pd.DataFrame()}, [], [])
        self.assertEqual(list(variants), ["Gene"])
        self.assertEqual((stats, count, missing), ({}, 0, ""))
