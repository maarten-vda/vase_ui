"""Endpoint and Excel tests for offline phenotype comparisons."""

from functools import partial
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest
from unittest.mock import patch

import pandas as pd
from openpyxl import load_workbook

import run_vase_ui
from vase_ui import phenotypes, reference_data
from vase_ui.gene_statistics import concatenate_dfs, generate_per_gene_df


class PhenotypeTests(unittest.TestCase):
    def setUp(self):
        folder = TemporaryDirectory()
        self.addCleanup(folder.cleanup)
        self.root = Path(folder.name)
        self.tsv = self.root / "phenotypes.tsv"
        self.tsv.write_text(
            "participant_id\thpo_id\n"
            "001\tHP:0000001\n001\tHP:0000002\n001\tHP:0000002\n"
            "002\tHP:0000002\n002\tHP:0000003\n"
            "003\tHP:0000004\nparent\tHP:0000002\n", encoding="utf-8-sig"
        )

    def test_ids_repeated_annotations_and_exact_term_similarity(self):
        profiles = phenotypes.load_phenotypes(self.tsv)
        self.assertEqual(profiles["001"], {"HP:0000001", "HP:0000002"})
        profiles.pop("parent")
        self.assertEqual(list(phenotypes.phenotype_pairs(profiles)), [
            ("001", "002", 1 / 3), ("001", "003", 0), ("002", "003", 0),
        ])
        self.assertEqual(phenotypes.phenotype_summary(profiles), (3, 1 / 9))
        self.assertEqual(phenotypes.phenotype_summary({"001": profiles["001"]}), (0, None))

    def test_headers_and_invalid_rows(self):
        for content, message in [
            ("person\tterm\n", "participant_id and hpo_id"),
            ("participant_id\thpo_id\n\tHP:0000001\n", "line 2"),
            ("participant_id\thpo_id\n001\n", "line 2"),
            ("participant_id\thpo_id\n001\tbad_id\n", "line 2"),
        ]:
            self.tsv.write_text(content)
            with self.subTest(content=content), self.assertRaisesRegex(ValueError, message):
                phenotypes.load_phenotypes(self.tsv)

    def test_workbook_only_counts_phenotyped_carriers_and_splits_pair_tabs(self):
        dfs = {
            "F1": pd.DataFrame([
                ("A", 1, "0/1", "0/0"), ("A", 2, "0/2", "0/0"), ("B", 3, "0/1", "0/0")
            ], columns=["Gene", "pos", "001", "002"]),
            "F2": pd.DataFrame([
                ("A", 4, "1/2", "0/1"), ("B", 5, "./.", "0/1"),
            ], columns=["Gene", "pos", "002", "004"]),
            "F3": pd.DataFrame({"Gene": ["A"], "pos": [6], "003": ["2|2"]}),
        }
        for family, frame in dfs.items():
            dfs[family] = frame.assign(chrom="1", ref="A", alts="T,C", FORMAT="GT", parent="0/1")
        summarize = partial(
            concatenate_dfs,
            proband_ids={"001", "002", "003", "004"}, male_probands=set(),
            gene_map={"A": "UA", "B": "UB"}, uniprot_db={}, x_genes=set(),
            phenotypes=phenotypes.load_phenotypes(self.tsv),
        )
        output = self.root / "genes.xlsx"
        with patch.object(phenotypes, "EXCEL_MAX_ROWS", 3):
            generate_per_gene_df(dfs, {"F1", "F3"}, output, summarize=summarize)
        stats = pd.read_excel(output, index_col="Gene")
        self.assertEqual(stats["n_phenotype_pairs"].to_dict(), {"A": 3, "B": 0})
        self.assertEqual(stats["n_phenotype_pairs_undiagnosed"].to_dict(), {"A": 1, "B": 0})
        self.assertAlmostEqual(stats.loc["A", "mean_phenotype_similarity"], 1 / 9)
        self.assertEqual(stats.loc["A", "mean_phenotype_similarity_undiagnosed"], 0)
        self.assertTrue(pd.isna(stats.loc["B", "mean_phenotype_similarity"]))
        self.assertTrue(pd.isna(stats.loc["B", "mean_phenotype_similarity_undiagnosed"]))
        book = load_workbook(output, read_only=True)
        try:
            self.assertEqual(book.sheetnames, [
                "Sheet1", "Candidate_genes", "Phenotype_pairs", "Phenotype_pairs_2"
            ])
            first, second = list(book["Phenotype_pairs"].values), list(book["Phenotype_pairs_2"].values)
            self.assertEqual(len(first), 3)
            self.assertEqual(first[0], second[0])
            self.assertEqual(first[1][:3], ("A", "001", "002"))
            self.assertAlmostEqual(first[1][3], 1 / 3)
            self.assertEqual(second[1], ("A", "002", "003", 0))
        finally:
            book.close()

    def test_cli_reads_participant_ids_and_only_writes_optional_tab_when_enabled(self):
        workbook = self.root / "cohort.xlsx"
        rows = pd.DataFrame({
            "chrom": ["1"], "pos": [10], "ref": ["G"], "alts": ["T"], "Gene": ["ENSG1"],
            "SYMBOL": ["A"], "FORMAT": ["GT:DP"], "HGVSc": ["TX:c.1G>T"], "HGVSp": ["P:p.A1B"],
            "filter": ["PASS"], "001": ["0/1:17"], "002": ["1|0:25"], "parent": ["0/1:21"],
        })
        rows.to_excel(workbook, sheet_name="F1", index=False)
        ped = self.root / "cohort.ped"
        ped.write_text("F1\t001\t0\t0\t1\t2\nF1\t002\t0\t0\t2\t2\nF1\tparent\t0\t0\t1\t1\n")
        args = [
            "--plots", "none", "--input", str(workbook), "--ped", str(ped),
            "--output", str(self.root),
        ]
        output = self.root / "cohort_per_gene.xlsx"
        with (
            patch.object(reference_data, "load_gene_map", return_value={"A": "UA"}),
            patch.object(reference_data, "load_uniprot_db", return_value={}),
            patch.object(reference_data, "load_x_genes", return_value=set()),
        ):
            run_vase_ui.main([*args, "--phenotype-similarity", str(self.tsv)])
            result = pd.read_excel(output)
            self.assertEqual(result.loc[0, "n_families"], 1)
            self.assertEqual(result.loc[0, "n_phenotype_pairs"], 1)
            self.assertAlmostEqual(result.loc[0, "mean_phenotype_similarity"], 1 / 3)
            run_vase_ui.main(args)
            with pd.ExcelFile(output) as book:
                self.assertEqual(book.sheet_names, ["Sheet1", "Candidate_genes"])
                self.assertNotIn("n_phenotype_pairs", book.parse(0))
