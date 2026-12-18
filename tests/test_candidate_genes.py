"""Boundary cases and end-to-end checks for the candidate worksheet."""

from pathlib import Path
from tempfile import TemporaryDirectory
import unittest
from unittest.mock import patch

from openpyxl import load_workbook
import pandas as pd

import run_vase_ui
from vase_ui import reference_data
from vase_ui.gene_statistics import _write_gene_workbook, candidate_genes
from vase_ui.predictors import candidate_predictor_means


COLUMNS = [
    "Gene", "full_name", "gene_length", "n_families", "n_alts", "n_de_novos", "n_comp_hets", "n_homs",
    "n_recurrent", "n_hemizygotes", "mean_go_enrichment", "mean_HPO_overlap",
]


EVIDENCE = ["cohort", "matched_rules", "exclusion_rules", "n_matched_rules", "selected",
            "mean_AlphaMissense", "mean_ESM1b"]


class CandidateGeneTests(unittest.TestCase):
    def test_workbook_flags_are_excel_booleans_and_counts_stay_numeric(self):
        flags = ["known_disease_gene", "known_disease_gene_moderate_or_higher", "humap_is_seed",
                 "in_panel", "shared_gene_other", "selected"]
        inputs = [0, 1, False, True, "FALSE", "true", "0", "1", None]
        frame = pd.DataFrame({field: inputs for field in flags})
        frame["n_families"] = range(len(inputs))
        sheets = ["Sheet1", "Candidate_genes", "Candidate_genes_undiagnosed"]
        with TemporaryDirectory() as folder:
            path = Path(folder) / "per_gene.xlsx"
            _write_gene_workbook(path, dict.fromkeys(sheets, frame), None)
            book = load_workbook(path)
            for sheet in book:
                for row, expected in enumerate([False, True] * 4 + [None], start=2):
                    for cell in sheet[row][:-1]:
                        self.assertIs(cell.value, expected, (sheet.title, cell.coordinate))
                    self.assertEqual(sheet[row][-1].data_type, "n")

    def test_alternative_rules_strict_boundaries_and_exclusions(self):
        cases = [
            # Gene, recurrence, compound, hom, GO, AlphaMissense, ESM1b, de novo, hemi
            ("REC", 2, 1, 2, None, None, None, 0, 0),
            ("GO", 1, 0, 0, .951, None, None, 0, 0),
            ("COMBINED", 1, 3, 2, .801, None, None, 0, 0),
            ("ALPHA", 0, 1, 5, None, .901, None, 0, 0),
            ("ESM", 0, 6, 0, None, None, -15.01, 0, 0),
            ("NEW", 0, 0, 0, None, None, None, 9, 0),
            ("HEMI", 0, 0, 0, None, None, None, 0, 4),
            ("REC_NEW", 1, 0, 0, None, None, None, 3, 0),
            ("MULTIPLE", 4, 6, 3, .98, 1, -20, 10, 4),
            ("LOW_COUNT", 2, 1, 1, None, None, None, 2, 3),
            ("AT_GO", 1, 0, 0, .95, None, None, 0, 0),
            ("AT_GO_COMBINED", 1, 3, 2, (.8 + .8 + .8) / 3, None, None, 0, 0),
            ("LOW_COMBINED", 1, 2, 2, .94, None, None, 2, 0),
            ("AT_SCORE_COUNT", 0, 3, 2, .99, 1, -18, 0, 0),
            ("AT_SCORES", 0, 3, 3, None, .9, -15, 0, 0),
            ("AT_NEW_HEMI", 0, 0, 0, "N/A", None, None, 8, 3),
            ("NO_SCORES", 1, 6, 0, None, None, None, 0, 0),
        ]
        for name in ("OBSCN", "PLEC", "NEB", "SYNE1", "MACF1", "TTN", " ttn "):
            cases.append((name, 2, 4, 5, .98, .99, -16, 10, 4))
        rows = pd.DataFrame(cases, columns=[
            "Gene", "n_recurrent", "n_comp_het_probands", "n_hom_probands",
            "mean_go_enrichment", "AlphaMissense", "ESM1b", "n_de_novo_variants", "n_chrX_hemizygotes",
        ]).assign(
            full_name="Example", gene_length=200, n_de_novo_calls=20,
            n_unique_alleles=7, n_families=6, mean_phenotype_similarity=.4,
        )
        scores = rows.set_index("Gene")[["AlphaMissense", "ESM1b"]]
        selected = candidate_genes(rows, scores)
        self.assertEqual(list(selected), COLUMNS + EVIDENCE)
        self.assertEqual(selected.Gene.tolist(), [row[0] for row in cases[:9]])
        self.assertEqual(
            selected[COLUMNS].iloc[-1].tolist(),
            ["MULTIPLE", "Example", 200, 6, 7, 10, 6, 3, 4, 4, .98, .4],
        )
        self.assertTrue(pd.isna(selected.iloc[0].mean_go_enrichment))

    def test_predictors_count_sites_once_per_gene_and_ignore_missing_values(self):
        first = pd.DataFrame([
            ("X", 1, ".&0.3&0.97", "-7|-17"),
            ("X", 1, .99, -16),
            ("X", 2, .81, -13),
            ("X", 3, ".", None),
            ("Y", 1, .1, -20),
        ], columns=["SYMBOL", "pos", "AlphaMissense_score", "ESM1b_score"]).assign(
            chrom="1", ref="A", alts="T"
        )
        second = first.iloc[:2].rename(columns={"AlphaMissense_score": "alphamissense", "ESM1b_score": "ESM1b"})
        means = candidate_predictor_means([first, second])
        self.assertAlmostEqual(means.at["X", "AlphaMissense"], .90)
        self.assertEqual(means.at["X", "ESM1b"], -15)
        self.assertAlmostEqual(means.at["Y", "AlphaMissense"], .1)
        self.assertEqual(means.at["Y", "ESM1b"], -20)
        self.assertTrue(candidate_predictor_means([first.iloc[:0]]).empty)

    def test_workbook_uses_all_transcripts_and_full_cohort_with_optional_phenotypes(self):
        with TemporaryDirectory() as folder:
            root = Path(folder)
            workbook = root / "example.xlsx"
            ped = root / "example.ped"
            ped.write_text("F1\tP1\t0\t0\t1\t2\nF2\tP2\t0\t0\t2\t2\n")
            (root / "selected.txt").write_text("F1\n")
            (root / "hpo.tsv").write_text("participant_id\thpo_id\nP1\tHP:0000001\nP2\tHP:0000001\n")
            with pd.ExcelWriter(workbook) as writer:
                for i in (1, 2):
                    # Three distinct homozygous sites per family. The second
                    # transcript provides the only score above the cutoff.
                    pd.DataFrame({
                        "SYMBOL": "ABC", "Gene": "ENSG1", "chrom": "1", "pos": [i * 10 + j for j in range(3) for _ in range(2)],
                        "ref": "A", "alts": "T", "FORMAT": "GT:DP", f"P{i}": "1/1:24",
                        "HGVSc": "TX:c.1A>T", "HGVSp": "P:p.A1T", "filter": "PASS",
                        "AlphaMissense_score": [.2, .98] * 3,
                    }).to_excel(writer, sheet_name=f"F{i}", index=False)
            args = ["--input", str(workbook), "--ped", str(ped), "--plots", "none", "--offline",
                    "--output", folder, "--undiagnosed", str(root / "selected.txt")]
            for with_hpo in (False, True):
                with (
                    self.subTest(with_hpo=with_hpo),
                    patch.object(reference_data, "load_gene_map", return_value={"ABC": "U1"}),
                    patch.object(reference_data, "load_uniprot_db", return_value={}),
                    patch.object(reference_data, "load_x_genes", return_value=set()),
                ):
                    flags = ["--phenotype-similarity", str(root / "hpo.tsv")] if with_hpo else []
                    run_vase_ui.main(args + flags)
                    sheets = pd.read_excel(root / "example_per_gene.xlsx", sheet_name=None)
                    self.assertEqual(list(sheets)[:2], ["Sheet1", "Candidate_genes"])
                    self.assertEqual(sheets["Sheet1"].at[0, "n_hom_probands_undiagnosed"], 3)
                    candidates = sheets["Candidate_genes"]
                    extra = ["n_phenotyped_families", "n_phenotype_pairs", "expected_HPO_overlap",
                             "HPO_overlap_difference", "HPO_empirical_p", "HPO_FDR"] if with_hpo else []
                    self.assertEqual(list(candidates), COLUMNS + extra + EVIDENCE)
                    self.assertEqual(candidates.shape, (1, len(COLUMNS + extra + EVIDENCE)))
                    self.assertTrue(sheets["Candidate_genes_undiagnosed"].empty)
                    self.assertNotIn("candidate_evidence", sheets)
                    self.assertEqual(list(sheets["Candidate_genes_undiagnosed"]), list(candidates))
                    self.assertEqual(candidates.cohort.tolist(), ["all"])
                    self.assertEqual(candidates.mean_AlphaMissense.tolist(), [.98])
                    self.assertEqual(candidates.matched_rules.tolist(), ["Recessive calls with predictor support"])
                    self.assertEqual(set(sheets["rule_summary"].cohort), {"all", "undiagnosed"})
                    self.assertEqual(candidates.at[0, "Gene"], "ABC")
                    self.assertEqual(candidates.loc[0, "n_families":"n_hemizygotes"].tolist(),
                                     [2, 6, 0, 0, 6, 0, 0])
                    self.assertTrue(pd.isna(candidates.at[0, "mean_go_enrichment"]))
                    if with_hpo:
                        self.assertEqual(candidates.at[0, "mean_HPO_overlap"], 1)
                    else:
                        self.assertTrue(pd.isna(candidates.at[0, "mean_HPO_overlap"]))

    def test_empty_candidate_sheet_still_has_all_columns(self):
        empty = candidate_genes(pd.DataFrame(columns=["Gene"]), candidate_predictor_means([]))
        self.assertTrue(empty.empty)
        self.assertEqual(list(empty), COLUMNS + EVIDENCE)
