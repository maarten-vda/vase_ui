"""Use GenCC as a dated local submission file, including conflicting evidence."""

from pathlib import Path
from tempfile import TemporaryDirectory
import unittest
from unittest.mock import patch

import pandas as pd

import run_vase_ui
from vase_ui import gencc, reference_data


class GenCCAnnotationTests(unittest.TestCase):
    def setUp(self):
        folder = TemporaryDirectory()
        self.addCleanup(folder.cleanup)
        self.root = Path(folder.name)
        self.tsv = self.root / "gencc.tsv"
        self.tsv.write_text(
            "sgc_id\tgene_symbol\tdisease_title\tmoi_title\tclassification_title\tsubmitter_title\n"
            "SGC-1\tTP53\tOne\tAutosomal dominant\tDefinitive\tLab A\n"
            "SGC-2\tTP53\tTwo\tAutosomal recessive\tRefuted Evidence\tLab B\n"
            "SGC-3\tTP53\tOne\tAutosomal dominant\tStrong\tLab C\n"
            "SGC-4\tMOD\tThree\tUnknown\tModerate\tLab D\n"
            "SGC-5\tWEAK\tFour\tUnknown\tLimited\tLab E\n"
            "SGC-6\tNEG\tFive\tUnknown\tDisputed Evidence\tLab F\n"
            "SGC-7\tSUP\tSix\tUnknown\tSupportive\tLab G\n"
            "SGC-8\tNEG\tSeven\tUnknown\tNo Known Disease Relationship\tLab H\n",
            encoding="utf-8-sig",
        )

    def test_known_status_multiple_submissions_and_absent_genes(self):
        summary = pd.DataFrame({"Gene": ["TP53", "MOD", "WEAK", "NEG", "OTHER", "SUP"]},
                               index=[5, 2, 1, 4, 0, 3])
        gencc.annotate_gencc(summary, gencc.load_gencc(self.tsv))
        self.assertEqual(summary.known_disease_gene.tolist(), [True, True, True, False, False, True])
        self.assertEqual(summary.known_disease_gene_moderate_or_higher.tolist(),
                         [True, True, False, False, False, False])
        self.assertEqual(summary.loc[5, "GenCC_diseases"], "One; Two")
        self.assertEqual(summary.loc[5, "GenCC_inheritance"], "Autosomal dominant; Autosomal recessive")
        self.assertEqual(summary.loc[5, "GenCC_classification"], "Definitive; Refuted Evidence; Strong")
        self.assertTrue(pd.isna(summary.loc[0, "GenCC_inheritance"]))

    def test_absent_default_and_invalid_explicit_file(self):
        missing = self.root / "absent.tsv"
        with patch.object(gencc, "DEFAULT_GENCC", missing):
            self.assertIsNone(gencc.load_gencc())
            with self.assertRaises(FileNotFoundError):
                gencc.load_gencc(missing)
        self.tsv.write_text("gene_symbol\tdisease_title\nTP53\tExample\n")
        with self.assertRaisesRegex(ValueError, "classification_title"):
            gencc.load_gencc(self.tsv)

    def test_auto_load_and_custom_rules_for_both_cohorts_offline(self):
        root = Path(run_vase_ui.__file__).parent / "test_data"
        subset = self.root / "families.txt"
        subset.write_text("FAM001\n")
        rules = self.root / "selection.rules"
        rules.write_text("[Has GenCC evidence]\nknown_disease_gene AND "
                         "known_disease_gene_moderate_or_higher AND GenCC_diseases IS NOT NULL\n")
        with (
            patch.object(gencc, "DEFAULT_GENCC", self.tsv),
            patch.object(reference_data, "load_gene_map", return_value={"TP53": "U1"}),
            patch.object(reference_data, "load_uniprot_db", return_value={
                "U1": {"gene_name": "Example protein", "length": 393},
            }),
            patch.object(reference_data, "load_x_genes", return_value=set()),
            patch.object(reference_data.requests, "get", side_effect=AssertionError),
        ):
            run_vase_ui.main([
                "--input", str(root / "tooltip_annotations_vase.xlsx"),
                "--ped", str(root / "tooltip_annotations.ped"), "--plots", "none", "--offline",
                "--output", str(self.root), "--gene-hit-rules", str(rules), "--undiagnosed", str(subset),
            ])
        sheets = pd.read_excel(self.root / "tooltip_annotations_vase_per_gene.xlsx", sheet_name=None)
        for name in ("Sheet1", "Candidate_genes", "Candidate_genes_undiagnosed"):
            self.assertEqual(list(sheets[name])[:3], ["Gene", "full_name", "gene_length"])
            self.assertEqual(sheets[name].iloc[0, :3].tolist(), ["TP53", "Example protein", 393])
            self.assertTrue(sheets[name].known_disease_gene.item())
            self.assertTrue(sheets[name].known_disease_gene_moderate_or_higher.item())
            self.assertEqual(sheets[name].GenCC_diseases.item(), "One; Two")
            self.assertIn("Strong", sheets[name].GenCC_classification.item())
        self.assertNotIn("GenCC", sheets)
        self.assertNotIn("candidate_evidence", sheets)
        for name, cohort in [("Candidate_genes", "all"), ("Candidate_genes_undiagnosed", "undiagnosed")]:
            self.assertEqual(sheets[name].matched_rules.tolist(), ["Has GenCC evidence"])
            self.assertEqual(sheets[name].cohort.tolist(), [cohort])
            self.assertEqual(sheets[name].n_matched_rules.tolist(), [1])
            self.assertFalse(any(column.endswith(".1") for column in sheets[name]))
        self.assertEqual(sheets["rule_summary"].n_unique.tolist(), [1, 1])
