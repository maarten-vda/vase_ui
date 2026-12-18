"""Gene hit files use summary columns, aliases and optional annotation scores."""

from contextlib import redirect_stderr
from io import StringIO
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest
from unittest.mock import patch

import pandas as pd

import run_vase_ui
from vase_ui.gene_hit_rules import load_gene_hit_rules
from vase_ui.gene_statistics import candidate_genes


class GeneHitRuleTests(unittest.TestCase):
    def setUp(self):
        folder = TemporaryDirectory()
        self.addCleanup(folder.cleanup)
        self.file = Path(folder.name) / "custom genes.rules"
        self.summary = pd.DataFrame({
            "Gene": ["TTN", "B", "C", "D", "OR"],
            "n_families": [6, 0, 5, 2, 6],
            "n_families_undiagnosed": [6, 1, 4, 1, 5],
            "n_comp_het_probands": [2, 0, 2, 0, 1],
            "n_hom_probands": [4, 1, 3, 0, 6],
            "n_de_novo_variants": [0, 0, 0, 9, 0],
            "n_clinvar_pathogenic": [0, 1, 0, 0, 0],
            "mean_phenotype_similarity": [0.8, None, 0.5, None, 0.75],
            "mean_go_enrichment": [0, "N/A", 0.95, None, 0.55],
            "in_panel": [True, False, False, True, False],
            "n_isec_other cohort.xlsx": [0, 1, 2, 0, 1],
        }, index=[4, 2, 0, 1, 3])
        self.scores = pd.DataFrame({"AlphaMissense": [0.9, 0.91], "ESM1b": [-18, -12]}, index=["C", "D"])

    def hits(self, expression):
        self.file.write_text(expression, encoding="utf-8-sig")
        rules = load_gene_hit_rules(self.file, workbooks=["other cohort.xlsx"])
        return candidate_genes(self.summary, self.scores, rules)["Gene"].tolist()

    def test_custom_file_replaces_defaults_and_exclusions_apply_to_every_line(self):
        self.assertEqual(candidate_genes(self.summary, self.scores).Gene.tolist(), ["D"])
        self.assertEqual(self.hits("""
            # Candidate aliases and main summary headers can be combined
            (n_comp_hets + n_hom_probands > 5) AND (mean_HPO_overlap > 0.5)
            n_clinvar_pathogenic == 1  # another way to qualify
            (n_families_undiagnosed / n_families > 0.8)
        """), ["TTN", "B", "OR"])
        self.assertEqual(self.hits("""
            EXCLUDE Gene IN (" ttn ", 'or')
            n_families >= 5
            n_homs > 3
        """), ["C"])

    def test_missing_values_and_zero_denominators_do_not_match_negated_conditions(self):
        self.assertEqual(self.hits("NOT (mean_go_enrichment > 0)"), ["TTN"])
        self.assertEqual(self.hits("mean_go_enrichment IS NULL"), ["B", "D"])
        self.assertEqual(self.hits("mean_HPO_overlap IS NOT NULL AND mean_HPO_overlap != 0.5"), ["TTN", "OR"])
        self.assertEqual(self.hits("n_families_undiagnosed / n_families > 0.8"), ["TTN", "OR"])
        self.assertEqual(self.hits("mean_AlphaMissense != 0.9"), ["D"])
        self.assertEqual(self.hits("mean_ESM1b NOT IN (-12, -13)"), ["C"])
        self.assertEqual(self.hits("n_alts IS NULL AND n_hemizygotes > 0"), [])

    def test_boolean_precedence_arithmetic_quoted_headers_and_gene_names(self):
        self.assertEqual(self.hits("in_panel or n_families - 2 * 2 > 0 and Gene == 'OR'"), ["TTN", "D", "OR"])
        self.assertEqual(self.hits("(`n_isec_other cohort.xlsx` >= 1) AND NOT in_panel"), ["B", "C", "OR"])
        self.assertEqual(self.hits("Gene NOT IN ('B', 'TTN', 'OR') AND n_de_novos >= 1"), ["D"])
        self.assertEqual(self.hits("' ttn ' == Gene"), ["TTN"])
        self.assertEqual(self.hits("mean_ESM1b < -15 OR mean_AlphaMissense > 0.9"), ["C", "D"])

    def test_bad_rules_fail_before_workbooks_are_opened(self):
        cases = [
            ("n_famlies >= 3", "unknown gene column"),
            ("(n_families > 0", "custom genes.rules:3:"),
            ("n_comp_hets + n_homs", "expected a comparison"),
            ("Gene > 2", "same type"),
            ("n_families ** 2 > 1", "unsupported"),
            ("n_families.__class__ == 1", "unsupported"),
            ("n_families.sum() > 0", "unsupported"),
            ("Gene IN (n_families, 'TTN')", "expected a number"),
            ("EXCLUDE Gene == 'TTN'", "at least one inclusion"),
            ("", "at least one inclusion"),
        ]
        for expression, message in cases:
            self.file.write_text("# header\n\n" + expression)
            error = StringIO()
            with (
                self.subTest(expression=expression),
                patch.object(run_vase_ui.loader, "load_report", side_effect=AssertionError),
                redirect_stderr(error),
                self.assertRaises(SystemExit) as caught,
            ):
                run_vase_ui.main(["--input", "in.xlsx", "--ped", "in.ped", "--gene-hit-rules", str(self.file)])
            self.assertEqual(caught.exception.code, 2)
            self.assertIn(str(self.file), error.getvalue())
            self.assertIn(message, error.getvalue())
