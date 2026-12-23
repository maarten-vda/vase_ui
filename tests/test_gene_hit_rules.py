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

    def test_mango_percentile_can_be_filtered_separately_from_mean(self):
        self.summary["mean_go_enrichment_norm"] = [0, None, .6, None, .95]
        self.assertEqual(self.hits("mean_go_enrichment_norm >= .95"), ["OR"])
        self.assertEqual(self.hits("mean_go_enrichment >= .95"), ["C"])

    def test_default_combined_threshold_and_exclusion_override(self):
        frame = pd.DataFrame({
            "Gene": ["BELOW", "EXACT", "ABOVE", "TTN"],
            "n_comp_het_probands": [4, 4, 11, 0],
            "n_hom_probands": [5, 6, 0, 10],
        })
        rules = load_gene_hit_rules()
        selected, evidence, counts = rules.evaluate(frame, pd.DataFrame())
        self.assertEqual(frame.loc[selected, "Gene"].tolist(), ["EXACT", "ABOVE"])
        self.assertEqual(evidence.n_matched_rules.tolist(), [0, 1, 1, 1])
        rule = counts[counts.expression.eq("n_comp_hets + n_homs >= 10")].iloc[0]
        self.assertEqual((rule.n_passed, rule.n_selected, rule.n_excluded, rule.n_unique), (3, 2, 1, 2))
        self.assertEqual(evidence.at[3, "matched_rules"], rule.rule)
        self.assertEqual(evidence.at[3, "exclusion_rules"], counts.iloc[-1].rule)
        self.assertFalse(evidence.at[3, "selected"])
        self.assertFalse(counts.rule.str.startswith("Rule ").any())
        self.assertTrue(counts.cohort.eq("all").all())
        self.assertTrue(evidence.mean_ESM1b.isna().all())

    def test_named_rules_report_overlaps_unknown_outcomes_and_unique_decisions(self):
        self.file.write_text(
            "[Family count] # a comment\n"
            "# comments can also precede the expression\n\n"
            "n_families >= 5\n"
            "[GO]\nmean_go_enrichment >= 0.8\n"
            "mean_AlphaMissense > 0.9  # automatically labelled\n"
            "[Excluded genes]\nEXCLUDE Gene IN ('TTN', 'B')\n"
        )
        rules = load_gene_hit_rules(self.file)
        selected, evidence, counts = rules.evaluate(self.summary, self.scores, "undiagnosed")
        self.assertTrue(evidence.index.equals(self.summary.index))
        self.assertEqual(evidence.Gene.tolist(), self.summary.Gene.tolist())
        self.assertTrue(evidence.cohort.eq("undiagnosed").all())
        self.assertTrue(counts.cohort.eq("undiagnosed").all())
        self.assertEqual(selected.tolist(), [False, False, True, True, True])
        self.assertEqual(evidence.matched_rules.tolist(), [
            "Family count", "", "Family count; GO", "Rule 7", "Family count",
        ])
        self.assertEqual(evidence.exclusion_rules.tolist(), ["Excluded genes", "Excluded genes", "", "", ""])
        self.assertEqual(evidence.n_matched_rules.tolist(), [1, 0, 2, 1, 1])
        self.assertEqual(evidence.at[1, "mean_AlphaMissense"], .91)
        self.assertTrue(pd.isna(evidence.at[2, "mean_go_enrichment"]))
        self.assertEqual(evidence.at[4, "mean_go_enrichment"], 0)
        self.assertEqual(counts.rule.tolist(), ["Family count", "GO", "Rule 7", "Excluded genes"])
        self.assertEqual(counts.type.tolist(), ["include", "include", "include", "exclude"])
        self.assertEqual(counts.expression.iloc[2], "mean_AlphaMissense > 0.9")
        self.assertEqual(counts[["n_passed", "n_failed", "n_missing", "n_selected",
                                 "n_excluded", "n_unique"]].values.tolist(), [
            [3, 2, 0, 2, 1, 1],
            [1, 2, 2, 1, 0, 0],
            [1, 1, 3, 1, 0, 1],
            [2, 3, 0, 0, 1, 1],
        ])

    def test_overlapping_exclusions_and_missing_inputs_with_explicit_null_checks(self):
        self.file.write_text(
            "mean_go_enrichment IS NULL OR mean_go_enrichment >= .95\n"
            "EXCLUDE Gene IN ('B', 'D')\nEXCLUDE Gene == 'B'\n"
        )
        selected, evidence, counts = load_gene_hit_rules(self.file).evaluate(self.summary, self.scores)
        self.assertEqual(evidence.loc[selected, "Gene"].tolist(), ["C"])
        self.assertEqual(evidence.at[2, "exclusion_rules"], "Rule 2; Rule 3")
        self.assertEqual(counts.n_missing.tolist(), [0, 0, 0])
        self.assertEqual(counts.n_unique.tolist(), [1, 1, 0])

    def test_gencc_and_phenotype_fields_in_rules_and_evidence(self):
        self.file.write_text(
            "known_disease_gene AND GenCC_inheritance == 'AR' AND "
            "GenCC_classification IN ('Strong', 'Definitive')\n"
            "n_phenotyped_families >= 2 AND expected_HPO_overlap < mean_HPO_overlap AND "
            "HPO_overlap_difference > 0 AND HPO_empirical_p <= .05 AND HPO_FDR_undiagnosed <= .05\n"
            "full_name == 'Gene #1' # retain the hash in the string\n"
        )
        frame = self.summary.assign(
            known_disease_gene=[True, False, None, True, False],
            GenCC_inheritance="AR", GenCC_classification="Strong",
            n_phenotyped_families=[1, 2, 3, 4, 5], expected_HPO_overlap=.4,
            HPO_overlap_difference=.1, HPO_empirical_p=.01,
            HPO_FDR_undiagnosed=[.15, .02, .01, .05, .06],
            full_name=["A", "Gene #1", "C", "D", "E"],
        )
        rules = load_gene_hit_rules(self.file)
        selected, evidence, counts = rules.evaluate(frame, self.scores)
        self.assertEqual(evidence.loc[selected, "Gene"].tolist(), ["TTN", "B", "C", "D"])
        self.assertEqual(evidence.at[0, "HPO_FDR_undiagnosed"], .01)
        self.assertEqual(evidence.at[0, "mean_phenotype_similarity"], .5)
        self.assertEqual(evidence.at[1, "GenCC_classification"], "Strong")
        self.assertEqual(counts.n_missing.tolist(), [1, 2, 0])
        self.assertEqual(counts.expression.iloc[2], "full_name == 'Gene #1'")

    def test_empty_cohort_includes_all_rules_with_zero_counts(self):
        rules = load_gene_hit_rules()
        selected, evidence, counts = rules.evaluate(pd.DataFrame(), self.scores)
        self.assertTrue(selected.empty)
        self.assertTrue(evidence.empty)
        self.assertIn("mean_AlphaMissense", evidence)
        self.assertEqual(len(counts), len(rules.include) + len(rules.exclude))
        self.assertTrue(counts.filter(regex="^n_").eq(0).all().all())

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
            ("[]\nGene == 'TTN'", "non-empty [rule name]"),
            ("[missing closing bracket\nGene == 'TTN'", "non-empty [rule name]"),
            ("[unused]\n# comment", "expected an expression"),
            ("[unused]\n[second]\nin_panel", "expected an expression"),
            ("[Name]\nin_panel\n[name]\nEXCLUDE in_panel", "duplicate rule name"),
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
