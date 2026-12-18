"""Keep biological fields separate from report formatting and output-specific counts."""

import unittest
from unittest.mock import patch

import pandas as pd

from vase_ui import annotations
from vase_ui.cohort_statistics import calculate_cohort_stats
from vase_ui.gene_statistics import concatenate_dfs
from vase_ui.genotypes import Genotype, parse_genotype
from vase_ui.plots.quality_control import proband_read_depths
from vase_ui.reports.formatting import format_annotations
from vase_ui.reports.html import generate_html_table_section


def worksheet(calls):
    return pd.DataFrame({
        "chrom": "1", "pos": range(1, len(calls) + 1), "ref": "A", "alts": "C,G",
        "Gene": "ENSG1", "SYMBOL": "ABC", "Consequence": "missense&splice",
        "HGVSc": "TX:c.1A>G", "HGVSp": "", "SWISSPROT": "P123.4",
        "SpliceAI": "G|ABC|0.50|0|.|0.2|4", "STRAND": -1, "filter": "PASS",
        "ESM1b_score": "-8&-1", "gnomADe_AF": .005, "FORMAT": "GT:AD:DP:GQ", "P": calls,
    })


class AnnotationTests(unittest.TestCase):
    def test_rendering_preserves_unformatted_calls_annotations_and_scores(self):
        frame = worksheet(["0/2:15,3,5:27:85"])
        original = frame.copy()
        with patch.object(annotations, "parse_genotype", wraps=parse_genotype) as parse:
            clean = annotations.prepare_annotations(frame, {"P"})
            parse.assert_called_once_with("0/2:15,3,5:27:85", "GT:AD:DP:GQ")
        pd.testing.assert_frame_equal(frame, original)
        before = clean.copy()
        call = clean.at[0, "P"]
        self.assertIsInstance(call, Genotype)
        self.assertEqual(call.allele_balance, .25)
        self.assertEqual(clean.at[0, "gnomAD_ID"], "1-1-A-G")
        self.assertEqual(clean.at[0, "P%raw"], original.at[0, "P"])
        self.assertEqual(clean.at[0, "Consequence"], "missense&splice")
        self.assertEqual(clean.at[0, "SpliceAI"], original.at[0, "SpliceAI"])
        self.assertEqual(clean.at[0, "STRAND"], -1)
        self.assertEqual(clean.at[0, "UniProt"], "P123")

        html = generate_html_table_section(format_annotations(clean), "F")
        self.assertIn("Heterozygous<br>15 WT reads, 5 ALT 2 reads<br>Genotype Quality: 85<br>", html)
        self.assertIn("missense<br>splice", html)
        self.assertIn("Acceptor Gain:0.50<br>Donor Loss:0.2<br>", html)
        self.assertIn("-1 (R)", html)
        self.assertNotIn("Genotype(", html)
        pd.testing.assert_frame_equal(clean, before)

    def test_formatting_does_not_affect_carriers_or_worksheet_eligibility(self):
        frame = worksheet([
            "0/2:6,1,3:10:91", "1/2:1,5,5:11:82", "1/.:7,5:12:70",
            "0|2:9,0,4:13:64", "14:1/1", "0/0:15,0:15:92", "./.:.:.:.",
        ])
        frame.at[4, "FORMAT"] = "DP:GT"
        self.assertEqual(proband_read_depths({"F": frame}, {"P"}), ([10, 11, 12, 13, 14], 0))
        clean = annotations.prepare_annotations(frame, {"P"})
        self.assertEqual(clean["gnomAD_ID"].tolist(), [
            "1-1-A-G", "1-2-A-C,G", "1-3-A-C", "1-4-A-G",
            "1-5-A-C", "1-6-A-C,G", "1-7-A-C,G",
        ])
        self.assertEqual(clean["P%raw"].tolist(), frame["P"].tolist())
        variants, stats, _, _ = concatenate_dfs(
            {"F": clean}, {"P"}, set(), x_genes=set(), gene_map={"ABC": "P123"}, uniprot_db={}
        )
        self.assertEqual(stats["ABC"]["n_het_probands"], 3)
        self.assertEqual(stats["ABC"]["n_hom_probands"], 1)
        self.assertEqual(stats["ABC"]["n_comp_het_probands"], 1)
        ped = pd.DataFrame([{
            "family_id": "F", "individual_id": "P", "father_id": "0", "mother_id": "0",
            "sex": 2, "affected": 2,
        }])
        cohort = dict(calculate_cohort_stats(ped, {"F": {"P"}}, variants, x_genes=set()))
        self.assertEqual(cohort["Number of unique variants"], 4)
        self.assertEqual(cohort["Number of unique heterozygous variants"], 3)
        self.assertEqual(cohort["Number of unique homozygous variants"], 1)
        self.assertEqual(cohort["Number of compound heterozygous probands"], 1)

    def test_quality_conversion_precedes_blank_normalisation_per_sheet(self):
        for values, expected in [
            ([87.125, None], ["87.12", "nan"]), ([None, None], ["nan", "nan"]),
            ([87.125, ""], [87.125, ""]), ([87.125, "bad"], [87.125, "bad"]),
        ]:
            with self.subTest(values=values):
                frame = worksheet(["0/1:5,2:7:10"] * 2).assign(qual=values)
                display = format_annotations(annotations.prepare_annotations(frame, {"P"}))
                self.assertEqual(display["qual"].tolist(), expected)

    def test_blank_cells_retain_numeric_inference_and_literal_text(self):
        frame = worksheet(["0/1:5,2:7:10"] * 4).assign(
            numeric=[1, None, " ", pd.NA], text=["01", " ", "  ", ""]
        )
        clean = annotations.prepare_annotations(frame, {"P"})
        self.assertEqual(clean["numeric"].map(str).tolist(), ["1.0", "", "", ""])
        self.assertEqual(clean["text"].tolist(), ["01", "", "  ", ""])

    def test_spliceai_keeps_score_precision_and_the_legacy_whitespace_case(self):
        scores = annotations.spliceai_scores("T|A|0.50|0|.|0.2|4")
        self.assertEqual(scores, [("Acceptor Gain", "0.50"), ("Donor Loss", "0.2")])
        frame = worksheet(["0/1:5,2:7:10"] * 3).assign(SpliceAI=[" ", None, ""])
        clean = annotations.prepare_annotations(frame, {"P"})
        self.assertEqual(format_annotations(clean)["SpliceAI"].tolist(), [
            "No significant score", "", "",
        ])

    def test_score_thresholds_and_gnomad_missing_value_policy(self):
        self.assertTrue(annotations.any_score_above_threshold("0.1&.&0.5", 0.4, "above"))
        self.assertFalse(annotations.any_score_above_threshold("0.1&.", 0.1, "below"))
        self.assertFalse(annotations.any_score_above_threshold(None, 0.1, "below"))
        for value in (None, "", "  ", ".", "unavailable", "&&", "0.3&0.01"):
            with self.subTest(value=value):
                self.assertTrue(annotations.any_score_above_threshold_or_missing(value, 0.1))
        self.assertFalse(annotations.any_score_above_threshold_or_missing("0.2&0.4", 0.1))
