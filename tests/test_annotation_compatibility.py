"""Characterise the annotation and display conventions of the original script."""

import unittest

import pandas as pd

from vase_ui.annotations import make_hgvs_id, prepare_annotations
from vase_ui.reports.formatting import format_annotations, format_proband_fields, format_spliceai


class AnnotationCompatibilityTests(unittest.TestCase):
    def test_spliceai_displays_positive_scores_from_first_prediction_in_field_order(self):
        row = pd.Series({"SpliceAI": "C|A|0.30|.|0|0.05|12,G|B|0|0.7|0|0|8"})
        result = format_spliceai(row)
        self.assertEqual(result["SpliceAI"], "Acceptor Gain:0.30<br>Donor Loss:0.05<br>")

    def test_spliceai_distinguishes_missing_values_from_zero_scores(self):
        for value in (None, ""):
            with self.subTest(value=value):
                row = pd.Series({"SpliceAI": value})
                self.assertEqual(format_spliceai(row)["SpliceAI"], value)
        for value in (".", "C|A|0|0|.|0|10"):
            with self.subTest(value=value):
                row = pd.Series({"SpliceAI": value})
                self.assertEqual(format_spliceai(row)["SpliceAI"], "No significant score")

    def test_display_detection_requires_a_recognised_genotype_prefix_and_colon(self):
        for call in ("0|1:12,8", "1:0,8", "./1:.,8", "1/.:8,.", "0/1", "20:0/1"):
            with self.subTest(call=call):
                fmt = "DP:GT" if call == "20:0/1" else "GT:AD"
                row = pd.Series({"FORMAT": fmt, "P": call})
                expected = row.copy()
                pd.testing.assert_series_equal(format_proband_fields(row), expected)

    def test_display_uses_format_order_and_sums_all_alternate_depths(self):
        row = pd.Series({"FORMAT": "GT:GQ:DP:AD", "P": "0/2:93:22:12,3,7", "Q": "0/1:80:11:6,5"})
        result = format_proband_fields(row, proband_columns=["P"])
        self.assertEqual(result["P%raw"], "0/2:93:22:12,3,7")
        self.assertEqual(
            result["P"],
            "Heterozygous<br>12 WT reads, 10 MUT reads<br>Genotype Quality: 93<br>",
        )
        self.assertEqual(result["Q"], "0/1:80:11:6,5")
        self.assertNotIn("Q%raw", result)

    def test_biallelic_labels_and_missing_fields_follow_literal_calls(self):
        for call, label in [
            ("0/0", "Wildtype<br>"), ("0/1", "Heterozygous<br>"),
            ("1/1", "Homozygous<br>"), ("1/0", ""),
            ("./.", "No Call<br>"), ("None/None", "No Call<br>"),
        ]:
            with self.subTest(call=call):
                row = pd.Series({"FORMAT": "GT:AD:GQ", "P": f"{call}:."})
                result = format_proband_fields(row)
                self.assertEqual(result["P%raw"], f"{call}:.")
                self.assertEqual(
                    result["P"], f"{label}. WT reads, . MUT reads<br>Genotype Quality: .<br>"
                )

    def test_hgvs_fallback_uses_uppercase_codon_bases_and_protein_position(self):
        for codons, cds, amino, position, coding, protein in [
            ("aTg/aCg", 11.0, "M/T", 4.0, "c.11T>C", "p.M4T"),
            ("ag/aATg", "10-11", "M", 4, "c.10_11insAT", "p.M4="),
            ("aATg/ag", "10-11", None, "4?", "c.10_11delAT", "4?"),
            (None, None, None, None, "c.?A>G", "."),
        ]:
            with self.subTest(codons=codons):
                row = pd.Series({
                    "chrom": "1", "pos": 123, "ref": "A", "alts": "G", "HGVSc": "",
                    "Codons": codons, "CDS_position": cds,
                    "Amino_acids": amino, "Protein_position": position,
                })
                result = make_hgvs_id(row, proband_ids=set())
                self.assertEqual(result["HGVS coding"], coding)
                self.assertEqual(result["HGVS protein"], protein)

    def test_hgvs_uses_nonleading_gt_and_orders_called_alleles_by_alt_index(self):
        row = pd.Series({
            "chrom": "X", "pos": 120, "ref": "A", "alts": "G,C,T",
            "HGVSc": "TX:c.11A>T", "HGVSp": "", "FORMAT": "DP:GT",
            "P": "20:3|.", "Q%raw": "19:1", "parent": "30:0/2",
        })
        result = make_hgvs_id(row, proband_ids={"P", "Q"})
        self.assertEqual(result["gnomAD_ID"], "X-120-A-G,T")
        self.assertEqual(result["HGVS coding"], "c.11A>T")
        self.assertEqual(result["HGVS protein"], ".")

    def test_report_annotations_rescue_blank_gene_and_format_fields(self):
        base = {
            "chrom": "1", "pos": 101, "ref": "A", "alts": "G",
            "Gene": "", "SYMBOL": "A", "SpliceAI": "G|B|0|0|0.1|0|12",
            "HGVSc": "TX:c.11A>G", "HGVSp": "P:p.G4R", "SWISSPROT": "P12345.2",
            "Consequence": "missense_variant&splice_region_variant",
            "Feature": "TX.1", "CLIN_SIG": "benign", "MANE_SELECT": "M.1",
            "gnomADg_AF": 0.003, "gnomADe_AF": 0.004, "STRAND": -1, "qual": 10.5,
            "IMPACT": "HIGH", "id": "rs1", "GO": "term",
        }
        frame = pd.DataFrame([
            base, dict(base, Gene=None), dict(base, SpliceAI=""),
            dict(base, Gene="ENSG1", STRAND=1, qual=5.678),
        ], index=[7, 8, 9, 10])
        result = format_annotations(prepare_annotations(frame, proband_ids=set()))
        self.assertEqual(result.index.tolist(), [7, 10])
        self.assertEqual(result["Gencode Gene ID"].tolist(), ["B", "ENSG1"])
        self.assertEqual(result["STRAND"].tolist(), ["-1 (R)", "1 (F)"])
        self.assertEqual(result["qual"].tolist(), ["10.50", "5.68"])
        expected = {
            "Gene": "A", "UniProt": "P12345", "Gencode Transcript ID": "TX.1",
            "Clinical Significance": "benign", "MANE ID": "M.1",
            "gnomAD genomes AF": 0.003, "gnomAD exomes AF": 0.004,
            "Consequence": "missense_variant<br>splice_region_variant",
            "SpliceAI": "Donor Gain:0.1<br>",
        }
        self.assertEqual(result.loc[7, list(expected)].to_dict(), expected)
        self.assertTrue({"IMPACT", "id", "GO"}.isdisjoint(result.columns))

    def test_mixed_calls_use_different_rules_for_display_and_gnomad_selection(self):
        calls = ["0|2:8,0,6", "0/1:8,6,0", "./2:8,0,6", "2:0,0,6", "None/None:."]
        frame = pd.DataFrame({
            "chrom": "1", "pos": 101, "ref": "A", "alts": "C,G",
            "Gene": "ENSG1", "SYMBOL": "A", "Consequence": "missense_variant",
            "HGVSc": "TX:c.11A>G", "HGVSp": "P:p.G4R", "FORMAT": "GT:AD", "P": calls,
        })
        result = format_annotations(prepare_annotations(frame, proband_ids={"P"}))
        self.assertEqual(result["P%raw"].tolist(), ["", calls[1], "", "", "./.:."])
        for index in (0, 2, 3):
            self.assertEqual(result.loc[index, "P"], calls[index])
        self.assertEqual(result["gnomAD_ID"].tolist(), [
            "1-101-A-G", "1-101-A-C", "1-101-A-G", "1-101-A-G", "1-101-A-C,G",
        ])
