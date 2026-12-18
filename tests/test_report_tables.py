import unittest

import pandas as pd

from vase_ui.reports.tables import create_annotation_tables


class ReportTableTests(unittest.TestCase):
    def test_table_order_shared_columns_and_remaining_annotations(self):
        df = pd.DataFrame([{
            "custom_second": "z", "chrom": "17", "pos": 12, "ref": "C", "alts": "T",
            "merged2": "{}", "PUBMED": "123", "Gene": "TP53", "gnomAD_AF": "0.01",
            "MaxEntScan_diff": 2, "SpliceDistance": 1, "filter": "PASS", "qual": 99,
            "SIFT": 0.04, "UniProt": "P04637", "gnomAD_ID": "17-12-C-T",
            "INHERITANCE": "AD", "merged_proband_columns": "sample", "SpliceAI": "score",
            "Clinical Significance": "benign", "gnomAD exomes AF": "0.02", "AF": "0.03",
            "undiagnosed_variant": True, "HGVS coding": "c.12C>T", "AC": 1,
            "custom_first": None, "FORMAT": "GT:AD",
        }], index=[5])
        tables = create_annotation_tables(
            df, ["HGVS coding", "HGVS protein", "Gene", "undiagnosed_variant"]
        )
        shared = ["HGVS coding", "Gene", "undiagnosed_variant"]
        expected = [
            ["qual", "filter", "gnomAD exomes AF", "gnomAD_AF"],
            ["AC", "merged_proband_columns", "INHERITANCE"],
            ["SIFT", "SpliceDistance", "MaxEntScan_diff"],
            ["SpliceAI", "SpliceDistance", "MaxEntScan_diff"],
            ["gnomAD_ID", "UniProt"],
            ["AF", "gnomAD exomes AF", "gnomAD_AF"],
            ["Clinical Significance", "PUBMED"],
            ["FORMAT", "custom_second", "custom_first"],
        ]
        self.assertIsInstance(tables, tuple)
        self.assertEqual([list(table) for table in tables], [shared + cols for cols in expected])
        self.assertEqual(tables[-1].loc[5, "custom_first"], "")

    def test_inheritance_uses_paired_sample_columns_even_when_first_call_is_missing(self):
        df = pd.DataFrame({
            "child": ["Heterozygous", "Wildtype"],
            "child%raw": ["0/2:10", "0/0:15"],
            "parent": ["No Call", "No Call"],
            "parent%raw": ["./.:.", "None/None:."],
            "phased": ["No Call", "Heterozygous"],
            "phased%raw": ["", "0|1:12"],
            "haploid": ["Haploid alternate", "Haploid alternate"],
            "haploid%raw": ["1:10", "1:12"],
            "orphan%raw": ["0/1:20", "0/1:25"],
            "other": ["None/None:.", "0/0:30"],
            "FORMAT": ["GT:DP", "GT:DP"],
        })
        tables = create_annotation_tables(df, [])
        pd.testing.assert_frame_equal(tables[1], df[["child", "parent", "phased", "haploid"]])
        self.assertEqual(
            list(tables[-1]),
            ["FORMAT", "child%raw", "parent%raw", "phased%raw", "haploid%raw", "orphan%raw", "other"],
        )

    def test_html_predictor_reductions_mutate_source_and_preserve_missing_values(self):
        df = pd.DataFrame({
            "AlphaMissense_score": ["0.3&.&0.8", ".&.", None],
            "ESM1b_score": ["-12&-4", ".", ""],
            "VARITY_R_score": ["&0.5&", "0.1&0.2", ""],
            "CADD_PHRED_score": ["21.234", "unknown", "."],
            "CADD_PHRED": [21.234, 18.001, 25.0],
        })
        vep = create_annotation_tables(df, [])[2]
        self.assertEqual(df["AlphaMissense_score"].tolist(), [0.8, "", None])
        self.assertEqual(df["ESM1b_score"].tolist(), [-4.0, "", ""])
        self.assertEqual(df["VARITY_R_score"].tolist(), [0.5, 0.2, ""])
        self.assertEqual(df["CADD_PHRED_score"].tolist(), [21.23, "unknown", "."])
        self.assertEqual(df["CADD_PHRED"].tolist(), [21.234, 18.001, 25.0])
        pd.testing.assert_frame_equal(vep, df.fillna(""))

    def test_only_core_frequency_replacements_propagate_to_source(self):
        df = pd.DataFrame({
            "Gene": ["", "TP53"],
            "gnomAD exomes AF": ["", "0.02"],
            "gnomAD genomes AF": ["", "0.03"],
            "gnomAD_AF": ["", "0.04"],
            "AF": ["", "0.05"],
        })
        tables = create_annotation_tables(df, ["Gene"])
        self.assertEqual(df.iloc[0].tolist(), ["", 0.0, 0.0, 0.0, ""])
        self.assertEqual(tables[0].iloc[0].tolist(), ["", 0.0, 0.0, 0.0])
        self.assertEqual(tables[5].iloc[0].tolist(), [0.0] * 5)

    def test_numeric_gene_subset_preserves_mixed_column_display(self):
        df = pd.DataFrame({
            "gnomAD exomes AF": [0, 0.02, ".", ""], "Gene": ["A", "A", "B", "B"],
        })
        gene = df.loc[df["Gene"] == "A"].copy()
        tables = create_annotation_tables(gene, ["Gene"])
        # The core table infers a float column, but the detailed table and
        # the shared display frame retain the original object values.
        self.assertEqual(tables[0]["gnomAD exomes AF"].map(str).tolist(), ["0.0", "0.02"])
        self.assertEqual(tables[5]["gnomAD exomes AF"].map(str).tolist(), ["0", "0.02"])
        self.assertEqual(gene["gnomAD exomes AF"].map(str).tolist(), ["0", "0.02"])
