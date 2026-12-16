import tempfile
import unittest
from pathlib import Path
from unittest.mock import patch

import pandas as pd

import process_multisample_sheet


class CohortStatsTests(unittest.TestCase):
    def setUp(self):
        self.ped = pd.DataFrame(
            [
                ["F1", "P1", "D1", "M1", 1, 2],
                ["F1", "D1", "0", "0", 1, 1],
                ["F1", "M1", "0", "0", 2, 1],
                ["F2", "P2", "D2", "M2", 2, 2],
                ["F2", "D2", "0", "0", 1, 1],
                ["F2", "M2", "0", "0", 2, 1],
                ["F3", "P3", "0", "0", 1, 2],
            ],
            columns=["family_id", "individual_id", "father_id", "mother_id", "sex", "affected"],
        )
        self.report_samples = {
            "F1": {"P1", "D1", "M1"},
            "F2": {"P2", "D2"},
            "F3": {"P3"},
        }

    def make_variant(self, gene, position, calls):
        return {
            "chrom": "1",
            "pos": position,
            "ref": "A",
            "alts": "C",
            "Gene": gene,
            "merged2": str({sample_id: f"{genotype}:20,10" for sample_id, genotype in calls.items()}),
        }

    def test_calculates_family_and_weighted_variant_counts(self):
        variants = pd.DataFrame(
            [
                self.make_variant("GENE1", 101, {"P1": "1/1", "P2": "1/1"}),
                self.make_variant("GENE2", 102, {"P1": "0/1", "P2": "0/1"}),
                self.make_variant("XGENE", 103, {"P1": "1/1"}),
                self.make_variant("GENE4", 104, {"P1": "0/1"}),
                self.make_variant("GENE4", 105, {"P1": "0/1"}),
            ]
        )

        with patch.object(process_multisample_sheet, "x_genes", {"XGENE"}):
            stats = dict(
                process_multisample_sheet.calculate_cohort_stats(
                    self.ped, self.report_samples, variants
                )
            )

        self.assertEqual(stats["Number of probands"], 3)
        self.assertEqual(stats["Number of trios"], 1)
        self.assertEqual(stats["Number of doublets"], 1)
        self.assertEqual(stats["Number of singletons"], 1)
        self.assertEqual(stats["Number of unique genes"], 4)
        self.assertEqual(stats["Number of unique variants"], 5)
        self.assertEqual(stats["Number of variants scaled by probands"], 7)
        self.assertEqual(stats["Number of unique homozygous variants"], 2)
        self.assertEqual(
            stats["Number of homozygous variants scaled by how many probands they are found in"],
            3,
        )
        self.assertEqual(stats["Number of unique heterozygous variants"], 3)
        self.assertEqual(stats["Number of heterozygous variants scaled by probands"], 4)
        self.assertEqual(stats["Number of unique hemizygous variants"], 1)
        self.assertEqual(stats["Number of hemizygous variants scaled by probands"], 1)
        self.assertEqual(stats["Number of unique recurrent variants"], 2)
        self.assertEqual(stats["Number of recurrent variants scaled by number of probands"], 4)
        self.assertEqual(stats["Number of genes with recurrent variants"], 2)
        self.assertEqual(stats["Number of compound heterozygous probands"], 1)

    def test_counts_de_novo_variants_only_when_both_parents_are_reference(self):
        variants = pd.DataFrame(
            [
                self.make_variant(
                    "GENE1", 101,
                    {"P1": "0/1", "D1": "0/0", "M1": "0/0", "P2": "0/1", "D2": "0/0"},
                ),
                self.make_variant(
                    "GENE2", 102, {"P1": "0/1", "D1": "0/1", "M1": "0/0"}
                ),
                self.make_variant("GENE3", 103, {"P3": "0/1"}),
            ]
        )

        stats = dict(
            process_multisample_sheet.calculate_cohort_stats(
                self.ped, self.report_samples, variants
            )
        )

        self.assertEqual(stats["Number of unique variants"], 3)
        self.assertEqual(stats["Number of variants scaled by probands"], 4)
        self.assertEqual(stats["Number of unique de novo variants"], 1)
        self.assertEqual(stats["Number of de novo variants scaled by probands"], 1)

    def test_counts_phased_homozygous_and_haploid_hemizygous_calls(self):
        ped = pd.DataFrame(
            [
                ["F1", "P1", "0", "0", 1, 2],
                ["F2", "P2", "0", "0", 1, 2],
            ],
            columns=["family_id", "individual_id", "father_id", "mother_id", "sex", "affected"],
        )
        first_report = pd.DataFrame(
            [
                ["1", 101, "A", "C", "GENE1", "Homozygous", "1|1:20,10"],
                ["X", 102, "G", "T", "XGENE", "Hemizygous", "1:0,10"],
            ],
            columns=["chrom", "pos", "ref", "alts", "Gene", "P1", "P1%raw"],
        )
        haploid_first_report = pd.DataFrame(
            [["X", 103, "C", "T", "XGENE", "Hemizygous", "1:0,10"]],
            columns=["chrom", "pos", "ref", "alts", "Gene", "P2", "P2%raw"],
        )

        with (
            patch.object(process_multisample_sheet, "gene_dict", {"GENE1": "U1", "XGENE": "U2"}),
            patch.object(
                process_multisample_sheet,
                "uniprot_db_dict",
                {
                    "U1": {"gene_name": "Gene 1", "length": 100},
                    "U2": {"gene_name": "Gene X", "length": 100},
                },
            ),
            patch.object(process_multisample_sheet, "x_genes", {"XGENE"}),
            patch.object(process_multisample_sheet, "probands_list", ["P1", "P2"], create=True),
            patch.object(process_multisample_sheet, "male_probands_list", ["P1", "P2"], create=True),
        ):
            concatenated, _, _, _ = process_multisample_sheet.concatenate_dfs(
                {"F1": first_report, "F2": haploid_first_report}
            )
            stats = dict(
                process_multisample_sheet.calculate_cohort_stats(
                    ped, {"F1": {"P1"}, "F2": {"P2"}}, concatenated
                )
            )

        self.assertEqual(stats["Number of unique homozygous variants"], 1)
        self.assertEqual(
            stats["Number of homozygous variants scaled by how many probands they are found in"],
            1,
        )
        self.assertEqual(stats["Number of unique hemizygous variants"], 2)
        self.assertEqual(stats["Number of hemizygous variants scaled by probands"], 2)

    def test_report_sample_detection_uses_header_columns(self):
        sheets = {
            "F1": pd.DataFrame(columns=["P1", "D1", "M1"]),
            "F2": pd.DataFrame(columns=["P2", "D2"]),
        }

        samples = process_multisample_sheet.get_report_samples_by_family(sheets, self.ped)

        self.assertEqual(samples["F1"], {"P1", "D1", "M1"})
        self.assertEqual(samples["F2"], {"P2", "D2"})

    def test_writes_two_column_tsv(self):
        with tempfile.TemporaryDirectory() as temp_dir:
            output_path = Path(temp_dir) / "stats.tsv"
            process_multisample_sheet.write_cohort_stats(
                self.ped, self.report_samples, pd.DataFrame(), output_path
            )

            output = pd.read_csv(output_path, sep="\t")

        self.assertEqual(list(output.columns), ["Statistic", "Count"])
        self.assertEqual(output.loc[0].to_dict(), {"Statistic": "Number of probands", "Count": 3})


if __name__ == "__main__":
    unittest.main()
