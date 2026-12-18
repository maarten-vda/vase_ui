import io
import unittest
from unittest.mock import patch

import pandas as pd

from vase_ui import reference_data
from vase_ui.cohort_statistics import (
    calculate_cohort_stats,
    get_report_samples_by_family,
    write_cohort_stats,
)


class CohortStatisticsTests(unittest.TestCase):
    def setUp(self):
        self.ped = pd.DataFrame(
            [
                ("F1", "P1", "D", "M", "1", "2"),
                ("F1", "P2", "D", "M", "2", "2"),
                ("F1", "D", "0", "0", "1", "1"),
                ("F1", "M", "0", "0", "2", "1"),
                ("F2", "P3", "0", "0", "2", "2"),
            ],
            columns=["family_id", "individual_id", "father_id", "mother_id", "sex", "affected"],
        )
        self.samples = get_report_samples_by_family(
            {
                "F1": pd.DataFrame(columns=["P1", "P1%raw", "P2", "D%raw", "M", "other"]),
                "F2": pd.DataFrame(columns=["P3"]),
            },
            self.ped,
        )

    @staticmethod
    def variants(*rows):
        return pd.DataFrame(rows, columns=["Gene", "pos", "merged2"]).assign(
            chrom="1", ref="A", alts="C,G"
        )

    def test_distinct_sites_carriers_and_genes_keep_separate_denominators(self):
        self.assertEqual(self.samples["F1"], {"P1", "P2", "D", "M"})
        calls = {"P1": "1/2:15", "P2": "0|2:20"}
        variants = self.variants(
            ("A", 1, calls),
            ("A", 1, str(calls)),
            ("B", 1, {"P1": "1/2:15"}),
            ("A", 2, {"P1": "0/2", "P2": "1/."}),
            ("B", 3, {"P1": "0/1"}),
            ("C", 4, {"P1": "0/0", "P2": "./.", "D": "1/1"}),
            ("D", None, {"P1": "0/1"}),
            ("", 5, {"P2": "0/1"}),
        )
        stats = calculate_cohort_stats(self.ped, self.samples, variants)
        self.assertEqual(stats, [
            ("Number of probands", 3),
            ("Number of trios", 2),
            ("Number of doublets", 0),
            ("Number of singletons", 1),
            ("Number of unique genes", 4),
            ("Number of unique variants", 3),
            ("Number of variants scaled by probands", 4),
            ("Number of unique de novo variants", 0),
            ("Number of de novo variants scaled by probands", 0),
            ("Number of unique homozygous variants", 0),
            ("Number of homozygous variants scaled by how many probands they are found in", 0),
            ("Number of unique heterozygous variants", 3),
            ("Number of heterozygous variants scaled by probands", 4),
            ("Number of unique hemizygous variants", 0),
            ("Number of hemizygous variants scaled by probands", 0),
            ("Number of unique recurrent variants", 0),
            ("Number of recurrent variants scaled by number of probands", 0),
            ("Number of genes with recurrent variants", 0),
            ("Number of compound heterozygous probands", 1),
        ])

    def test_recurrence_tracks_carried_alleles_across_families_and_overlapping_genes(self):
        variants = self.variants(
            ("A", 1, {"P1": "1/2", "P2": "0/1"}),
            ("A", 1, {"P3": "0/2"}),
            ("B", 1, {"P1": "1/2", "P2": "0/1"}),
            ("B", 1, {"P3": "0/2"}),
            ("C", 2, {"P1": "0/1", "P3": "0/2"}),
        )
        variants["Annotated ALT indices"] = ["1", "2", "2", "2", ""]
        variants["alts"] = ["C,G", "G,C", "C,G", "G,C", "C,G"]
        counts = dict(calculate_cohort_stats(self.ped, self.samples, variants))
        self.assertEqual(counts["Number of unique recurrent variants"], 1)
        self.assertEqual(counts["Number of recurrent variants scaled by number of probands"], 3)
        self.assertEqual(counts["Number of genes with recurrent variants"], 1)

    def test_de_novo_requires_both_parent_headers_and_complete_reference_calls(self):
        shared = {"P1": "0|2", "P2": "1/1", "D": "0|0:30", "M": "0:18"}
        variants = self.variants(
            ("A", 1, shared),
            ("A", 1, shared),
            ("A", 2, {"P1": "0/1", "D": "0/.", "M": "0/0"}),
            ("A", 3, {"P1": "0/1", "D": "0/0", "M": "0|1"}),
            ("A", 4, {"P1": "0/1", "D": "0/0"}),
            ("A", 5, {"P3": "0/1", "D": "0/0", "M": "0/0"}),
        )
        stats = dict(calculate_cohort_stats(self.ped, self.samples, variants))
        self.assertEqual(stats["Number of unique de novo variants"], 1)
        self.assertEqual(stats["Number of de novo variants scaled by probands"], 2)

        self.samples["F1"].remove("M")
        stats = dict(calculate_cohort_stats(self.ped, self.samples, variants))
        self.assertEqual(stats["Number of doublets"], 2)
        self.assertEqual(stats["Number of unique de novo variants"], 0)

    def test_compound_heterozygosity_requires_different_positions_even_for_split_alts(self):
        variants = self.variants(
            ("A", 10, {"P1": "0/1", "P2": "0/1"}),
            ("A", 10, {"P1": "0/1", "P2": "0/1"}),
            ("A", 11, {"P1": "0/1", "P2": "1/1"}),
        )
        variants["alts"] = ["C", "G", "C"]
        counts = dict(calculate_cohort_stats(self.ped, self.samples, variants))
        self.assertEqual(counts["Number of compound heterozygous probands"], 1)

    def test_repeated_parent_is_one_parent_and_cannot_support_a_de_novo(self):
        self.ped.loc[self.ped.individual_id == "P1", "mother_id"] = "D"
        variants = self.variants(("A", 1, {"P1": "0/1", "D": "0/0"}))
        counts = dict(calculate_cohort_stats(self.ped, self.samples, variants))
        self.assertEqual(counts["Number of trios"], 1)
        self.assertEqual(counts["Number of doublets"], 1)
        self.assertEqual(counts["Number of unique de novo variants"], 0)

    def test_lazy_x_gene_lookup_and_explicit_empty_override_in_tsv_writer(self):
        variants = self.variants(
            ("XGENE", 1, {"P1": "2|2", "P2": "2|2"}),
            ("XGENE", 2, {"P1": "1"}),
        ).assign(chrom="X")
        output = io.StringIO()
        with patch.object(reference_data, "load_x_genes", return_value=["XGENE"]) as load:
            calculate_cohort_stats(self.ped, self.samples, pd.DataFrame())
            write_cohort_stats(self.ped, self.samples, variants, output, x_genes=set())
            load.assert_not_called()
            stats = dict(calculate_cohort_stats(self.ped, self.samples, variants))
            load.assert_called_once_with()

        self.assertEqual(stats["Number of unique homozygous variants"], 1)
        self.assertEqual(stats["Number of unique hemizygous variants"], 2)
        self.assertEqual(stats["Number of hemizygous variants scaled by probands"], 2)
        self.assertIn("Number of unique hemizygous variants\t0\n", output.getvalue())
