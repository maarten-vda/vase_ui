import unittest

import numpy as np
import pandas as pd

from vase_ui.intersections import (
    add_intersection_columns,
    get_gene_variant_sets,
    get_intersection_counts,
    normalize_variant_component,
)


class IntersectionTests(unittest.TestCase):
    columns = ["Gene", "chrom", "pos", "ref", "alts"]

    def test_numeric_components_and_numeric_strings(self):
        for value, expected in [
            (10, "10"), (10.0, "10"), (np.int64(10), "10"), (np.float32(10), "10"),
            (10.5, "10.5"), ("10.0", "10.0"), ("01", "01"), (" 10 ", " 10 "),
        ]:
            with self.subTest(value=value, kind=type(value)):
                self.assertEqual(normalize_variant_component(value), expected)

    def test_repeated_variants_are_unique_within_each_gene_across_sheets(self):
        first = pd.DataFrame([
            ("A", 1, 10, "G", "T"),
            ("A", 1, 10, "G", "T"),
            ("B", 1, 10, "G", "T"),
        ], columns=self.columns)
        second = pd.DataFrame([
            ("A", "1", 10.0, "G", "T"),
            ("B", "1", 10.0, "G", "C"),
        ], columns=self.columns)
        variants = get_gene_variant_sets({"F1": first, "F2": second})
        shared = ("1", "10", "G", "T")
        self.assertEqual(variants, {"A": {shared}, "B": {shared, ("1", "10", "G", "C")}})

    def test_incomplete_sheets_and_missing_components_are_skipped(self):
        incomplete = pd.DataFrame([("A", 1, 10, "G")], columns=self.columns[:-1])
        rows = pd.DataFrame([
            (None, 1, 11, "G", "T"),
            ("", 1, 12, "G", "T"),
            ("A", pd.NA, 13, "G", "T"),
            ("A", 1, np.nan, "G", "T"),
            ("A", 1, 15, None, "T"),
            ("A", 1, 16, "G", None),
            ("B", 1, 17, "G", ""),
        ], columns=self.columns)
        # An empty allele string survives the existing null check.
        self.assertEqual(
            get_gene_variant_sets({"F1": incomplete, "F2": rows}),
            {"B": {("1", "17", "G", "")}},
        )

    def test_full_alternate_field_and_chromosome_spelling_distinguish_variants(self):
        rows = pd.DataFrame([
            ("A", "1", 10, "G", "T,C"),
            ("A", "1", 10, "G", "C,T"),
            ("A", "1", 10, "G", "T, C"),
            ("A", "chr1", 10, "G", "T,C"),
        ], columns=self.columns)
        variants = get_gene_variant_sets({"F1": rows})
        self.assertEqual(variants["A"], {
            ("1", "10", "G", "T,C"),
            ("1", "10", "G", "C,T"),
            ("1", "10", "G", "T, C"),
            ("chr1", "10", "G", "T,C"),
        })
        peer = {"A": {("1", "10", "G", "T"), ("1", "10", "G", "C")}}
        counts = get_intersection_counts(variants, {"peer.xlsx": peer})
        self.assertEqual(counts["peer.xlsx"], {"A": 0})

    def test_peer_order_and_zero_counts_in_statistics(self):
        first = ("1", "10", "A", "G")
        second = ("1", "20", "C", "T")
        current = {"A": {first, second}, "B": {second}}
        peers = {
            "z.xlsx": {"A": {first, second}, "C": {first}},
            "a.xlsx": {"A": {first}, "B": {second}},
        }
        counts = get_intersection_counts(current, peers)
        self.assertNotIn("B", counts["z.xlsx"])
        self.assertEqual(counts["z.xlsx"]["B"], 0)
        self.assertEqual(counts["a.xlsx"], {"A": 1, "B": 1})

        stats = pd.DataFrame({"Gene": ["B", "A", "C"], "total_n_variants": [1, 2, 0]})
        result = add_intersection_columns(stats, counts)
        self.assertIs(result, stats)
        pd.testing.assert_frame_equal(result, pd.DataFrame({
            "Gene": ["B", "A", "C"],
            "total_n_variants": [1, 2, 0],
            "shared_gene_z.xlsx": [False, True, False],
            "shared_gene_a.xlsx": [True, True, False],
            "n_isec_z.xlsx": [0, 2, 0],
            "n_isec_a.xlsx": [1, 1, 0],
        }))

    def test_genes_with_no_shared_sites_still_match_by_symbol(self):
        counts = get_intersection_counts(
            {"A": {("1", "1", "A", "G")}, "B": {("1", "1", "A", "G")}},
            {"other.xlsx": {"A": {("1", "1", "A", "C")}}},
        )
        stats = add_intersection_columns(pd.DataFrame({"Gene": ["A", "B"]}), counts)
        self.assertEqual(stats["n_isec_other.xlsx"].tolist(), [0, 0])
        self.assertEqual(stats["shared_gene_other.xlsx"].tolist(), [True, False])
