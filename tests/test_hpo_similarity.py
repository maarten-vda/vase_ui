"""Semantic similarities on a small ontology with multiple inheritance."""

import json
from math import log
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest

from vase_ui.hpo_similarity import (
    METRICS, ROOT, ancestor_sets, intrinsic_ic, load_hierarchy, make_scorer,
)


class HPOSimilarityTests(unittest.TestCase):
    def setUp(self):
        self.graph = {
            ROOT: [], "A": [ROOT], "B": ["A"], "C": ["A"], "D": ["B", "C"],
            "E": ["B", "C"], "F": [ROOT],
        }
        self.ic = intrinsic_ic(self.graph)

    def test_load_and_check_hierarchy(self):
        with TemporaryDirectory() as directory:
            path = Path(directory) / "hpo.json"
            path.write_text(json.dumps(self.graph))
            self.assertEqual(load_hierarchy(path), self.graph)
            for invalid in (
                {}, self.graph | {"A": []}, self.graph | {"B": ["missing"]}, self.graph | {"A": ["D"]},
            ):
                with self.subTest(invalid=invalid), self.assertRaises(ValueError):
                    path.write_text(json.dumps(invalid))
                    load_hierarchy(path)

    def test_intrinsic_ic_counts_unique_descendants(self):
        self.assertEqual(ancestor_sets(self.graph)["D"], {ROOT, "A", "B", "C", "D"})
        self.assertEqual(self.ic[ROOT], 0.0)
        self.assertAlmostEqual(self.ic["A"], 1 - log(5) / log(7))
        self.assertAlmostEqual(self.ic["B"], 1 - log(3) / log(7))
        self.assertEqual(self.ic["D"], 1.0)
        self.assertEqual(intrinsic_ic({ROOT: []}), {ROOT: 0.0})

    def test_expansion_excludes_universal_root(self):
        for metric, expected in (
            ("jaccard", 0.0),
            ("ancestor_jaccard", 3 / 5),
            ("simgic", (self.ic["A"] + 2 * self.ic["B"]) / (self.ic["A"] + 2 * self.ic["B"] + 2)),
        ):
            with self.subTest(metric=metric):
                score = make_scorer(metric, self.graph, self.ic)
                self.assertAlmostEqual(score(frozenset("D"), frozenset("E")), expected)
                self.assertEqual(score(frozenset("D"), frozenset("F")), 0.0)

    def test_mica_and_symmetric_directional_means(self):
        # D and E share B and C. C carries more information in this reference.
        ic = {ROOT: 0, "A": 0.25, "B": 1, "C": 2, "D": 3, "E": 4, "F": 1}
        for metric, expected_de, expected_ce in (
            ("resnik_bma", 2, 2),
            ("lin_bma", 4 / 7, 4 / 6),
            ("jiang_bma", 1 / 4, 1 / 3),
        ):
            with self.subTest(metric=metric):
                score = make_scorer(metric, self.graph, ic)
                self.assertAlmostEqual(score(frozenset("D"), frozenset("E")), expected_de)
                self.assertAlmostEqual(score(frozenset("C"), frozenset("E")), expected_ce)
                a, b = frozenset("CD"), frozenset("E")
                expected = ((expected_de + expected_ce) / 2 + expected_ce) / 2
                self.assertAlmostEqual(score(a, b), expected)
                self.assertEqual(score(a, b), score(b, a))

    def test_leaf_identity_and_unknown_ids(self):
        for metric in METRICS:
            with self.subTest(metric=metric):
                score = make_scorer(metric, self.graph, self.ic)
                self.assertEqual(score(frozenset("D"), frozenset("D")), 1.0)
                self.assertEqual(score(frozenset("X"), frozenset("X")), 1.0)
                self.assertEqual(score(frozenset("X"), frozenset("D")), 0.0)
                self.assertEqual(score(frozenset(), frozenset("D")), 0.0)

    def test_zero_information_and_required_references(self):
        for metric in ("simgic", "lin_bma"):
            score = make_scorer(metric, self.graph, dict.fromkeys(self.graph, 0.0))
            self.assertEqual(score(frozenset("A"), frozenset("B")), 0.0)
        with self.assertRaises(ValueError):
            make_scorer("invalid")
        with self.assertRaises(ValueError):
            make_scorer("ancestor_jaccard")
        with self.assertRaises(ValueError):
            make_scorer("resnik_bma", self.graph)
        self.assertEqual(make_scorer("jaccard")(frozenset("AB"), frozenset("AC")), 1 / 3)
