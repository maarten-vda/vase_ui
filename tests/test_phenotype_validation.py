"""Known-diagnosis benchmarks for HPO metrics."""

import csv
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest

from vase_ui.phenotype_validation import load_diagnoses, write_comparison
from vase_ui.phenotypes import PhenotypeAnalysis


class PhenotypeValidationTests(unittest.TestCase):
    def setUp(self):
        folder = TemporaryDirectory()
        self.addCleanup(folder.cleanup)
        self.prefix = Path(folder.name) / "cohort"

    def test_diagnoses_with_and_without_header(self):
        path = self.prefix.with_suffix(".tsv")
        for header in ("", "\nproband_id\tcausative_gene\n"):
            path.write_text(header + "001\tA\n001\t A \n001\tB\n2\tA\n", encoding="utf-8-sig")
            self.assertEqual(load_diagnoses(path), {"001": {"A", "B"}, "2": {"A"}})

    def test_invalid_diagnoses(self):
        path = self.prefix.with_suffix(".tsv")
        for text in ("", "proband_id\tcausative_gene\n", "A", "1\t", "\tA", "1\tA\tX"):
            with self.subTest(text=text), self.assertRaises(ValueError):
                path.write_text(text)
                load_diagnoses(path)

    def read(self, name):
        with open(f"{self.prefix}_phenotype_{name}.tsv", encoding="utf-8") as source:
            return list(csv.DictReader(source, delimiter="\t"))

    def test_ranks_with_ties_missing_diagnoses_and_multiple_metrics(self):
        diagnoses = {"001": {"A", "D"}, "002": {"A", "B", "MISSING"}, "003": {"C"}}
        carriers = {"A": ("001", "002"), "B": ("001",), "C": ("001",), "D": ("001",)}
        analysis = PhenotypeAnalysis(
            profiles={"001": frozenset("X"), "002": frozenset("Y")},
            families={}, carriers=carriers, summaries={},
        )
        analysis.z_scores = {"A": -1., "B": -1., "C": 1., "D": None}
        results = iter([("jaccard", analysis, 1.5), ("lin_bma", analysis, 3.)])
        write_comparison(self.prefix, diagnoses, results)
        ranks = self.read("ranks")
        self.assertEqual(len(ranks), 12)
        self.assertEqual([row["status"] for row in ranks[:6]], [
            "ranked", "no_z_score", "ranked", "not_carried", "gene_absent",
            "unprofiled_or_outside_cohort",
        ])
        self.assertEqual([row["rank"] for row in ranks[:6]], ["2.5", "", "1.0", "", "", ""])
        jaccard, lin = self.read("metrics")
        self.assertEqual(jaccard["n_diagnoses"], "6")
        self.assertEqual(jaccard["n_profiled"], "5")
        self.assertEqual(jaccard["n_ranked"], "2")
        self.assertEqual(float(jaccard["median_causal_gene_rank"]), 1.75)
        self.assertEqual(float(jaccard["median_causal_gene_z_score"]), -1)
        self.assertEqual(float(jaccard["recall_at_1"]), .2)
        self.assertEqual(float(jaccard["recall_at_5"]), .4)
        self.assertEqual(float(jaccard["recall_at_10"]), .4)
        self.assertAlmostEqual(float(jaccard["mean_reciprocal_rank"]), .28)
        self.assertEqual(lin["ic_method"], "intrinsic")
        self.assertEqual(lin["metric"], "lin_bma")
        self.assertEqual(float(lin["runtime_seconds"]), 3)

    def test_no_eligible_diagnoses_and_no_rankable_diagnoses(self):
        for profiles, expected in (({}, ""), ({"001": frozenset("X")}, "0.0")):
            analysis = PhenotypeAnalysis(profiles, {}, {}, {})
            write_comparison(self.prefix, {"001": {"A"}}, [("jaccard", analysis, 1)])
            row, = self.read("metrics")
            self.assertEqual(row["median_causal_gene_rank"], "")
            self.assertEqual(row["median_causal_gene_z_score"], "")
            self.assertEqual(row["mean_reciprocal_rank"], expected)

    def test_auc_and_fdr_cutoffs_and_comparator_groups(self):
        analysis = PhenotypeAnalysis(
            {"01": frozenset("A"), "02": frozenset("B")}, {},
            {"G": ("01",), "H": ("01", "02"), "I": ("01",)},
            {g: {"HPO_FDR": q, "n_phenotyped_families": 2} for g, q in
             (("G", .05), ("H", .01), ("I", None))},
            {"G": 1., "H": 2., "I": None},
        )
        plots = []
        write_comparison(self.prefix, {"01": {"G"}, "02": {"missing"}}, [("lin_bma", analysis, .1)], plots)
        row, = self.read("metrics")
        self.assertAlmostEqual(float(row["recovery_auc_10"]), .45)
        self.assertAlmostEqual(float(row["recovery_auc_100"]), .495)
        thresholds = self.read("thresholds")
        self.assertEqual([r["n_passing_genes"] for r in thresholds], ["1", "2", "2"])
        self.assertEqual([float(r["recall"]) for r in thresholds], [0, .5, .5])
        plot, = plots
        self.assertEqual(plot.causal, [2])
        self.assertEqual(plot.others[0].tolist(), [1])
        self.assertEqual(plot.genes, [(2, 1., True), (2, 2., False)])
