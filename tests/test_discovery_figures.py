"""Synthetic checks for the training set, held-out ranks and discovery panels."""

from contextlib import redirect_stdout
from io import StringIO
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest
from unittest.mock import patch

import numpy as np
import pandas as pd

import make_go_enrichments
import run_vase_ui
from vase_ui import go_validation, reference_data
from vase_ui.gene_statistics import gene_carriers
from vase_ui.models import ReportOptions, VaseReport
from vase_ui.plots import discovery
from vase_ui.reports.html import _mean_go_enrichment


class GOValidationTests(unittest.TestCase):
    def test_zero_is_data_and_a_missing_aspect_has_no_mean(self):
        for score, expected in [(0, .5), ("", "No data"), (np.nan, "No data"), (None, "No data")]:
            frame = pd.DataFrame({"f_enrichment": [score], "p_enrichment": [.6], "c_enrichment": [.9]})
            self.assertEqual(_mean_go_enrichment(frame), expected)

    def test_holding_out_every_alias_and_excluding_training_genes_from_retrieval(self):
        records = {
            key: {"F": terms, "P": [], "C": []} for key, terms in
            [("U1", ["a", "b"]), ("U2", ["a"]), ("U3", ["b"]), ("U4", ["a"])]
        }
        genes = pd.DataFrame([["A", 1000, "U1"], ["A2", 10, "U1"], ["B", 1, "U2"], ["D", 6, ""]])
        folds = go_validation.validate_genes(genes, records).set_index("Gene")
        self.assertEqual(len(folds), 3)
        held = folds.loc["A, A2"]
        # With only B training, U4 scores more than A, U3 less.
        self.assertEqual(held.n_training, 1)
        self.assertEqual(held.n_candidates, 3)
        self.assertEqual((held.rank_min, held.rank_max), (2, 2))
        self.assertEqual((held.F_rank_min, held.F_rank_max), (2, 2))
        self.assertEqual((held.P_rank_min, held.P_rank_max), (1, 3))
        self.assertEqual((held.C_rank_min, held.C_rank_max), (1, 3))
        self.assertAlmostEqual(held.mean_go_enrichment, (2 + 1 + 1) / (3 * 4))
        self.assertEqual((folds.loc["B"].rank_min, folds.loc["B"].rank_max), (2, 3))
        self.assertEqual(folds.loc["D"].status, "no GO annotations")
        self.assertEqual(go_validation.validate_genes(genes.iloc[:2], records).iloc[0].status,
                         "no other training genes")

    def test_aspects_rank_separately_even_when_combined_weight_is_zero(self):
        records = {
            "A": dict(F=["f"], P=["p"], C=["c"]),
            "B": dict(F=["f"], P=["other"], C=["c"]),
            "C": dict(F=["other"], P=["p"], C=["c"]),
            "D": dict(F=["other"], P=["p"], C=["other"]),
        }
        genes = pd.DataFrame([["A", 1, "A"], ["B", 1, "B"]])
        settings = dict(frequency_exponent=1, annotation_exponent=1,
                        proband_scaling=True, aspect_weights=[1, 0, 0])
        folds = go_validation.validate_genes(genes, records, settings)
        held = folds.set_index("Gene").loc["B"]
        self.assertEqual((held.F_rank_min, held.F_rank_max), (1, 1))
        self.assertEqual((held.P_rank_min, held.P_rank_max), (3, 3))
        self.assertEqual((held.C_rank_min, held.C_rank_max), (1, 2))
        fig = discovery.validation_curve(folds, [.5, 1, 2, 5, 10, 25], "MANGO")
        self.assertEqual(len(fig.axes[0].lines), 5)

    def test_fully_tied_predictions_give_random_recovery(self):
        folds = pd.DataFrame({"n_candidates": [4, 5], "rank_min": [1, 1], "rank_max": [4, 5]})
        points = np.array([0, 1, 5, 10, 50, 100])
        np.testing.assert_allclose(go_validation.recovery_curve(folds, points), points)

    def test_offline_disables_both_uniprot_fallbacks(self):
        with patch.object(reference_data.requests, "get", side_effect=AssertionError):
            self.assertIsNone(reference_data.get_uniprot_from_gene_df(pd.DataFrame(), "A", offline=True))
            self.assertEqual(make_go_enrichments.add_uniprot_ids(
                pd.DataFrame([["A", 5]]), {}, offline=True).iloc[0, 2], "")


class DiscoveryPlotTests(unittest.TestCase):
    def setUp(self):
        self.sheets = {}
        for i, gene in enumerate(["A", "A", "B", "C"], 1):
            self.sheets[str(i)] = pd.DataFrame({
                "chrom": ["1"], "pos": [i], "ref": ["A"], "alts": ["T"], "SYMBOL": [gene],
                "FORMAT": ["GT"], str(i): ["0/1" if i < 4 else "0/0"],
            })
        ped = pd.DataFrame({"individual_id": list(self.sheets), "affected": 2, "sex": 1})
        scores = pd.DataFrame({
            "Key": ["U1", "U2"], "F_enrichment_norm": [0, .9], "P_enrichment_norm": [.6, .9],
            "C_enrichment_norm": [.9, .9],
        })
        self.report = VaseReport(Path("x.xlsx"), Path("x"), ped, self.sheets, ReportOptions(
            undiagnosed_ids={"1", "2"}, panel_filter=True, go_scores=scores), n_input_genes=7)

    def test_go_plot_uses_saved_background_percentiles(self):
        self.report.options.go_scores["mean_go_enrichment_norm"] = [.45, .99]
        with patch.object(discovery, "load_gene_map", return_value={"A": "U1", "B": "U2"}):
            plots = {name: fig for _, name, fig, _ in discovery.discovery_figures(self.report, None, None)}
        axis = plots["go_top_genes"].axes[0]
        self.assertEqual(axis.get_xlabel(), "MANGO percentile")
        np.testing.assert_allclose([bar.get_width() for bar in axis.patches], [.99, .45])

    def test_selection_recurrence_and_go_plots(self):
        carriers = gene_carriers(self.sheets, self.report.probands)
        self.assertEqual([n for _, n in discovery.filter_stages(self.report, carriers)], [7, 3, 2, 1, 1])
        terms = pd.DataFrame([["GO:1", "Process", 5, "P"]], columns=["GO_ID", "GO_Term", "Count", "aspect"])
        folds = pd.DataFrame({"Gene": ["A", "B"], "status": "evaluated", "n_candidates": [4, 4],
                              "rank_min": [1, 2], "rank_max": [1, 2], "rank_percent": [25, 50]})
        with patch.object(discovery, "load_gene_map", return_value={"A": "U1", "B": "U2"}):
            plots = {name: fig for _, name, fig, _ in discovery.discovery_figures(self.report, terms, folds)}
        self.assertEqual(set(plots), {"go_top_terms", "go_held_out_genes", "go_top_genes",
                                      "go_validation_curve", "gene_recurrence", "candidate_filtering"})
        np.testing.assert_array_equal(plots["gene_recurrence"].axes[0].collections[0].get_offsets(),
                                      [[2, 2], [1, 1]])
        np.testing.assert_allclose([bar.get_width() for bar in plots["go_top_genes"].axes[0].patches],
                                   [.9, .5])
        for fig in plots.values():
            fig.canvas.draw()

    def test_reused_score_file_and_matching_companions_in_full_plot_mode(self):
        data = Path(run_vase_ui.__file__).parent / "test_data"
        with TemporaryDirectory() as tmp:
            scores = Path(tmp) / "go.tsv"
            scores.write_text("Key\tF_enrichment_norm\tP_enrichment_norm\tC_enrichment_norm\nU1\t0\t0.6\t0.9\n")
            terms, folds = go_validation.companion_paths(scores)
            terms.write_text("GO_ID\tGO_Term\tCount\taspect\nGO:1\tProcess\t4\tP\n")
            folds.write_text("Gene\tstatus\tn_candidates\trank_min\trank_max\trank_percent\n"
                             "TRAIN\tevaluated\t4\t2\t3\t62.5\n")
            with (
                patch.object(discovery, "load_gene_map", return_value={"TP53": "U1"}),
                patch("vase_ui.plots.common.save_figure"),
                redirect_stdout(StringIO()),
            ):
                run_vase_ui.main([
                    "--input", str(data / "tooltip_annotations_vase.xlsx"), "--ped",
                    str(data / "tooltip_annotations.ped"), "--offline", "--output", tmp,
                    "--plots", "all", "--no-reports", "--make_go_enrichments", str(scores), "--figure-style", "thesis",
                ])
            root = Path(tmp) / "tooltip_annotations_vase_plots"
            self.assertTrue((root / "multi_panel/go_validation_legend.txt").is_file())
            self.assertTrue((root / "multi_panel/go_similarity_legend.txt").is_file())
            self.assertIn("random ranking", (root / "gene_discovery/go_validation_curve_legend.txt").read_text())
