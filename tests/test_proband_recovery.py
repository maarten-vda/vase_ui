"""Check count weighting independently of training and ranking."""
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest

import numpy as np
import pandas as pd

from vase_ui.optimise import metrics, nested_cv, recovery_diagnostics
from vase_ui.params import load_params
from vase_ui.scoring import Seeds, training_weights


class ProbandRecoveryTests(unittest.TestCase):
    def test_exponent_settings(self):
        params = load_params()
        for model in ("go", "humap"):
            self.assertEqual(params["optimisation"][model]["proband_exponent"], [0, .25, .5, .75, 1])
        with TemporaryDirectory() as directory:
            path = Path(directory) / "params.toml"
            for invalid in ("[go]\nproband_exponent=-0.1", "[optimisation]\nproband_recovery_weight=1.1",
                            "[optimisation.humap]\nproband_exponent=[1.5]"):
                path.write_text(invalid)
                with self.assertRaises(ValueError):
                    load_params(path)

    def test_aliases_and_mask(self):
        seeds = Seeds(pd.DataFrame([("A", 5, "X"), ("B", 4, "X"), ("C", 16, "Y")]), ["X", "Y"], "")
        training = seeds.training([0])
        for exponent, expected in [(0, 1), (.5, 3), (1, 9)]:
            np.testing.assert_array_equal(training_weights(training, {"proband_exponent": exponent}), [expected, 0])

    def test_weighted_ties(self):
        folds = pd.DataFrame(dict(rank_min=[1, 3], rank_max=[2, 4], n_candidates=4,
                                  rank_percent=[37.5, 87.5], proband_count=[9, 1]))
        params = load_params()
        params["validation"]["recovery_thresholds"] = [25]
        for weight, expected in [(0, .125), (.5, .175), (1, .225)]:
            params["optimisation"].update(partial_auc_limit=.25, proband_recovery_weight=weight)
            result = metrics(folds, params)
            self.assertAlmostEqual(result["partial_auc"], expected)
            self.assertEqual(result["recovery_top_25pct"], 25)
            self.assertEqual(result["proband_recovery_top_25pct"], 45)

    def test_nested_objective_reports(self):
        class Model:
            keys = list("ABCDEFGH")
            def score(self, training, settings):
                scores = np.array([1, 1, 1, -1, 0, 0, 0, 0])
                return -scores if settings["proband_exponent"] else scores

        seeds = Seeds(pd.DataFrame([(k, n, k) for k, n in zip("ABCD", [1, 2, 5, 20])]), Model.keys, "")
        params = load_params()
        config = params["optimisation"]
        config.update(inner_folds=2, outer_folds=4, refinement_rounds=0, partial_auc_limit=.1)
        config["humap"] = {k: [v] for k, v in params["humap"].items()}
        config["humap"]["proband_exponent"] = [0, 1]
        _, outer, _, final = nested_cv(Model(), seeds, "humap", params)
        with TemporaryDirectory() as directory:
            root = Path(directory)
            recovery_diagnostics(root, "humap", final, outer, params, True)
            self.assertTrue((root / "recovery_tradeoff.pdf").is_file())
            winners = pd.read_csv(root / "objective_optima.tsv", sep="\t").set_index("objective")
            self.assertEqual(winners.loc["gene", "proband_exponent"], 0)
            self.assertEqual(winners.loc["proband", "proband_exponent"], 1)
            self.assertEqual(len(pd.read_csv(root / "recurrence_recovery.tsv", sep="\t")), 12)
            self.assertEqual(len(pd.read_csv(root / "pareto_frontier.tsv", sep="\t")), 2)
