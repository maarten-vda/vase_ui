"""Offline, analytically checkable networks and end-to-end model runs."""

from contextlib import redirect_stderr, redirect_stdout
import gzip
import json
from io import StringIO
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest
from unittest.mock import patch

import numpy as np
import pandas as pd

import run_vase_ui
from vase_ui import loader, reference_data
from vase_ui.go_validation import GoModel
from vase_ui.humap import ConvergenceError, Humap
from vase_ui.optimise import (best_weight_mix, calibrate_cutoffs, grid, neighbours, nested_cv,
                              partial_auc, recovery_percentages, recovery_table)
from vase_ui.params import load_params, write_params
from vase_ui.scoring import Seeds, leave_one_out, read_genes, retrieval


class ScoringTests(unittest.TestCase):
    def setUp(self):
        folder = TemporaryDirectory()
        self.addCleanup(folder.cleanup)
        self.root = Path(folder.name)
        self.genes = self.root / "genes.tsv"
        self.pairs = self.root / "network.pairsWprob"
        self.pairs.write_text("A\tB\t0.8\nB\tC\t0.3\nD\tE\t1\n")
        self.model = Humap(self.pairs)
        self.params = load_params()
        self.config = self.root / "custom.toml"
        self.settings = self.params["humap"]

    def test_standalone_convergence(self):
        self.genes.write_text("BRCA1\nBRCA2\nRAD51\n")
        self.pairs.write_text("P38398\tP51587\t1\nP51587\tQ06609\t1\nQ06609\tP04637\t1\n")
        run_vase_ui.main(["--optimise-humap-rwr-convergence", str(self.genes),
                          "--humap", str(self.pairs), "--output", str(self.root), "--offline",
                          "--plots", "all"])
        root = self.root / "humap_convergence"
        folds = pd.read_csv(root / "folds.tsv", sep="\t")
        summary = pd.read_csv(root / "summary.tsv", sep="\t")
        self.assertEqual(len(summary), 14)
        self.assertTrue(folds.groupby("fold").held.nunique().eq(1).all())
        self.assertTrue(summary.loc[summary.max_iterations == 10, "convergence_rate"].eq(0).all())
        self.assertTrue(folds.loc[~folds.converged, "average_precision"].isna().all())
        self.assertTrue(folds.loc[folds.tolerance == 1e-10, "overlap_at_10"].eq(1).all())
        self.assertTrue((root / "convergence.pdf").is_file())
        self.assertFalse((self.root / "optimised_params.toml").exists())

    def test_headerless_and_labelled_network_closed_form_and_isolates(self):
        training = np.array([4., 0., 1., 0., 0.])
        self.pairs.write_text("uniprot1\tuniprot2\tsvm_score\n" + self.pairs.read_text())
        self.assertEqual(Humap(self.pairs).keys, list("ABCDE"))
        self.settings["tolerance"] = 1e-11
        a = self.model.adjacency.toarray()
        d = np.diag(a.sum(axis=1) ** -.5)
        expected = np.linalg.solve(np.eye(5) - .6 * d @ a @ d, .4 * training / 5)
        actual = self.model.score(training, self.settings)
        np.testing.assert_allclose(actual, expected, atol=1e-10)
        self.assertGreater(actual[0], actual[2])
        self.assertEqual(actual[3], 0.)
        for exponent in [0., .25, 1.]:
            operator = self.model.operator(dict(self.settings, degree_exponent=exponent))
            self.assertAlmostEqual(max(abs(np.linalg.eigvals(operator.toarray()))), 1.)
        filtered = self.model.score(training, dict(self.settings, minimum_interaction_score=.5))
        self.assertEqual(len(filtered), 5)
        self.assertAlmostEqual(filtered[2], .08)
        with self.assertRaises(ConvergenceError):
            self.model.score(training, dict(self.settings, max_iterations=1))
        with self.assertRaisesRegex(ValueError, "No training"):
            self.model.score(np.zeros(5), self.settings)

    def test_uniform_weighted_and_alias_folds(self):
        mapping = {"X": "A", "X2": "A", "Y": "B"}
        self.genes.write_text("X\nX2\nY\nunknown\n")
        uniform = read_genes(self.genes, gene_map=mapping, offline=True)
        self.genes.write_text("X\t1\nY\t1\nunknown\t1\n")
        pd.testing.assert_frame_equal(uniform, read_genes(self.genes, gene_map=mapping, offline=True))
        self.genes.write_text("X\t30\nX2\t5\nY\t1\nunknown\t10\n")
        weighted = read_genes(self.genes, gene_map=mapping, offline=True)
        seeds = Seeds(weighted, self.model.keys, self.model.missing_status)
        np.testing.assert_array_equal(seeds.weights, [35, 1, 0, 0, 0])
        unscaled = self.model.score(seeds.weights, dict(self.settings, proband_scaling=False))
        np.testing.assert_allclose(unscaled, self.model.score(np.array([1., 1., 0., 0., 0.]), self.settings))
        self.assertFalse(np.allclose(unscaled, self.model.score(seeds.weights, self.settings)))
        folds = leave_one_out(self.model, seeds, self.settings, "score").set_index("Gene")
        self.assertEqual(folds.loc["unknown", "status"], "absent from hu.MAP")
        self.assertEqual(folds.loc["X, X2", "n_candidates"], 4)
        self.assertAlmostEqual(folds.loc["X, X2", "score"],
                               self.model.score(np.array([0, 1, 0, 0, 0]), self.settings)[0])
        for bad in ["X\t0", "Y\t1.2", "X\nY\t2", "X\t", "\t2", "Gene\tCount"]:
            self.genes.write_text(bad)
            with self.assertRaises(ValueError):
                read_genes(self.genes, gene_map=mapping, offline=True)

    def test_legacy_mango_scores_rank_weighted_means_once_and_preserve_ties(self):
        path = self.root / "go.tsv"
        scores = pd.DataFrame({"Key": list("ABCDE"), "mean_go_enrichment": [.6, .6, .7, .3, None],
                               **{f"{a}_enrichment_norm": [1, .5, .3, .4, None] for a in "FPC"}})
        scores.to_csv(path, sep="\t", index=False)
        loaded = loader.load_go_scores(path, None)
        np.testing.assert_allclose(loaded.mean_go_enrichment_norm, [.5, .5, 1., .25, np.nan])
        loaded.iloc[:2].to_csv(path, sep="\t", index=False)
        self.assertEqual(loader.load_go_scores(path, None).mean_go_enrichment_norm.tolist(), [.5, .5])
        loaded["mean_go_enrichment_norm"] = 1.2
        loaded.to_csv(path, sep="\t", index=False)
        with self.assertRaisesRegex(ValueError, "mean_go_enrichment_norm"):
            loader.load_go_scores(path, None)

    def test_mango_aspect_refinement_cli(self):
        parser = run_vase_ui.cli.build_parser()
        flag = "--optimise-mango-aspect-weights"
        for argv in ([flag, "genes.tsv"], ["--optimise", "--make_go_enrichments", "genes.tsv", flag]):
            args = parser.parse_args(argv)
            self.assertEqual(run_vase_ui.cli.validate_args(parser, args), [])
            self.assertEqual((args.optimise, args.make_go_enrichments), ("", "genes.tsv"))
        for argv in ([flag], [flag, "--optimise", "--make_humap_rwr", "genes.tsv"],
                     ["--optimise", "a.tsv", flag, "b.tsv"],
                     ["--optimise", flag, "--optimise-use-cached", "saved", "--plots", "all"]):
            with redirect_stderr(StringIO()), self.assertRaises(SystemExit):
                run_vase_ui.cli.validate_args(parser, parser.parse_args(argv))

    def test_weight_refinement_finds_intermediate_mix_on_inner_folds(self):
        model = GoModel({k: dict(F=["x"], P=[], C=[]) for k in "ABCDEFGHIJ"})
        seeds = Seeds(pd.DataFrame([(x, 1, x) for x in "ABCDE"]), model.keys, "")
        config = self.params["optimisation"]
        config.update(outer_folds=3, inner_folds=2, refinement_rounds=3,
                      refinement_centres=2, partial_auc_limit=1.)
        config["go"] = dict(frequency_exponent=[1.], annotation_exponent=[1.],
                            proband_scaling=[True], aspect_weights=[[1, 0, 0], [2, 0, 0]])
        def score(training, settings):
            f, p, c = settings["aspect_weights"]
            distance = abs(p - .375) + c
            return np.array([1 - distance] * 5 + [.95, .81, .7, .5, .4])

        with patch.object(model, "score", side_effect=score):
            _, _, _, fixed = nested_cv(model, seeds, "go", self.params)
            self.assertEqual(fixed.refinement_round.max(), 0)
            config["refine_aspect_weights"] = True
            winner, _, inner, final = nested_cv(model, seeds, "go", self.params)
        self.assertEqual(winner["aspect_weights"], [.625, .375, 0])
        self.assertEqual(final.refinement_round.eq(0).sum(), 1)
        self.assertEqual(final.loc[final.selected, "refinement_round"].item(), 2)
        self.assertEqual(inner.loc[inner.selected, "aspect_weights"].tolist(), [[.625, .375, 0]] * 3)
        for weights in final.aspect_weights:
            self.assertAlmostEqual(sum(weights), 1.)
            self.assertGreaterEqual(min(weights), 0)
        self.assertFalse(final.aspect_weights.map(tuple).duplicated().any())

    def test_weight_grid_finds_a_narrow_improvement_after_flat_rounds(self):
        model = GoModel({str(k): dict(F=[], P=[], C=[]) for k in range(200)})
        seeds = Seeds(pd.DataFrame([(str(x), 1, str(x)) for x in range(5)]), model.keys, "")
        # At least one competitor outranks each held-out protein except
        # at or within the boundaries of .63 < process weight < .64.
        model.ranks = np.ones((200, 3))
        model.ranks[:5] = [100, 100, 100]
        model.ranks[5] = [163, 63, 163]
        model.ranks[6] = [36, 136, 36]
        config = self.params["optimisation"]
        config.update(outer_folds=3, inner_folds=2, refinement_rounds=3, refine_aspect_weights=True,
                      refinement_centres=1, aspect_weight_units=1000)
        config["go"] = dict(frequency_exponent=[1.], annotation_exponent=[1.],
                            proband_scaling=[True], aspect_weights=[[1, 0, 0]])
        with patch.object(model, "aspects"):
            winner, _, inner, final = nested_cv(model, seeds, "go", self.params)
        self.assertTrue(.63 < winner["aspect_weights"][1] < .64)
        for table in [final, *(g for _, g in inner.groupby("outer_fold"))]:
            selected = table[table.selected].iloc[0]
            self.assertTrue(.63 < selected.aspect_weights[1] < .64)
            self.assertGreater(selected.partial_auc, table[table.weight_grid_parent.isna()].partial_auc.max())
            self.assertGreater(table.weight_grid_regions.sum(), 0)

    def test_weight_grid_matches_exhaustive_search_with_ties(self):
        keys = list("ABCDEFGHIJKLM")
        model = GoModel({key: dict(F=[], P=[], C=[]) for key in keys})
        seeds = Seeds(pd.DataFrame([(x, 1, x) for x in keys[:5]]), keys, "")
        folds = [(np.array([0, 1]), np.array([2, 3, 4])), (np.array([2, 3, 4]), np.array([0, 1]))]
        rng = np.random.default_rng(33)
        units = 7
        for limit in (.1, .35, 1.):
            model.ranks = rng.integers(1, 6, size=(len(keys), 3))
            def measure(weights):
                scores = model.ranks @ np.rint(np.array(weights) * units).astype(int)
                rows = [row for train, held in folds for row in retrieval(scores, seeds.training(train), held)]
                return partial_auc(pd.DataFrame(rows), limit)
            with patch.object(model, "aspects"):
                best, _ = best_weight_mix(model, seeds, folds, {}, limit, units, -1.)
                expected = max(measure([f / units, p / units, (units-f-p) / units])
                               for f in range(units+1) for p in range(units-f+1))
                self.assertAlmostEqual(measure(best), expected)
                self.assertIsNone(best_weight_mix(model, seeds, folds, {}, limit, units, expected)[0])

    def test_normalised_thirds_preserve_equal_rank_sums(self):
        model = GoModel({k: dict(F=[], P=[], C=[]) for k in "ABC"})
        model.ranks = np.array([[1., 2., 3.], [3., 2., 1.], [2., 3., 1.]])
        with patch.object(model, "aspects"):
            values = model.score(np.ones(3), {"aspect_weights": [1 / 3] * 3})
        np.testing.assert_array_equal(values, [2 / 3] * 3)

    def test_go_exponents_and_aspect_weights(self):
        model = GoModel({"A": dict(F=["x", "y"], P=[], C=[]),
                         "B": dict(F=["x"], P=["p"], C=[]),
                         "C": dict(F=[], P=["p"], C=[])})
        training = np.array([2., 1., 0.])
        settings = self.params["go"]
        self.assertAlmostEqual(model.aspects(training, settings).F.iloc[0], (3 * 1.5 + 2 * 3) / 2)
        raw = model.aspects(training, dict(settings, frequency_exponent=0, annotation_exponent=0))
        self.assertEqual(raw.F.tolist(), [5., 3., 0.])
        unscaled = model.aspects(training, dict(settings, frequency_exponent=0, annotation_exponent=0,
                                                proband_scaling=False))
        self.assertEqual(unscaled.F.tolist(), [3., 2., 0.])
        only_p = model.score(training, dict(settings, aspect_weights=[0, 1, 0]))
        np.testing.assert_allclose(only_p, [1 / 3, 2 / 3, 2 / 3])

    def test_membership_unknown_and_absent(self):
        from vase_ui.optimise import gene_coverage
        panels = {("A", "X"): {"go", "humap"}, ("B", ""): {"go"}, ("C", "Y"): {"humap"}}
        gene_coverage(self.root, panels, {"X": (0, 2, 1)}, None, {"Y": {"1", "2"}})
        table = pd.read_csv(self.root / "gene_membership.tsv", sep="\t", dtype=str).set_index("Gene")
        self.assertEqual(table.loc["A", "GO_BP_terms"], "2")
        self.assertEqual(table.loc["B", "CORUM"], "Unknown")
        self.assertEqual(table.loc["C", "GO_CC"], "False")
        self.assertEqual(table.loc["C", "corum_complex_ids"], "1;2")
        summary = pd.read_csv(self.root / "gene_coverage.tsv", sep="\t").set_index("resource")
        self.assertEqual(summary.loc["huMAP", "unknown"], 3)
        self.assertEqual(summary.loc["GO_BP", "percent_of_total"], 33.33)

    def test_corum_membership(self):
        from vase_ui.complex_validation import memberships
        source = self.root / "corum.tsv"
        source.write_text("complex_id\torganism\tsubunits_uniprot_id\n"
                          "1\tHuman\tA;B\n2\tHuman\tB;C-2\n3\tMouse\tA;D\n")
        self.assertEqual(memberships(source), {"A": {"1"}, "B": {"1", "2"}, "C-2": {"2"}})
        with self.assertRaisesRegex(ValueError, "CORUM TSV"):
            memberships(self.pairs)

    def test_blocking_and_direct_partner_status(self):
        from vase_ui import complex_validation as cv
        memberships = {"A": {"1"}, "B": {"1", "2"}, "C": {"2"}, "D": {"3"}, "E": {"4"}}
        blocks = cv.panel_blocks("ABCDEF", memberships)
        self.assertEqual(blocks["A"], blocks["C"])
        labels = {i: blocks[key] for i, key in enumerate("ABCDE")}
        rng = np.random.default_rng(42)
        for train, held in cv.grouped_splits(np.arange(5), 3, rng, labels):
            self.assertFalse(set(map(labels.get, train)) & set(map(labels.get, held)))
            for fit, test in cv.grouped_splits(train, 2, rng, labels):
                self.assertFalse(set(map(labels.get, fit)) & set(map(labels.get, test)))
        outer = pd.DataFrame(dict(Key=list("ABCDEF"), outer_fold=[1, 1, 2, 2, 1, 2]))
        cv.annotate(outer, memberships, blocks)
        self.assertEqual(outer.partner_status.tolist(), ["No partner in training", "Partner in training",
                         "Partner in training", "No partner in training", "No partner in training", "No membership"])

    def test_percentages_and_cutoffs_at_ties_and_endpoints(self):
        folds = pd.DataFrame(dict(n_candidates=[10, 10], rank_min=[1, 4], rank_max=[1, 6]))
        recovered = recovery_percentages(folds)
        self.assertEqual(list(recovered), [str(i) for i in range(1, 101)])
        self.assertAlmostEqual(recovered["1"], .2)
        self.assertAlmostEqual(recovered["50"], 10)
        self.assertAlmostEqual(recovered["75"], 45)
        self.assertAlmostEqual(recovered["100"], 60)
        # Six non-seeds, ranked globally with training proteins still present.
        cutoffs = calibrate_cutoffs([.1, .6, .8, .4, .6, .9], recovered)
        self.assertEqual([cutoffs[k] for k in ("1", "50", "75", "100")], [.9, .9, .6, .6])
        self.assertEqual(recovery_percentages(folds.assign(rank_min=1, rank_max=10))["100"], 100)

    def test_recovery_parameter_validation_and_roundtrip(self):
        self.params["recovery"] = {"MANGO": {str(i): float(i) for i in range(1, 101)}}
        self.params["recovery_cutoffs"] = {"MANGO": {str(i): 1 / i for i in range(1, 101)}}
        write_params(self.config, self.params)
        self.assertEqual(load_params(self.config), self.params)
        for invalid in (float(-1), 1.1, .7, True):
            self.params["recovery_cutoffs"]["MANGO"]["75"] = invalid
            write_params(self.config, self.params)
            with self.assertRaisesRegex(ValueError, "recovery_cutoffs"):
                load_params(self.config)
        self.config.write_text("[recovery.MANGO]\n25 = 2.5\n")
        with self.assertRaisesRegex(ValueError, "targets"):
            load_params(self.config)

    def test_optimised_score_and_cutoff_reuse_without_scoring(self):
        from vase_ui.gene_hit_rules import load_gene_hit_rules

        self.genes.write_text("BRCA1\nBRCA2\nRAD51\nPALB2\n")
        seeds = ["P38398", "P51587", "Q06609", "Q86YC2"]
        self.pairs.write_text("".join(f"{key}\tP04637\t0.8\n" for key in seeds))
        corum = self.root / "corum.tsv"
        corum.write_text("complex_id\torganism\tsubunits_uniprot_id\n" +
                         "".join(f"{i}\tHuman\t{key}\n" for i, key in enumerate(seeds)))
        with gzip.open(self.root / "goa.gz", "wt") as stream:
            for key in seeds + ["P04637"]:
                stream.write(f"UniProtKB\t{key}\tgene\tenables\tGO:1\tref\tEXP\t\tF\n")
        self.params["references"].update(goa="goa.gz", humap=self.pairs.name)
        config = self.params["optimisation"]
        config.update(outer_folds=2, inner_folds=2)
        for name in ("go", "humap"):
            config[name] = {k: [v] for k, v in self.params[name].items()}
        write_params(self.config, self.params)
        with redirect_stdout(StringIO()):
            run_vase_ui.main(["--optimise", str(self.genes), "--params", str(self.config), "--offline",
                              "--corum-complexes", str(corum), "--output", str(self.root)])
        for root in (self.root, self.root / "grouped"):
            params = load_params(root / "optimised_params.toml")
            for section in ("recovery", "recovery_cutoffs"):
                self.assertEqual(set(params[section]), {"MANGO", "MANGO_F", "MANGO_P", "MANGO_C", "huMAP"})
                self.assertTrue(all(len(t) == 100 for t in params[section].values()))
            self.assertEqual(params["recovery"]["MANGO_F"]["50"], 50)
            self.assertAlmostEqual(params["recovery_cutoffs"]["MANGO_F"]["50"], .2)
        go = self.root / "go/scores.tsv"
        humap = self.root / "humap/scores.tsv"
        scores = loader.load_go_scores(go, None)
        self.assertCountEqual(scores.loc[scores.mango_is_seed, "Key"], seeds)
        rules = self.root / "thresholds.rules"
        rules.write_text("NOT mango_is_seed AND mean_go_enrichment_norm >= MANGO_25_recovery "
                         "AND f_enrichment >= MANGO_F_31_recovery AND humap_score_norm >= huMAP_100_recovery\n")
        data = Path(run_vase_ui.__file__).parent / "test_data"
        dest = self.root / "reused"
        args = ["--params", str(self.root / "optimised_params.toml"), "--gene-hit-rules", str(rules),
                "--make_go_enrichments", str(go), "--make_humap_rwr", str(humap), "--offline",
                "--input", str(data / "tooltip_annotations_vase.xlsx"),
                "--ped", str(data / "tooltip_annotations.ped"), "--output", str(dest)]
        with (patch.object(GoModel, "score", side_effect=AssertionError),
              patch.object(Humap, "score", side_effect=AssertionError),
              patch("vase_ui.optimise.recovery_percentages", side_effect=AssertionError),
              patch("vase_ui.optimise.calibrate_cutoffs", side_effect=AssertionError),
              patch.object(reference_data, "load_uniprot_db", return_value={}), redirect_stdout(StringIO())):
            run_vase_ui.main(args)
        sheet = pd.read_excel(dest / "tooltip_annotations_vase_per_gene.xlsx", sheet_name="Candidate_genes")
        self.assertEqual(sheet.Gene.tolist(), ["TP53"])
        self.assertFalse(sheet.mango_is_seed.item())
        self.assertAlmostEqual(sheet.MANGO_25_recovery.item(), .2)
        scores.loc[0, "mango_is_seed"] = not scores.loc[0, "mango_is_seed"]
        scores.to_csv(go, sep="\t", index=False)
        errors = StringIO()
        with redirect_stderr(errors), self.assertRaises(SystemExit):
            run_vase_ui.main(args)
        self.assertIn("do not match", errors.getvalue())
        with self.assertRaisesRegex(ValueError, "No saved cutoff"):
            load_gene_hit_rules(rules)

    def test_recovery_targets_use_full_curve_and_first_crossing(self):
        folds = pd.DataFrame(dict(n_candidates=[4, 4], rank_min=[1, 4], rank_max=[1, 4],
                                  rank_percent=[25, 100], F_rank_min=[1, 1], F_rank_max=[4, 4],
                                  F_rank_percent=[62.5, 62.5]))
        self.params["validation"]["recovery_thresholds"] = [.5, 7.5, 25]
        table = recovery_table("go", folds, self.params).set_index("score")
        self.assertEqual(table.loc["go", "recovery_top_25pct"], 50)
        self.assertAlmostEqual(table.loc["F", "recovery_top_7.5pct"], 7.5)
        for target, cutoff in [(25, 12.5), (50, 25), (75, 87.5)]:
            column = f"top_pct_for_{target}pct_recovery"
            self.assertAlmostEqual(table.loc["go", column], cutoff)
            self.assertAlmostEqual(table.loc["F", column], target)

    def test_partial_auc_ties_and_splits(self):
        tied = pd.DataFrame(dict(n_candidates=[8], rank_min=[1], rank_max=[8]))
        self.assertAlmostEqual(partial_auc(tied, .1), .05)
        self.assertAlmostEqual(partial_auc(tied.assign(rank_max=1), .25), .75)
        genes = pd.DataFrame([(x, 1, x) for x in "ABCDE"] + [("alias", 10, "A")])
        seeds = Seeds(genes, self.model.keys, "missing")
        config = self.params["optimisation"]
        config.update(outer_folds=3, inner_folds=2, refinement_rounds=0)
        config["humap"] = {k: [v] for k, v in self.settings.items()}
        config["humap"]["alpha"] = [.001, .4]
        config["humap"]["max_iterations"] = [1, 100]
        config["humap"]["tolerance"] = [1e-5, 1e-6]
        with patch.object(self.model, "score", wraps=self.model.score) as score:
            selected, outer, inner, final = nested_cv(self.model, seeds, "humap", self.params)
        self.assertEqual(selected["max_iterations"], 100)
        self.assertEqual(final.tolerance.tolist(), [1e-6, 1e-6])
        self.assertTrue(final.refinement_round.eq(0).all())
        self.assertCountEqual(outer.Key, list("ABCDE"))
        self.assertEqual(inner.selected.sum(), 3)
        self.assertEqual(final.status.tolist(), ["nonconvergent", "evaluated"])
        # Per fold, the failing trial runs once, the other twice, then the refit.
        for fold, held in outer.groupby("outer_fold"):
            indices = [self.model.keys.index(key) for key in held.Key]
            for call in score.call_args_list[(fold - 1) * 4:fold * 4]:
                self.assertFalse(call.args[0][indices].any())
        with self.assertRaisesRegex(ValueError, "at least three"):
            nested_cv(self.model, Seeds(genes.iloc[:2], self.model.keys, ""), "humap", self.params)

    def test_refinement_reuses_inner_splits_and_finds_off_grid_winner(self):
        # Five positives outrank successively more decoys as the exponent approaches .375.
        model = GoModel({k: dict(F=["x"], P=[], C=[]) for k in "ABCDEFGHIJ"})
        seeds = Seeds(pd.DataFrame([(x, 1, x) for x in "ABCDE"]), model.keys, "")
        config = self.params["optimisation"]
        config.update(outer_folds=3, inner_folds=2, refinement_rounds=3,
                      refinement_centres=2, partial_auc_limit=1.)
        config["go"] = dict(frequency_exponent=[0., 1.], annotation_exponent=[1.],
                            proband_scaling=[True], aspect_weights=[[1, 0, 0]])

        def score(training, settings):
            distance = abs(settings["frequency_exponent"] - .375)
            return np.array([1 - distance] * 5 + [.95, .81, .7, .5, .4])

        with patch.object(model, "score", side_effect=score) as calls:
            selected, outer, inner, final = nested_cv(model, seeds, "go", self.params)
        self.assertEqual(selected["frequency_exponent"], .375)
        self.assertEqual(final.loc[final.selected, "refinement_round"].item(), 3)
        self.assertFalse(final.frequency_exponent.duplicated().any())
        self.assertEqual(final.annotation_exponent.unique().tolist(), [1.])
        offset = 0
        for fold, held in outer.groupby("outer_fold"):
            table = inner[inner.outer_fold == fold]
            self.assertEqual(table[table.selected].trial.item(), held.trial.unique().item())
            indices = [model.keys.index(key) for key in held.Key]
            splits = []
            for step, batch in table.groupby("refinement_round"):
                for j in range(2):
                    group = calls.call_args_list[offset:offset + len(batch)]
                    if step == 0:
                        splits.append(group[0].args[0])
                    for call in group:
                        np.testing.assert_array_equal(call.args[0], splits[j])
                        self.assertFalse(call.args[0][indices].any())
                    offset += len(batch)
            self.assertFalse(calls.call_args_list[offset].args[0][indices].any())
            offset += 1  # Refitting the inner winner.

    def test_multiple_centres_joint_moves_and_fixed_solver(self):
        settings = self.params["optimisation"]["humap"]
        settings.update(alpha=[.2, .4, .8], degree_exponent=[0., 1.],
                        minimum_interaction_score=[0.], proband_scaling=[True])
        self.settings.update(tolerance=1e-9, max_iterations=400)
        trials = grid(settings, self.settings)
        refined = list(neighbours(trials, [trials[0], trials[-1]]))
        points = {(round(t["alpha"], 3), t["degree_exponent"]) for t in refined}
        self.assertIn((.3, .5), points)
        self.assertIn((.6, .5), points)
        self.assertEqual(len(points), len(refined))
        for trial in trials + refined:
            self.assertEqual(trial["minimum_interaction_score"], 0)
            self.assertEqual((trial["tolerance"], trial["max_iterations"]), (1e-9, 400))

    def test_plateau_stops_and_ties_preserve_first_setting(self):
        config = self.params["optimisation"]
        config.update(refinement_rounds=6, refinement_centres=1)
        config["humap"] = {k: [v] for k, v in self.settings.items()}
        config["humap"]["alpha"] = [.4, .8]
        genes = pd.DataFrame([(x, 1, x) for x in "ABCDE"])
        seeds = Seeds(genes, self.model.keys, "")
        with patch("vase_ui.optimise.partial_auc", return_value=.5):
            selected, _, inner, final = nested_cv(self.model, seeds, "humap", self.params)
        self.assertEqual(selected["alpha"], .4)
        self.assertEqual(final.refinement_round.tolist(), [0, 0, 1, 2])
        self.assertTrue(inner.groupby("outer_fold").size().eq(4).all())

    def test_parameter_overrides_roundtrip_and_validation(self):
        self.config.write_text('[humap]\nalpha=0.6\n[references]\nhumap="network.pairsWprob"\n')
        params = load_params(self.config)
        self.assertEqual(params["humap"]["alpha"], .6)
        self.assertEqual(params["references"]["humap"], str(self.pairs))
        self.assertEqual(params["reports"]["max_html_file_size_bytes"], 20_000_000)
        write_params(self.config, params)
        self.assertEqual(load_params(self.config), params)
        self.assertEqual(load_params()["humap"]["alpha"], .4)
        for bad in ["[humap]\nalpha=0", "[humap]\nalpa=0.2", "[go]\naspect_weights=[0,0,0]",
                    "[optimisation.go]\nfrequency_exponent=[]", "[reports]\nmax_html_file_size_bytes=-1",
                    "[optimisation.humap]\ntolerance=[1e-6, nan]",
                    "[optimisation]\nrefinement_rounds=-1", "[optimisation]\nrefinement_centres=0",
                    "[optimisation]\nrefinement_min_gain=nan", "[optimisation]\naspect_weight_units=0"]:
            self.config.write_text(bad)
            with self.assertRaises(ValueError):
                load_params(self.config)

    def test_original_script_csv_and_validation_plot_reuse(self):
        from vase_ui.models import ReportOptions, VaseReport
        from vase_ui.plots.discovery import discovery_figures

        path = self.root / "original.csv"
        path.write_text("uniprot_id,rwr_score,is_seed,gene_name\nA,0.6,True,X\nB,0.4,False,Y\n")
        scores, original = loader.load_humap_scores(path, self.root, self.params, True)
        self.assertEqual(original, path)
        self.assertEqual(scores.humap_score_norm.tolist(), [1., .5])
        options = ReportOptions(humap_scores=scores)
        variants = pd.DataFrame(dict(SYMBOL=["X", "Y"], chrom=1, pos=[1, 2], ref="A", alts="C", P="0/1"))
        ped = pd.DataFrame(dict(individual_id=["P"], affected=[2], sex=[1]))
        report = VaseReport(path, path, ped, {"F": variants}, options)
        folds = pd.DataFrame([dict(status="evaluated", Gene="X", n_candidates=5,
                                   rank_min=1, rank_max=2, rank_percent=30)])
        with patch("vase_ui.plots.discovery.load_gene_map", return_value={"X": "A", "Y": "B"}):
            plots = {key: fig for _, key, fig, _ in discovery_figures(report, None, None, folds)}
        self.assertIn("humap_validation_curve", plots)
        self.assertIn("humap_held_out_genes", plots)
        labels = plots["humap_top_genes"].axes[0].get_yticklabels()
        self.assertEqual([label.get_text() for label in labels], ["Y"])

    @patch.object(reference_data, "load_uniprot_db", new=lambda: {})
    def test_reference_flags_generate_scores_without_toml_and_with_matching_paths(self):
        self.genes.write_text("BRCA1\nBRCA2\n")
        self.pairs.write_text("P38398\tP04637\t0.8\nP51587\tP04637\t0.3\n")
        goa = self.root / "annotations.gaf.gz"
        with gzip.open(goa, "wt") as stream:
            for key in ("P38398", "P51587", "P04637"):
                stream.write(f"UniProtKB\t{key}\tgene\tenables\tGO:1\tref\tEXP\t\tF\n")
        ontology = self.root / "ontology.json"
        ontology.write_text('{"graphs":[]}')
        self.config.write_text('[references]\ngoa="annotations.gaf.gz"\ngo="ontology.json"\nhumap="network.pairsWprob"\n')
        refs = {"goa": str(goa), "go": str(ontology), "humap": str(self.pairs)}
        for name, extra in (("direct", []), ("matching", ["--params", str(self.config)])):
            output = self.root / name
            run_vase_ui.main([
                "--offline", "--output", str(output), "--make_go_enrichments", str(self.genes),
                "--make_humap_rwr", str(self.genes), "--goa", refs["goa"], "--go", refs["go"],
                "--humap", refs["humap"], *extra,
            ])
            self.assertEqual(load_params(output / "analysis_params.toml")["references"],
                             {k: str(Path(v).resolve()) for k, v in refs.items()})
            for filename in ("go_enrichment_scores.tsv", "humap_scores.tsv"):
                self.assertTrue((output / filename).is_file())

    def test_conflicting_reference_flags(self):
        self.config.write_text('[references]\ngoa="a"\ngo="b"\nhumap="c"\n')
        errors = StringIO()
        with redirect_stderr(errors), self.assertRaises(SystemExit):
            run_vase_ui.main(["--params", str(self.config), "--output", str(self.root),
                              "--make_go_enrichments", str(self.genes), "--goa", "other.gaf",
                              "--go", "other.json", "--humap", "other.pairs"])
        for key in ("goa", "go", "humap"):
            self.assertIn(f"[references].{key}", errors.getvalue())
        self.assertFalse((self.root / "analysis_params.toml").exists())

    def test_both_models_nested_run_then_reuse_without_references(self):
        data = Path(run_vase_ui.__file__).parent / "test_data"
        accessions = ["P38398", "P51587", "Q06609", "Q86YC2", "P04637"]
        self.genes.write_text("BRCA1\nBRCA2\nRAD51\nPALB2\n")
        self.pairs.write_text("".join(f"{key}\tP04637\t0.8\n" for key in accessions[:-1]))
        with gzip.open(self.root / "goa.gz", "wt") as stream:
            for i, key in enumerate(accessions):
                stream.write(f"UniProtKB\t{key}\tgene\tenables\tGO:{i%2}\tref\tEXP\t\tF\n")
            stream.write("UniProtKB\tOTHER\tgene\tenables\tGO:3\tref\tEXP\t\tF\n")
        (self.root / "go.json").write_text('{"graphs":[]}')
        self.params["references"] = dict(goa="goa.gz", go="go.json", humap=self.pairs.name)
        config = self.params["optimisation"]
        config.update(outer_folds=2, inner_folds=2)
        for name in ("go", "humap"):
            config[name] = {k: [v] for k, v in self.params[name].items()}
            config[name]["proband_scaling"] = [True, False]
        config["go"]["aspect_weights"] = [[1, 0, 0]]
        config["go"]["annotation_exponent"] = [1., .5]
        config["humap"]["minimum_interaction_score"] = [0., .0001]
        write_params(self.config, self.params)
        corum = self.root / "corum.tsv"
        corum.write_text("complex_id\torganism\tsubunits_uniprot_id\n" +
                         "".join(f"{i}\tHuman\t{key};OTHER{i}\n" for i, key in enumerate(accessions)))
        args = ["--offline", "--methods-report", "--input", str(data / "tooltip_annotations_vase.xlsx"),
                "--ped", str(data / "tooltip_annotations.ped"), "--plots", "none"]
        output = self.root / "first"
        reuse = self.root / "reuse"
        with (patch.object(reference_data, "load_uniprot_db", return_value={}), redirect_stdout(StringIO())):
            figures = self.root / "figures"
            run_vase_ui.main(["--offline", "--corum-complexes", str(corum), "--params", str(self.config), "--optimise",
                              str(self.genes), "--optimise-mango-aspect-weights", "--plots", "all", "--output", str(figures)])
            self.assertIn("Nested cross-validation", (figures / "methods_report.md").read_text())
            with (patch("vase_ui.optimise.nested_cv", side_effect=AssertionError("Unexpected fitting")),
                  patch("vase_ui.optimise.recovery_percentages", side_effect=AssertionError("Recomputed thresholds"))):
                run_vase_ui.main(["--optimise", "--plots", "all", "--optimise-use-cached", str(figures)])
            self.assertTrue((figures / "optimisation_figure_guide.md").is_file())
            coverage = pd.read_csv(figures / "gene_coverage.tsv", sep="\t").set_index("resource")
            self.assertEqual(coverage.present.to_dict(), {"GO_MF": 4, "GO_BP": 0, "GO_CC": 0,
                                                          "huMAP": 4, "CORUM": 4})
            self.assertIn("Causative gene coverage", (figures / "methods_report.md").read_text())
            cached = figures / "regenerated"
            for name in ("go", "humap"):
                for root in (figures, figures / "grouped"):
                    trials = pd.read_csv(root / name / "parameter_search.tsv", sep="\t")
                    recovery = pd.read_csv(root / name / "recovery.tsv", sep="\t").set_index("score")
                    self.assertTrue(recovery.evaluated.eq(4).all())
                    if name == "go":
                        self.assertGreater(trials.aspect_weights.nunique(), 1)
                        self.assertTrue(load_params(root / "optimised_params.toml")["optimisation"]["refine_aspect_weights"])
                        self.assertEqual(list(recovery.index), ["go", "F", "P", "C"])
                        # The individual folds now reach an all-tied profile, while grouped
                        # folds keep F. The full-panel winner need not match either fold.
                        inner = pd.read_csv(root / name / "inner_searches.tsv", sep="\t")
                        selected = inner[inner.selected]
                        expected_weights = [0, 0, 1] if root == figures else [1, 0, 0]
                        self.assertEqual(selected.aspect_weights.map(json.loads).tolist(), [expected_weights] * 2)
                        expected = "C" if root == figures else "F"
                        np.testing.assert_allclose(recovery.loc["go"], recovery.loc[expected])
                        np.testing.assert_allclose(recovery.loc[["P", "C"], "recovery_top_1pct"], 1)
                    else:
                        self.assertEqual(list(recovery.index), ["humap"])
                    initial = trials[trials.refinement_round == 0]
                    self.assertEqual(initial.proband_scaling.tolist(), [True, False, True, False])
                    self.assertGreater(trials.refinement_round.max(), 0)
                    self.assertEqual(trials.selected.sum(), 1)
                    self.assertTrue(load_params(root / "optimised_params.toml")[name]["proband_scaling"])
                self.assertTrue((cached / "grouped" / name / "stratified_recovery.pdf").is_file())
                self.assertTrue((cached / name / "stratified_recovery.tsv").is_file())
            self.assertEqual((cached / "default_vs_optimised.tsv").read_text(),
                             (figures / "default_vs_optimised.tsv").read_text())
            for model in ("go", "humap"):
                stability = pd.read_csv(cached / model / "parameter_stability.tsv", sep="\t")
                if model == "go":
                    self.assertEqual(stability.loc[stability.parameter == "aspect_weights", "Match final"].item(), 0)
                    stability = stability[stability.parameter != "aspect_weights"]
                self.assertTrue(stability["Match final"].eq(2).all())
                changes = pd.read_csv(figures / model / "rank_changes.tsv", sep="\t")
                self.assertCountEqual(changes.Gene, ["BRCA1", "BRCA2", "RAD51", "PALB2"])
                self.assertTrue(changes.status.eq("evaluated").all())
                np.testing.assert_allclose(changes.gain_pp,
                                           changes.default_rank_percent - changes.optimised_rank_percent)
                paired = pd.read_csv(figures / model / "paired_performance.tsv", sep="\t")
                self.assertEqual(paired.n_held.tolist(), [2, 2])
                if model == "humap":
                    np.testing.assert_allclose(changes.rank_gain, 0)
                for ext in ("pdf", "png"):
                    for stem in ("optimisation", "parameter_sensitivity", "paired_performance", "rank_changes", "parameter_stability"):
                        self.assertGreater((cached / model / f"{stem}.{ext}").stat().st_size, 1000)
                        self.assertGreater((figures / model / f"{stem}.{ext}").stat().st_size, 1000)
            run_vase_ui.main(args + ["--corum-complexes", str(corum), "--params", str(self.config), "--optimise", str(self.genes),
                                     "--output", str(output)])
            go, humap = output / "go_enrichment_scores.tsv", output / "humap_scores.tsv"
            for name in ("go", "humap"):
                self.assertEqual(len(pd.read_csv(output / name / "outer_validation.tsv", sep="\t")), 4)
            self.assertEqual(load_params(output / "optimised_params.toml")["go"]["aspect_weights"], [1, 0, 0])
            self.assertEqual(len(pd.read_csv(output / "optimisation_summary.tsv", sep="\t")), 2)
            with patch.object(loader, "subprocess") as scorer:
                scorer.run.side_effect = AssertionError("Reused scores should skip generation")
                run_vase_ui.main(args + ["--make_go_enrichments", str(go), "--make_humap_rwr", str(humap),
                                         "--output", str(reuse)])
        scores = pd.read_csv(go, sep="\t").set_index("Key")
        self.assertCountEqual(scores.index[scores.mango_is_seed], accessions[:-1])
        np.testing.assert_allclose(scores.mean_go_enrichment_norm,
                                   scores.mean_go_enrichment.rank(method="min", pct=True))
        for folder in (output, reuse):
            row = pd.read_excel(folder / "tooltip_annotations_vase_per_gene.xlsx").iloc[0]
            self.assertEqual(row.mean_go_enrichment, row.f_enrichment)
            self.assertAlmostEqual(row.mean_go_enrichment_norm, scores.at["P04637", "mean_go_enrichment_norm"])
            self.assertIn("MANGO percentile", (folder / "tooltip_annotations_vase_per_gene.html").read_text())
            self.assertNotEqual(row.f_enrichment, row.p_enrichment)
            self.assertGreater(row.humap_score, 0)
            self.assertFalse(row.humap_is_seed)
            self.assertFalse(row.mango_is_seed)
            self.assertIn("hu.MAP RWR percentile", (folder / "tooltip_annotations_vase_per_gene.html").read_text())
        self.assertFalse((reuse / humap.name).exists())
        generated = json.loads((output / "analysis_manifest.json").read_text())
        imported = json.loads((reuse / "analysis_manifest.json").read_text())
        self.assertEqual(generated["references"]["corum"]["name"], corum.name)
        self.assertEqual(generated["models"], {"go": "generated", "humap": "generated"})
        self.assertEqual(generated["parameters"]["go"]["aspect_weights"], [1, 0, 0])
        self.assertEqual(generated["inputs"]["parameter_overrides"]["name"], self.config.name)
        self.assertEqual(generated["references"]["goa"]["name"], "goa.gz")
        self.assertEqual(imported["models"], {"go": "reused", "humap": "reused"})
        self.assertNotIn("goa", imported["references"])
        files = {item["name"]: item for item in generated["outputs"]}
        self.assertEqual(imported["inputs"]["go_scores"], files[go.name])
        self.assertEqual(imported["inputs"]["humap_scores"], files[humap.name])
        self.assertEqual({f["name"] for f in generated["outputs"]}, {
            path.relative_to(output).as_posix() for path in output.rglob("*")
            if path.is_file() and path.name not in {"analysis_manifest.json", "methods_report.md"}
        })
