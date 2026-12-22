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
from vase_ui.optimise import nested_cv, partial_auc
from vase_ui.params import load_params, write_params
from vase_ui.scoring import Seeds, leave_one_out, read_genes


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

    def test_partial_auc_ties_and_splits(self):
        tied = pd.DataFrame(dict(n_candidates=[8], rank_min=[1], rank_max=[8]))
        self.assertAlmostEqual(partial_auc(tied, .1), .05)
        self.assertAlmostEqual(partial_auc(tied.assign(rank_max=1), .25), .75)
        genes = pd.DataFrame([(x, 1, x) for x in "ABCDE"] + [("alias", 10, "A")])
        seeds = Seeds(genes, self.model.keys, "missing")
        config = self.params["optimisation"]
        config.update(outer_folds=3, inner_folds=2)
        config["humap"] = {k: [v] for k, v in self.settings.items()}
        config["humap"]["max_iterations"] = [1, 100]
        with patch.object(self.model, "score", wraps=self.model.score) as score:
            selected, outer, inner, final = nested_cv(self.model, seeds, "humap", self.params)
        self.assertEqual(selected["max_iterations"], 100)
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
                    "[optimisation.humap]\ntolerance=[1e-6, nan]"]:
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
                              str(self.genes), "--plots", "all", "--output", str(figures)])
            self.assertIn("Nested cross-validation", (figures / "methods_report.md").read_text())
            with patch("vase_ui.optimise.nested_cv", side_effect=AssertionError("Unexpected fitting")):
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
                    self.assertEqual(trials.proband_scaling.tolist(), [True, False])
                    self.assertTrue(load_params(root / "optimised_params.toml")[name]["proband_scaling"])
                self.assertTrue((cached / "grouped" / name / "stratified_recovery.pdf").is_file())
                self.assertTrue((cached / name / "stratified_recovery.tsv").is_file())
            self.assertEqual((cached / "default_vs_optimised.tsv").read_text(),
                             (figures / "default_vs_optimised.tsv").read_text())
            for model in ("go", "humap"):
                stability = pd.read_csv(cached / model / "parameter_stability.tsv", sep="\t")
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
        for folder in (output, reuse):
            row = pd.read_excel(folder / "tooltip_annotations_vase_per_gene.xlsx").iloc[0]
            self.assertEqual(row.mean_go_enrichment, row.f_enrichment)
            self.assertNotEqual(row.f_enrichment, row.p_enrichment)
            self.assertGreater(row.humap_score, 0)
            self.assertFalse(row.humap_is_seed)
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
