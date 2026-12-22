"""Exercise phenotype options, overrides and comparison artifacts through the CLI."""

from contextlib import redirect_stderr, redirect_stdout
import csv
from io import StringIO
import json
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest
from unittest.mock import patch

import pandas as pd

import run_vase_ui
from vase_ui import cli, reference_data
from vase_ui.hpo_similarity import METRICS
from vase_ui.params import load_params


class PhenotypeOptionsTests(unittest.TestCase):
    def setUp(self):
        folder = TemporaryDirectory()
        self.addCleanup(folder.cleanup)
        self.root = Path(folder.name)
        self.params = self.root / "custom.toml"

    def test_config_validation_and_matching_cli_values(self):
        self.params.write_text('[phenotypes]\nmetric = "unrecognised"\n')
        with self.assertRaisesRegex(ValueError, "phenotypes.metric"):
            load_params(self.params)
        self.params.write_text('[phenotypes]\nmetric = "simgic"\n')
        parser = cli.build_parser()
        for options, expected in [([], "simgic"), (["--phenotype-metric", "simgic"], "simgic")]:
            args = parser.parse_args(["--params", str(self.params), *options])
            hp = run_vase_ui._configure(args, self.root)["phenotypes"]
            self.assertEqual(hp["metric"], expected)

    def test_conflicting_phenotype_settings(self):
        self.params.write_text('[phenotypes]\nmetric = "simgic"\npermutations = 17\nrandom_seed = 5\n')
        for flag, value, key in [
            ("--phenotype-metric", "lin_bma", "metric"),
            ("--phenotype-permutations", "10000", "permutations"),
            ("--phenotype-seed", "0", "random_seed"),
        ]:
            errors = StringIO()
            with self.subTest(flag=flag), redirect_stderr(errors), self.assertRaises(SystemExit):
                run_vase_ui.main(["--input", "study.xlsx", "--ped", "study.ped", "--output", str(self.root),
                                  "--params", str(self.params), "--phenotype-similarity", "profiles.tsv",
                                  flag, value])
            self.assertIn(flag, errors.getvalue())
            self.assertIn(f"[phenotypes].{key}", errors.getvalue())

    def test_comparison_requires_phenotypes_and_diagnoses_and_excludes_optimisation(self):
        parser = cli.build_parser()
        compare = ["--compare-phenotype-metrics"]
        diagnoses = ["--diagnoses", "known.tsv"]
        profiles = ["--phenotype-similarity", "profiles.tsv"]
        for options, message in [
            (compare + diagnoses, "require --phenotype-similarity"),
            (compare + profiles, "requires --diagnoses"),
            (diagnoses + profiles, "requires --compare-phenotype-metrics"),
            (compare + diagnoses + profiles + ["--optimise", "training.tsv"], "cannot be used together"),
            (["--phenotype-metric", "lin_bma"], "require --phenotype-similarity"),
        ]:
            errors = StringIO()
            args = parser.parse_args(["--input", "study.xlsx", "--ped", "study.ped", *options])
            with self.subTest(options=options), redirect_stderr(errors), self.assertRaises(SystemExit):
                cli.validate_args(parser, args)
            self.assertIn(message, errors.getvalue())

    def test_compare_all_metrics_keeps_selected_report_metric_and_records_provenance(self):
        self._compare("none")

    def test_thesis_comparison_exports(self):
        with patch("vase_ui.plots.common.DPI", 55):
            self._compare("all")
        folder = self.root / "study_plots" / "gene_discovery"
        for name in ("phenotype_recovery", "phenotype_ranks", "phenotype_enrichment"):
            for suffix in (".pdf", ".svg", ".png", "_legend.txt"):
                self.assertTrue((folder / (name + suffix)).is_file(), name + suffix)

    def _compare(self, mode):
        book = self.root / "study.xlsx"
        ped = self.root / "study.ped"
        profiles = self.root / "profiles.tsv"
        diagnoses = self.root / "known.tsv"
        diagnoses.write_text("A\tPAIR\n")
        selected = self.root / "undiagnosed.txt"
        selected.write_text("FC\nFD\n")
        ped.write_text("".join(f"F{p}\t{p}\t0\t0\t1\t2\n" for p in "ABCD"))
        profiles.write_text("A\tHP:0001250\nB\tHP:0000707\nC\tHP:0001627\nD\tHP:0001627\n")
        with pd.ExcelWriter(book) as writer:
            for p in "ABCD":
                frame = pd.DataFrame({
                    "chrom": ["1"], "pos": [1], "ref": "A", "alts": "T", "Gene": "ENSG1",
                    "SYMBOL": "PAIR" if p in "AB" else "OTHER", "HGVSc": "TX:c.1A>T",
                    "HGVSp": "P:p.A1T", "filter": "PASS", "FORMAT": "GT:DP", p: "0/1:25",
                })
                if p in "AC":
                    frame = pd.concat([frame, frame.assign(pos=2, SYMBOL="SECOND")])
                frame.to_excel(writer, sheet_name="F" + p, index=False)
        with (patch.object(reference_data, "load_gene_map", return_value={}),
              patch.object(reference_data, "load_uniprot_db", return_value={}), redirect_stdout(StringIO())):
            run_vase_ui.main([
                "--input", str(book), "--ped", str(ped), "--output", str(self.root),
                "--offline", "--plots", mode, "--figure-style", "thesis", "--methods-report", "--phenotype-similarity", str(profiles),
                "--phenotype-permutations", "50", "--phenotype-metric", "lin_bma",
                "--undiagnosed", str(selected),
                "--compare-phenotype-metrics", "--diagnoses", str(diagnoses),
            ])
        summary = pd.read_excel(self.root / "study_per_gene.xlsx", index_col="Gene")
        self.assertGreater(summary.at["PAIR", "mean_phenotype_similarity"], 0)
        manifest = json.loads((self.root / "analysis_manifest.json").read_text())
        self.assertEqual(manifest["parameters"]["phenotypes"]["metric"], "lin_bma")
        self.assertEqual(manifest["inputs"]["diagnoses"]["name"], diagnoses.name)
        self.assertIn("hpo_hierarchy", manifest["references"])
        for name in ("study_phenotype_metrics.tsv", "study_phenotype_ranks.tsv"):
            self.assertIn(name, [output["name"] for output in manifest["outputs"]])
            with (self.root / name).open() as source:
                records = list(csv.DictReader(source, delimiter="\t"))
            self.assertCountEqual([row["metric"] for row in records], METRICS)
            if name.endswith("_ranks.tsv"):
                self.assertEqual({row["status"] for row in records}, {"ranked"})
