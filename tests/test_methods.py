"""Verify provenance against the actual inputs and artifacts of a run."""

from contextlib import redirect_stderr, redirect_stdout
from hashlib import sha256
from io import StringIO
import json
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest
from unittest.mock import patch

import pandas as pd

import run_vase_ui
from vase_ui import reference_data


class MethodsTests(unittest.TestCase):
    def setUp(self):
        folder = TemporaryDirectory(prefix="private folder ")
        self.addCleanup(folder.cleanup)
        self.root = Path(folder.name)
        self.out = self.root / "results"
        self.out.mkdir()
        self.json = self.out / "analysis_manifest.json"
        self.md = self.out / "methods_report.md"
        self.data = Path(run_vase_ui.__file__).parent / "test_data"
        self.book = self.data / "tooltip_annotations_vase.xlsx"
        self.ped = self.data / "tooltip_annotations.ped"

    def run_analysis(self, *options):
        with (patch.object(reference_data, "load_uniprot_db", return_value={}),
              patch.object(reference_data.requests, "get", side_effect=AssertionError),
              redirect_stdout(StringIO()), redirect_stderr(StringIO())):
            run_vase_ui.main(["--output", str(self.out), "--offline", "--methods-report", *options])

    def test_multiple_workbooks_rules_and_effective_settings(self):
        second = self.root / "second.xlsx"
        second.write_bytes(self.book.read_bytes())
        ped = self.root / "second.ped"
        ped.write_bytes(self.ped.read_bytes())
        (self.out / "old_stats.tsv").write_text("unrelated data")
        rules = self.root / "custom.rules"
        rules.write_text("[Carriers]\nn_families > 0\n[Veto]\nEXCLUDE Gene == 'TP53'\n")
        config = self.root / "my.toml"
        config.write_text("[phenotypes]\nrandom_seed = 9\npermutations = 52\n")
        selected = self.root / "selected.txt"
        selected.write_text("FAM001\n")
        hpo = self.root / "hpo.tsv"
        hpo.write_text("participant_id\thpo_id\nTEST_PROBAND\tHP:0000001\n")
        self.run_analysis("--input", f"{second},{self.book}", "--ped", f"{ped},{self.ped}",
                          "--gene-hit-rules", str(rules), "--plots", "none", "--params", str(config),
                          "--undiagnosed", str(selected), "--phenotype-similarity", str(hpo),
                          "--phenotype-seed", "0")
        data = json.loads(self.json.read_text())
        self.assertEqual(data["parameters"]["phenotypes"], {
            "metric": "jaccard", "random_seed": 0, "permutations": 52,
        })
        self.assertEqual(data["inputs"]["gene_hit_rules"]["sha256"], sha256(rules.read_bytes()).hexdigest())
        self.assertEqual([r["name"] for r in data["rules"]], ["Carriers", "Veto"])
        self.assertEqual([w["pedigree"]["name"] for w in data["workbooks"]], [ped.name, self.ped.name])
        self.assertEqual(data["software"]["packages"]["pandas"], pd.__version__)
        for item in data["workbooks"]:
            self.assertEqual(item["workbook"]["sha256"], sha256(self.book.read_bytes()).hexdigest())
            self.assertEqual(item["cohorts"]["all"], item["cohorts"]["undiagnosed"])
            self.assertEqual(item["cohorts"]["all"], dict(genes_evaluated=1, candidate_genes=0,
                                                         excluded_hits=1, genes_with_hpo_test=0))
        self.assertEqual(len(data["outputs"]), 9)
        for record in data["outputs"]:
            file = self.out / record["name"]
            self.assertNotEqual(file.name, "old_stats.tsv")
            self.assertEqual(record["sha256"], sha256(file.read_bytes()).hexdigest())
        self.assertIn("52 draws and seed 0", self.md.read_text())
        for sensitive in ("TEST_PROBAND", "FAM001", "HP:0000001", str(self.root), str(self.data.parent)):
            self.assertNotIn(sensitive, self.md.read_text() + self.json.read_text())

    def test_plots_only_tracks_selected_exports(self):
        config = self.root / "plots.toml"
        config.write_text('[plots]\ninclude = ["read_depth"]\n')
        self.run_analysis("--input", str(self.book), "--ped", str(self.ped), "--no-reports",
                          "--plots", "all", "--params", str(config))
        data = json.loads(self.json.read_text())
        self.assertNotIn("rules", data)
        self.assertNotIn("cohorts", data["workbooks"][0])
        self.assertEqual(data["models"], {})
        self.assertEqual({item["name"] for item in data["outputs"]},
                         {p.relative_to(self.out).as_posix() for p in self.out.rglob("*")
                          if p.is_file() and p not in {self.md, self.json}})

    def test_failed_run_never_publishes_a_manifest(self):
        with self.assertRaises(SystemExit):
            self.run_analysis("--input", "absent.xlsx", "--ped", str(self.ped))
        self.assertFalse(self.json.exists())
        self.assertFalse(self.md.exists())
