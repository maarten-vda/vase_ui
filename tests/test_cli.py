"""Exercise the report CLI from outside the source checkout."""

import os
from pathlib import Path
import re
import shutil
import subprocess
import sys
from tempfile import TemporaryDirectory
import unittest
from xml.etree import ElementTree


ROOT = Path(__file__).resolve().parents[1]
DATA = ROOT / "test_data"
ENTRY_POINT = ROOT / "run_vase_ui.py"


class CommandLineTests(unittest.TestCase):
    def setUp(self):
        folder = TemporaryDirectory(prefix="vase cli ")
        self.addCleanup(folder.cleanup)
        self.cwd = Path(folder.name)

    def run_cli(self, *args):
        env = os.environ.copy()
        env.pop("PYTHONPATH", None)
        env.update(
            PYTHONDONTWRITEBYTECODE="1",
            MPLBACKEND="Agg",
            MPLCONFIGDIR=str(self.cwd / "matplotlib"),
        )
        return subprocess.run(
            [sys.executable, ENTRY_POINT, *args],
            cwd=self.cwd,
            env=env,
            capture_output=True,
            text=True,
            timeout=90,
        )

    def test_help_names_the_invoked_script_and_lists_all_options(self):
        result = self.run_cli("--help")
        self.assertEqual(result.returncode, 0, result.stderr)
        self.assertIn(f"usage: {ENTRY_POINT.name}", result.stdout)
        for option in (
            "--input", "--ped", "--output", "--panel", "--panel-filter",
            "--undiagnosed", "--make_go_enrichments",
            "--plots", "--no-reports", "--plot-programmatic-workflow",
            "--phenotype-similarity", "--figure-style", "--gene-hit-rules",
            "--phenotype-metric", "--compare-phenotype-metrics", "--diagnoses",
            "--phenotype-permutations", "--phenotype-seed", "--gencc", "--methods-report",
        ):
            self.assertIn(option, result.stdout.split())

    def test_invalid_arguments_are_rejected_before_opening_files(self):
        paths = ("--input", "missing.xlsx", "--ped", "missing.ped")
        cases = [
            (("--input", "missing.xlsx"), "required: --ped"),
            (("--plot-programmatic-workflow", "--input", "one.xlsx"), "required: --ped"),
            (("--plot-programmatic-workflow", "--ped", "one.ped"), "required: --input"),
            (("--plot-programmatic-workflow", "--plots", "all"), "require both --input and --ped"),
            ((*paths, "--plots", "basic"), "invalid choice"),
            (("--input", "a.xlsx,b.xlsx", "--ped", "a.ped,"), "--ped must be a comma-separated list"),
            (("--input", "one/a.xlsx,two/a.xlsx", "--ped", "a,b"), "duplicate output names"),
            ((*paths, "--panel"), "argument --panel: expected one argument"),
            ((*paths, "--panel-filter"), "--panel-filter requires --panel"),
            ((*paths, "--gene-hit-rules", "missing.rules", "--no-reports", "--plots", "all"), "--gene-hit-rules requires"),
            (("--plot-programmatic-workflow", "--gene-hit-rules", "x.rules"), "require both --input and --ped"),
            ((*paths, "--gene-hit-rules", "missing.rules"), "missing.rules"),
            ((*paths, "--gencc", "missing.tsv"), "missing.tsv"),
            ((*paths, "--gencc", "missing.tsv", "--no-reports", "--plots", "all"), "--gencc requires"),
            ((*paths, "--phenotype-seed", "-1"), "--phenotype-seed nonnegative"),
            ((*paths, "--phenotype-permutations", "0"), "--phenotype-permutations must be positive"),
            ((*paths, "--phenotype-permutations", "40"), "require --phenotype-similarity"),
            ((*paths, "--panel_path", "genes.txt"), "unrecognized arguments: --panel_path"),
            ((*paths, "--panel-path", "genes.txt"), "unrecognized arguments: --panel-path"),
            ((*paths, "--go_scores", "go.tsv"), "unrecognized arguments: --go_scores"),
        ]
        for args, message in cases:
            with self.subTest(args=args):
                result = self.run_cli(*args)
                self.assertEqual(result.returncode, 2, result.stderr)
                self.assertIn(message, result.stderr)
                self.assertNotIn("Traceback", result.stderr)

    def test_workflow_exports_overview_and_detail_pages(self):
        output = Path("analysis results") / "diagrams"
        result = self.run_cli("--plot-programmatic-workflow", "--output", output)
        self.assertEqual(result.returncode, 0, result.stderr)
        pdf = self.cwd / output / "vase_workflow.pdf"
        overview = pdf.with_stem("vase_workflow_overview")
        self.assertCountEqual(list(pdf.parent.iterdir()), [
            pdf, overview, overview.with_suffix(".svg"), overview.with_suffix(".png"),
        ])
        content = pdf.read_bytes()
        self.assertTrue(content.startswith(b"%PDF-"))
        self.assertEqual(len(re.findall(rb"/Type /Page\b", content)), 5)
        self.assertEqual(len(re.findall(rb"/Type /Page\b", overview.read_bytes())), 1)

        # Every application module has a bubble. Qualify the three package initialisers.
        svg = ElementTree.parse(overview.with_suffix(".svg"))
        labels = [t.text for t in svg.findall(".//{*}text") if t.text.endswith(".py")]
        # setup.py runs at installation time, outside the analysis workflow.
        scripts = [p for p in ROOT.glob("*.py") if p.name != "setup.py"]
        scripts.extend((ROOT / "vase_ui").rglob("*.py"))
        self.assertCountEqual(labels, [
            f"{p.parent.name}/{p.name}" if p.name == "__init__.py" else p.name for p in scripts
        ])

    def test_workflow_with_data_outputs_disabled_defaults_to_working_directory(self):
        result = self.run_cli(
            "--plot-programmatic-workflow", "--plots", "none", "--no-reports",
            "--input", "unused.xlsx", "--ped", "unused.ped",
        )
        self.assertEqual(result.returncode, 0, result.stderr)
        self.assertTrue((self.cwd / "vase_workflow.pdf").is_file())

    def test_missing_workbook_reports_an_error(self):
        result = self.run_cli(
            "--input", "missing workbook.xlsx",
            "--ped", DATA / "tooltip_annotations.ped",
            "--no-reports", "--plots", "all",
        )
        self.assertEqual(result.returncode, 2, result.stderr)
        self.assertIn("Could not load input report: missing workbook.xlsx", result.stderr)
        self.assertNotIn("Traceback", result.stderr)

    def test_plots_only_resolves_relative_paths_with_spaces_from_callers_directory(self):
        inputs = Path("input files")
        (self.cwd / inputs).mkdir()
        workbook = inputs / "cohort v1.2.xlsx"
        pedigree = inputs / "sample details.ped"
        shutil.copyfile(DATA / "tooltip_annotations_vase.xlsx", self.cwd / workbook)
        shutil.copyfile(DATA / "tooltip_annotations.ped", self.cwd / pedigree)
        config = self.cwd / "plots.toml"
        config.write_text('[plots]\ninclude = ["ideogram", "read_depth"]\n')
        expected = {
            f"cohort v1.2_{figure}.{extension}"
            for figure in ("ideogram", "read_depth")
            for extension in ("svg", "pdf", "png")
        }
        expected.update(f"cohort v1.2_{name}_legend.txt" for name in ("ideogram", "read_depth"))
        output = Path("analysis results") / "cohort"
        result = self.run_cli(
            "--input", workbook,
            "--ped", pedigree,
            "--output", output, "--params", config,
            "--no-reports", "--plots", "all",
        )
        self.assertEqual(result.returncode, 0, result.stderr)
        expected.add("cohort v1.2_visualisations.pdf")
        root = self.cwd / output / "cohort v1.2_plots"
        self.assertEqual({path.name for path in root.rglob("*") if path.is_file()}, expected)
