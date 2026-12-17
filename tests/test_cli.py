"""Exercise the report CLI from outside the source checkout."""

import os
from pathlib import Path
import shutil
import subprocess
import sys
from tempfile import TemporaryDirectory
import unittest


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
            "--undiagnosed", "--go_scores", "--make_go_enrichments",
            "--plots", "--no-reports",
        ):
            self.assertIn(option, result.stdout.split())

    def test_invalid_arguments_are_rejected_before_opening_files(self):
        paths = ("--input", "missing.xlsx", "--ped", "missing.ped")
        cases = [
            (("--input", "missing.xlsx"), "required: --ped"),
            ((*paths, "--plots", "unknown"), "invalid choice"),
            (("--input", "a.xlsx,b.xlsx", "--ped", "a.ped,"), "--ped must be a comma-separated list"),
            (("--input", "one/a.xlsx,two/a.xlsx", "--ped", "a,b"), "duplicate output names"),
            ((*paths, "--panel"), "argument --panel: expected one argument"),
            ((*paths, "--panel-filter"), "--panel-filter requires --panel"),
            ((*paths, "--panel_path", "genes.txt"), "unrecognized arguments: --panel_path"),
            ((*paths, "--panel-path", "genes.txt"), "unrecognized arguments: --panel-path"),
            (
                (*paths, "--go_scores", "go.tsv", "--make_go_enrichments", "genes.tsv"),
                "--go_scores and --make_go_enrichments cannot be used together",
            ),
        ]
        for args, message in cases:
            with self.subTest(args=args):
                result = self.run_cli(*args)
                self.assertEqual(result.returncode, 2, result.stderr)
                self.assertIn(message, result.stderr)
                self.assertNotIn("Traceback", result.stderr)

    def test_missing_workbook_reports_an_error(self):
        result = self.run_cli(
            "--input", "missing workbook.xlsx",
            "--ped", DATA / "tooltip_annotations.ped",
            "--no-reports",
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
        expected = {
            f"cohort v1.2_{figure}.{extension}"
            for figure in ("ideogram", "read_depth")
            for extension in ("svg", "pdf", "png")
        }
        output = Path("analysis results") / "cohort"
        result = self.run_cli(
            "--input", workbook,
            "--ped", pedigree,
            "--output", output,
            "--no-reports",
        )
        self.assertEqual(result.returncode, 0, result.stderr)
        self.assertEqual({path.name for path in (self.cwd / output).iterdir()}, expected)
