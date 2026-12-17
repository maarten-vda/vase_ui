"""Exercise both Python entry points from outside the source checkout."""

import os
from pathlib import Path
import shutil
import subprocess
import sys
from tempfile import TemporaryDirectory
import unittest


ROOT = Path(__file__).resolve().parents[1]
DATA = ROOT / "test_data"
ENTRY_POINT = "run_vase_ui.py"
LEGACY_ENTRY_POINT = "process_multisample_sheet.py"


class CommandLineTests(unittest.TestCase):
    def setUp(self):
        folder = TemporaryDirectory(prefix="vase cli ")
        self.addCleanup(folder.cleanup)
        self.cwd = Path(folder.name)

    def run_cli(self, script, *args):
        env = os.environ.copy()
        env.pop("PYTHONPATH", None)
        env.update(
            PYTHONDONTWRITEBYTECODE="1",
            MPLBACKEND="Agg",
            MPLCONFIGDIR=str(self.cwd / "matplotlib"),
        )
        return subprocess.run(
            [sys.executable, ROOT / script, *args],
            cwd=self.cwd,
            env=env,
            capture_output=True,
            text=True,
            timeout=90,
        )

    def test_help_names_the_invoked_script_and_lists_all_options(self):
        for script in (ENTRY_POINT, LEGACY_ENTRY_POINT):
            with self.subTest(script=script):
                result = self.run_cli(script, "--help")
                self.assertEqual(result.returncode, 0, result.stderr)
                self.assertIn(f"usage: {script}", result.stdout)
                for option in (
                    "--input", "--ped", "--output", "--panel", "--panel_path",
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
            ((*paths, "--panel", "--panel_path", "genes.txt"), "Cannot use both --panel"),
            (
                (*paths, "--go_scores", "go.tsv", "--make_go_enrichments", "genes.tsv"),
                "--go_scores and --make_go_enrichments cannot be used together",
            ),
        ]
        for args, message in cases:
            with self.subTest(args=args):
                result = self.run_cli(ENTRY_POINT, *args)
                self.assertEqual(result.returncode, 2, result.stderr)
                self.assertIn(message, result.stderr)
                self.assertNotIn("Traceback", result.stderr)

    def test_legacy_script_forwards_workbook_failure(self):
        result = self.run_cli(
            LEGACY_ENTRY_POINT,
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
        for script in (ENTRY_POINT, LEGACY_ENTRY_POINT):
            with self.subTest(script=script):
                output = Path("analysis results") / Path(script).stem
                result = self.run_cli(
                    script,
                    "--input", workbook,
                    "--ped", pedigree,
                    "--output", output,
                    "--no-reports",
                )
                self.assertEqual(result.returncode, 0, result.stderr)
                self.assertEqual({path.name for path in (self.cwd / output).iterdir()}, expected)
