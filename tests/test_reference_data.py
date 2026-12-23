import io
import json
import subprocess
import sys
import unittest
from contextlib import redirect_stderr
from pathlib import Path
from tempfile import TemporaryDirectory
from unittest.mock import patch

import pandas as pd
import requests

from vase_ui import reference_data


class ReferenceDataTests(unittest.TestCase):
    def test_entry_points_defer_reference_and_plot_loading(self):
        # A fresh interpreter avoids reusing imports or caches from other tests.
        check = """
import sys
from vase_ui import cli
assert 'pandas' not in sys.modules
import run_vase_ui
import make_go_enrichments
from vase_ui import reference_data as ref
from vase_ui.plots import cohort, common, ideogram, quality_control
import pandas as pd

assert cohort.inheritance_stack({}) is None
assert common.histogram([], "Depth", "DP") is None
assert common.categories({}, "Models") is None
assert ideogram.plot_variant_ideogram(pd.DataFrame(), "empty")["plotted"] == 0
quality_control.plot_read_depths([], "empty")

for loader in (ref.load_x_genes, ref.load_gene_map, ref.load_uniprot_db, ref.load_centromeres):
    assert loader.cache_info().currsize == 0, loader.__name__
assert 'matplotlib' not in sys.modules
"""
        subprocess.run(
            [sys.executable, "-B", "-c", check],
            cwd=Path(__file__).resolve().parents[1],
            check=True,
        )

    def test_loaders_cache_bundled_references(self):
        for loader in (reference_data.load_x_genes, reference_data.load_gene_map,
                       reference_data.load_uniprot_db):
            with self.subTest(loader=loader.__name__):
                loader.cache_clear()
                self.addCleanup(loader.cache_clear)
                loaded = loader()
                self.assertIs(loader(), loaded)
                self.assertEqual(loader.cache_info().misses, 1)

        self.assertIn("ABCB7", reference_data.load_x_genes())
        accession = reference_data.load_gene_map()["TP53"]
        self.assertEqual(accession, "P04637")
        protein = reference_data.load_uniprot_db()[accession]
        self.assertEqual(protein["length"], 393)
        self.assertIn("p53", protein["gene_name"])

    def test_uniprot_loaders_reject_python_literals(self):
        with TemporaryDirectory() as folder, patch.object(reference_data, "DATA_DIR", Path(folder)):
            for loader, filename in (
                (reference_data.load_gene_map, "hs_gene_to_uniprot.json"),
                (reference_data.load_uniprot_db, "hs_uniprot.json"),
            ):
                with self.subTest(filename=filename):
                    loader.cache_clear()
                    self.addCleanup(loader.cache_clear)
                    (Path(folder) / filename).write_text("{'key': 'value'}", encoding="utf-8")
                    with self.assertRaises(json.JSONDecodeError):
                        loader()

    def test_centromeres_merge_valid_fragments_and_prefer_the_first_usable_bed(self):
        load = reference_data.load_centromeres
        load.cache_clear()
        self.addCleanup(load.cache_clear)
        with TemporaryDirectory() as folder, patch.object(reference_data, "DATA_DIR", Path(folder)):
            primary = Path(folder) / "centromeres.bed"
            fallback = Path(folder) / "ucsc_centromeres.sorted.bed"
            primary.write_text("chrM 1 10\nchr1 12 bad\nchr2 -1 10\nchrY 10 57227416\n")
            fallback.write_text("chr1 100 110\n01 80 90\n")
            with self.assertWarnsRegex(UserWarning, "Missing GRCh38 centromere"):
                self.assertEqual(load(), {"1": (80, 110)})

            primary.write_text("chrX 20 40\n")
            self.assertEqual(load(), {"1": (80, 110)})
            load.cache_clear()
            with self.assertWarnsRegex(UserWarning, "Missing GRCh38 centromere"):
                self.assertEqual(load(), {"X": (20, 40)})

    @patch("vase_ui.reference_data.uniprot_from_gene_name")
    def test_accession_uses_first_swissprot_then_trembl_before_remote_lookup(self, lookup):
        rows = pd.DataFrame({"SWISSPROT": ["P04637.3", "P00001"], "TREMBL": ["A12345.2", "Q00001"]})
        self.assertEqual(reference_data.get_uniprot_from_gene_df(rows, "TP53"), "P04637")
        rows.loc[0, "SWISSPROT"] = pd.NA
        self.assertEqual(reference_data.get_uniprot_from_gene_df(rows, "TP53"), "A12345")
        lookup.assert_not_called()

        rows.loc[0, "TREMBL"] = "not an accession"
        lookup.return_value = "Q12345"
        self.assertEqual(reference_data.get_uniprot_from_gene_df(rows, "TP53"), "Q12345")
        lookup.assert_called_once_with("TP53")

    @patch("requests.get")
    def test_protein_lookup_preserves_missing_length(self, get):
        get.return_value.json.return_value = {
            "proteinDescription": {"recommendedName": {"fullName": {"value": "Test protein"}}},
        }
        name, length = reference_data.fetch_uniprot_info("P04637")
        self.assertEqual(name, "Test protein")
        self.assertIs(length, pd.NA)

    @patch("requests.get")
    def test_uniprot_lookup_returns_first_reviewed_human_hit(self, get):
        get.return_value.text = "Entry\tGene Names\nP04637\tTP53\nQ00000\tTP53\n"
        self.assertEqual(reference_data.uniprot_from_gene_name("TP53"), "P04637")
        self.assertEqual(
            get.call_args.kwargs["params"],
            {"query": "reviewed:true AND organism_id:9606 AND gene:TP53", "format": "tsv"},
        )

    @patch("requests.get")
    def test_uniprot_lookup_with_only_header_returns_empty_string(self, get):
        get.return_value.text = "Entry\tGene Names\n"
        self.assertEqual(reference_data.uniprot_from_gene_name("UNKNOWN"), "")

    @patch("requests.get")
    def test_uniprot_lookup_reports_http_error_and_returns_empty_string(self, get):
        get.return_value.raise_for_status.side_effect = requests.HTTPError("Service unavailable")
        with redirect_stderr(io.StringIO()) as stderr:
            self.assertEqual(reference_data.uniprot_from_gene_name("TP53"), "")
        self.assertIn("TP53", stderr.getvalue())
