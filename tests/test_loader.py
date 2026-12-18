import unittest
from contextlib import redirect_stdout
from io import StringIO
from pathlib import Path
from tempfile import TemporaryDirectory
from unittest.mock import patch

import pandas as pd

from vase_ui.loader import (
    DEFAULT_GENE_PANEL,
    filter_families,
    group_variants,
    load_and_process_vase_report,
    load_gene_panel,
    load_pedigree,
    read_ids,
)


class LoaderTests(unittest.TestCase):
    def test_workbook_keeps_raw_genotype_columns(self):
        path = Path(__file__).resolve().parents[1] / "test_data" / "tooltip_annotations_vase.xlsx"
        with redirect_stdout(StringIO()) as output:
            families = load_and_process_vase_report(path)
        self.assertEqual(output.getvalue(), f"Loaded 1 families from {path}\n")
        self.assertEqual(list(families), ["FAM001"])
        rows = families["FAM001"]
        self.assertEqual(rows["FORMAT"].tolist(), ["GT:AD:DP:GQ"] * 2)
        self.assertEqual(rows["TEST_PROBAND"].tolist(), ["0/1:18,16:34:99", "0/1:21,19:40:99"])

    def test_workbook_failure_reports_the_reader_error(self):
        with patch("pandas.read_excel", side_effect=ValueError("Invalid workbook")):
            with redirect_stdout(StringIO()) as output:
                self.assertIsNone(load_and_process_vase_report("invalid.xlsx"))
        self.assertEqual(output.getvalue(), "Error loading file: Invalid workbook\n")

    def test_pedigree_preserves_all_identifiers_as_strings(self):
        with TemporaryDirectory() as directory:
            path = Path(directory) / "family.ped"
            path.write_text("007\t0012\t0003\t0004\t1\t2\n007\tNA\t0\t0\t1\t1\n")
            pedigree = load_pedigree(path)
        expected = pd.DataFrame({
            "family_id": ["007", "007"],
            "individual_id": ["0012", "NA"],
            "father_id": ["0003", "0"],
            "mother_id": ["0004", "0"],
            "sex": [1, 1],
            "affected": [2, 1],
        })
        pd.testing.assert_frame_equal(pedigree, expected)

    def test_custom_panel_strips_lines_and_preserves_sheet_and_row_order(self):
        with TemporaryDirectory() as directory:
            path = Path(directory) / "panel.txt"
            path.write_text("  ABC \n\nXYZ\t\nABC\n\t\n")
            panel = load_gene_panel(False, path)
        self.assertIsInstance(panel, frozenset)
        self.assertEqual(panel, {"ABC", "XYZ"})
        rows = pd.DataFrame({
            "SYMBOL": ["XYZ", "abc", "ABC", "ABC"],
            "FORMAT": ["GT:DP"] * 4,
            "child": ["1|0:7", "0/1:8", "1:14", "1/2:23"],
        }, index=[9, 2, 8, 1])
        families = {"Z": rows, "A": rows.iloc[[1]]}
        filtered = filter_families(families, panel)
        self.assertEqual(list(filtered), ["Z", "A"])
        pd.testing.assert_frame_equal(filtered["Z"], rows.iloc[[0, 2, 3]])
        pd.testing.assert_frame_equal(filtered["A"], rows.iloc[:0])

    def test_empty_custom_panel_removes_all_rows_but_disabled_filtering_keeps_input(self):
        with TemporaryDirectory() as directory:
            path = Path(directory) / "empty.txt"
            path.write_text(" \n\t\n")
            empty = load_gene_panel(None, path)
        rows = pd.DataFrame({"SYMBOL": ["ATR"]})
        families = {"F": rows}
        self.assertEqual(empty, frozenset())
        pd.testing.assert_frame_equal(filter_families(families, empty)["F"], rows.iloc[:0])
        self.assertIsNone(load_gene_panel(None, None))
        self.assertIs(filter_families(families, None), families)

    def test_default_panel_retains_original_entries(self):
        panel = load_gene_panel(True, None)
        self.assertIs(panel, DEFAULT_GENE_PANEL)
        self.assertIsInstance(panel, tuple)
        self.assertEqual(len(panel), 141)
        self.assertEqual(panel.count("NDE1"), 2)
        self.assertEqual(panel[-2:], ("KMD6A", "PTPN11"))

    def test_family_ids_keep_leading_zeroes_and_internal_spaces(self):
        with TemporaryDirectory() as directory:
            path = Path(directory) / "families.txt"
            path.write_text(" 007\nFamily 3 \n\n007\n")
            self.assertEqual(read_ids(path), frozenset({"007", "Family 3"}))

    def test_grouping_unions_inheritance_but_keeps_first_transcript_including_missing(self):
        columns = ["chrom", "pos", "ref", "alts", "INHERITANCE", "SYMBOL", "FORMAT", "child"]
        rows = pd.DataFrame([
            ("1", 20, "A", "G", None, "X", "GT:DP", "1:12"),
            ("1", 10, "C", "A,T", "AR", "B", "GT:DP", None),
            ("1", 10, "C", "A,T", "AD", "B", "DP:GT", "42:1/2"),
            ("1", 10, "C", "A,T", "AR", "C", "GT:DP", "0/1:18"),
            ("1", 10, "C", "T,A", "AD", "D", "GT:DP", "1|0:21"),
            ("1", 10, "C", None, "AD", "E", "GT:DP", "0/0:15"),
        ], columns=columns)
        expected = pd.DataFrame([
            ("1", 10, "C", "A,T", "AD,AR", "B", "GT:DP", None),
            ("1", 10, "C", "A,T", "AR", "C", "GT:DP", "0/1:18"),
            ("1", 10, "C", "T,A", "AD", "D", "GT:DP", "1|0:21"),
            ("1", 20, "A", "G", "", "X", "GT:DP", "1:12"),
        ], columns=columns)
        pd.testing.assert_frame_equal(group_variants(rows)[columns], expected)
        empty = rows.iloc[:0]
        expected_empty = empty.set_index(["chrom", "pos", "ref", "alts", "SYMBOL"], drop=False)
        pd.testing.assert_frame_equal(group_variants(empty), expected_empty)
