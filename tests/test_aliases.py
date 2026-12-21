import unittest
from pathlib import Path
from tempfile import TemporaryDirectory

import pandas as pd

from vase_ui.aliases import read_aliases, using_aliases
from vase_ui.scoring import read_genes


class AliasTests(unittest.TestCase):
    def setUp(self):
        directory = TemporaryDirectory()
        self.addCleanup(directory.cleanup)
        self.path = Path(directory.name) / "aliases.tsv"

    def load(self, rows):
        self.path.write_text("Id\taliases\ttype\n" + rows)
        return read_aliases(self.path)

    def test_seeds(self):
        data = self.load("CENPJ\tCPAP, CENP-H\tgene_name\nP12345\tP23456,P34567\tuniprot_id\n")
        self.path.write_text("CPAP\nCENP-H\nP34567\nP12345\n")
        with using_aliases(data):
            genes = read_genes(self.path, offline=True, gene_map={"CENPJ": "P23456"})
            self.assertEqual(genes.values.tolist(), [["CENPJ", 1, "P12345"]])
            with self.assertRaisesRegex(ValueError, "Duplicate score"):
                data.normalize_scores(pd.DataFrame({"Key": ["P12345", "P34567"]}))
        self.assertEqual(read_genes(self.path, offline=True, gene_map={}).iloc[0, 2], "")

    def test_conflicts(self):
        for second in ("A", "X"):
            rows = ["A\tX\tgene_name\n", f"B\t{second}\tgene_name\n"]
            for order in (rows, rows[::-1]):
                with self.assertRaisesRegex(ValueError, "ambiguous"):
                    self.load("".join(order))

    def test_untyped(self):
        data = self.load("A\tX\tgene_name\nP\tX\tuniprot_id\n")
        self.assertEqual(data.protein("X"), "P")
        self.assertEqual(data.gene("X"), "A")
        with self.assertRaisesRegex(ValueError, "Ambiguous seed"):
            data.seed("X", {})

    def test_invalid(self):
        for row in ("A\tX,\tgene_name", "A\tX\tunknown", "A\tX"):
            with self.assertRaises(ValueError):
                self.load(row)
