"""Offline checks for the standalone GO score generator."""

from contextlib import redirect_stderr, redirect_stdout
import gzip
from io import StringIO
import json
from pathlib import Path
import sys
from tempfile import TemporaryDirectory
import unittest
from unittest.mock import patch

import pandas as pd

import make_go_enrichments as go


class GoEnrichmentTests(unittest.TestCase):
    def setUp(self):
        folder = TemporaryDirectory()
        self.addCleanup(folder.cleanup)
        root = Path(folder.name)
        self.goa = root / "sample.gaf.gz"
        self.ontology = root / "terms.json"
        self.genes = root / "genes.tsv"
        self.output = root / "scores.tsv"
        self.genes.write_text("A\t2\nB\t3\n", encoding="utf-8")
        records = [
            ("U1", 2, "F"), ("U1", 1, "F"), ("U1", 1, "F"), ("U1", 3, "P"),
            ("U2", 1, "F"), ("U2", 4, "P"), ("U2", 5, "C"),
            ("U3", 1, "F"), ("U3", 6, "C"),
        ]
        with gzip.open(self.goa, "wt", encoding="utf-8") as stream:
            stream.write("!gaf-version: 2.2\n!comment\n")
            for accession, term, aspect in records:
                stream.write(f"UniProtKB\t{accession}\tgene\tenables\tGO:{term}\tref\tEXP\t\t{aspect}\n")
            stream.write("UniProtKB\tU1\tgene\tNOT|enables\tGO:0\tref\tEXP\t\tF\n")
        nodes = [{"id": f"go/GO_{i}", "lbl": f"term {i}"} for i in range(6)]
        self.ontology.write_text(json.dumps({"graphs": [{"nodes": nodes}]}), encoding="utf-8")

    def test_background_counts_each_term_once_per_protein_and_keeps_term_order(self):
        terms = go.get_go_terms_optimized(go.preload_goa(self.goa))
        self.assertEqual(list(terms), ["U1", "U2", "U3"])
        self.assertEqual(terms["U1"], {"F": ["GO:2", "GO:1"], "P": ["GO:3"], "C": []})
        labelled = go.translate_go_terms_optimized(terms, go.preprocess_json(self.ontology))
        self.assertEqual(labelled["U3"]["C_lbl"], ["Unknown"])
        frequencies = go.get_global_counts(labelled)
        self.assertEqual(frequencies["F"], {"GO:1": 1, "GO:2": 1 / 3})
        self.assertEqual(frequencies["C"], {"GO:5": 1 / 3, "GO:6": 1 / 3})

    def test_proband_weights_and_empty_aspects_keep_previous_counts(self):
        frame = pd.DataFrame([["A", 2, "U1"], ["B", 3, "U2"]])
        with redirect_stdout(StringIO()):
            counts = go.add_go_to_tsv(self.goa, frame, self.ontology, self.output)
        for table, expected in zip(counts, [
            {"GO:1": 5, "GO:2": 2}, {"GO:3": 2, "GO:4": 3}, {"": 2, "GO:5": 3},
        ], strict=True):
            self.assertEqual(list(table), ["GO_ID", "GO_Term", "Count"])
            self.assertEqual(table.set_index("GO_ID")["Count"].to_dict(), expected)
        self.assertEqual(frame.loc[1, "C_lbl"], "['term 5']")

    def test_conflicting_go_reference(self):
        config = self.output.with_suffix(".toml")
        config.write_text('[references]\ngo = "other.json"\n')
        argv = ["make_go_enrichments.py", "--input", str(self.genes), "--output", str(self.output),
                "--params", str(config), "--go", str(self.ontology)]
        errors = StringIO()
        with patch.object(sys, "argv", argv), redirect_stderr(errors), self.assertRaises(SystemExit):
            go.main()
        self.assertIn("[references].go", errors.getvalue())
        self.assertFalse(self.output.exists())

    def test_all_three_scores_use_background_frequency_and_term_count(self):
        argv = [
            "make_go_enrichments.py", "--input", str(self.genes), "--output", str(self.output),
            "--goa", str(self.goa), "--go", str(self.ontology),
        ]
        with (
            patch.object(sys, "argv", argv),
            patch.object(go, "load_gene_map", return_value={"A": "U1", "B": "U2"}),
            patch.object(go, "uniprot_from_gene_name", side_effect=AssertionError),
            patch.object(go, "preload_goa", wraps=go.preload_goa) as read_annotations,
            patch.object(go, "preprocess_json", wraps=go.preprocess_json) as read_terms,
            patch.object(go, "flatten_dict_to_tsv") as write,
            redirect_stdout(StringIO()),
        ):
            go.main()
        read_annotations.assert_called_once_with(str(self.goa))
        read_terms.assert_called_once_with(str(self.ontology))
        write.assert_called_once()
        scores, path = write.call_args.args
        self.assertEqual(path, str(self.output))
        for accession, expected in [("U1", [5.5, 6, 0]), ("U2", [5, 9, 9]), ("U3", [5, 0, 0])]:
            with self.subTest(accession=accession):
                self.assertEqual([scores[accession][f"{a}_enrichment"] for a in "FPC"], expected)

    def test_written_tsv_uses_minimum_rank_for_ties_including_zero(self):
        genes = pd.DataFrame([["A", 2, "U1"], ["B", 3, "U2"]])
        with redirect_stdout(StringIO()):
            counts = go.add_go_to_tsv(self.goa, genes, self.ontology, self.output)
            go.make_enrichment_scores_tsv(*counts, self.output, self.goa, self.ontology)
        scores = pd.read_csv(self.output, sep="\t", index_col="Key")
        self.assertEqual(list(scores.index), ["U1", "U2", "U3"])
        self.assertEqual(scores.loc["U1", "F"], "['GO:2', 'GO:1']")
        for aspect, expected in [
            ("F", [1, 1 / 3, 1 / 3]), ("P", [2 / 3, 1, 1 / 3]), ("C", [1 / 3, 1, 1 / 3]),
        ]:
            with self.subTest(aspect=aspect):
                actual = scores[f"{aspect}_enrichment_norm"]
                for value, rank in zip(actual, expected, strict=True):
                    self.assertAlmostEqual(value, rank)
