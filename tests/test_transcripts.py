"""Validate flattened VASE rows before reducing them to representative transcripts."""

import unittest

import pandas as pd

from vase_ui import annotations, loader
from vase_ui.gene_statistics import concatenate_dfs
from vase_ui.plots.quality_control import carrier_calls
from vase_ui.predictors import candidate_predictor_means
from vase_ui.transcripts import matching_transcripts


class TranscriptTests(unittest.TestCase):
    def setUp(self):
        self.rows = pd.DataFrame({
            "chrom": "1", "pos": 7, "ref": "A", "alts": "C,G", "FORMAT": "DP:GT",
            "P": "44:0|2", "Dad": "23:0/0", "Mum": "24:0/0", "ALLELE": [1, 2, 2, 2],
            "Gene": ["G1", "G1", "G1", "G2"], "SYMBOL": ["A", "A", "A", "B"],
            "Feature": ["WRONG", "TX1", "TX2", "TX3"], "CANONICAL": ["YES", "YES", "", ""],
            "MANE_SELECT": ["NM1", "", "NM2", ""], "AlphaMissense_score": [.99, .82, .21, .78],
            "HGVSc": "TX:c.2A>G", "HGVSp": "P:p.A2G",
            "CLIN_SIG": ["pathogenic", "benign", "uncertain_significance", "likely_pathogenic"],
        })

    def test_wrong_alt_filtered_before_predictors_and_gene_specific_annotations(self):
        for frame in (self.rows, self.rows.iloc[::-1]):
            filtered = matching_transcripts(frame, {"P"})
            self.assertEqual(set(filtered.Feature), {"TX1", "TX2", "TX3"})
            self.assertEqual(candidate_predictor_means([filtered]).at["A", "AlphaMissense"], .82)
            grouped = loader.group_variants(filtered)
            self.assertEqual(grouped.Feature.tolist(), ["TX2", "TX3"])
            self.assertEqual(grouped.CLIN_SIG.tolist(), ["benign,uncertain_significance", "likely_pathogenic"])
            self.assertEqual(loader.group_variants(filtered.drop(columns="MANE_SELECT")).Feature.tolist(),
                             ["TX1", "TX3"])

    def test_indel_strings_allele_numbers_and_unannotated_rows(self):
        rows = self.rows.drop(columns="ALLELE").assign(ref="AT", alts="A,ATT", Allele=["-", "T", "ATT", None])
        self.assertEqual(matching_transcripts(rows, {"P"}).Feature.tolist(), ["TX1", "TX2", "TX3"])
        rows["ALLELE_NUM"] = [2, 1, 2, 2]
        self.assertEqual(matching_transcripts(rows, {"P"}).Feature.tolist(), ["TX2", "TX3"])
        self.assertTrue(matching_transcripts(self.rows.assign(ALLELE=3), {"P"}).empty)
        self.assertEqual(len(matching_transcripts(self.rows.drop(columns="ALLELE"), {"P"})), 4)

    def test_wide_transcripts_keep_one_intact_row_after_filtering_and_ranking(self):
        rows = self.rows.iloc[[3, 1, 2]].copy()
        rows.index = [17, 17, 35]
        scores = pd.DataFrame({f"CSQ{i}": [i, i + 1, None] for i in range(180)}, index=rows.index)
        rows = pd.concat([rows, scores], axis=1)
        rows["Annotated ALT indices"] = ["2", "1", "2"]
        grouped = loader.group_variants(rows)
        self.assertEqual(grouped.Feature.tolist(), ["TX2", "TX3"])
        self.assertEqual(grouped["Annotated ALT indices"].tolist(), ["1,2", "2"])
        self.assertTrue(grouped.loc[0, scores.columns].isna().all())
        self.assertEqual(grouped.loc[1, scores.columns].tolist(), list(range(180)))

    def test_siblings_carrying_different_alts_match_their_own_genes(self):
        people = {"P", "Q"}
        raw = self.rows.iloc[[0, 3]].assign(Q="30:1/0")
        rows = matching_transcripts(raw, people)
        plots = carrier_calls({"F": rows}, people)
        self.assertEqual({p: call.genes for (p, site), call in plots.items()}, {"P": {"B"}, "Q": {"A"}})
        prepared = annotations.prepare_annotations(
            loader.group_variants(rows), people, sample_ids={"P", "Q", "Dad", "Mum"},
        )
        pedigree = pd.DataFrame({
            "individual_id": ["P", "Q", "Dad", "Mum"], "family_id": "F", "affected": [2, 2, 1, 1],
            "father_id": ["Dad", "Dad", "0", "0"], "mother_id": ["Mum", "Mum", "0", "0"],
        })
        variants, stats, _, _ = concatenate_dfs(
            {"F": prepared}, people, set(), pedigree=pedigree, offline=True, x_genes=set(),
            gene_map={"A": "U1", "B": "U2"}, uniprot_db={},
        )
        self.assertEqual(variants.gnomAD_ID.tolist(), ["1-7-A-C", "1-7-A-G"])
        for gene in ("A", "B"):
            self.assertEqual(stats[gene]["n_het_probands"], 1)
            self.assertEqual(stats[gene]["n_de_novo_calls"], 1)
            self.assertEqual(stats[gene]["n_unique_alleles"], 1)
