"""Endpoint and Excel tests for offline phenotype comparisons."""

from functools import partial
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest
from unittest.mock import patch

import numpy as np
import pandas as pd
from openpyxl import Workbook, load_workbook

import run_vase_ui
from vase_ui import phenotypes, reference_data
from vase_ui.gene_statistics import concatenate_dfs, generate_per_gene_df


class PhenotypeTests(unittest.TestCase):
    def setUp(self):
        folder = TemporaryDirectory()
        self.addCleanup(folder.cleanup)
        self.root = Path(folder.name)
        self.tsv = self.root / "phenotypes.tsv"
        self.tsv.write_text(
            "participant_id\thpo_id\n"
            "001\tHP:0000001\n001\tHP:0000002\n001\tHP:0000002\n"
            "002\tHP:0000002\n002\tHP:0000003\n"
            "003\tHP:0000004\nparent\tHP:0000002\n", encoding="utf-8-sig"
        )

    def test_ids_repeated_annotations_and_exact_term_similarity(self):
        profiles = phenotypes.load_phenotypes(self.tsv)
        self.assertEqual(profiles["001"], {"HP:0000001", "HP:0000002"})
        profiles.pop("parent")
        families = {person: f"F{person}" for person in profiles}
        self.assertEqual(list(phenotypes.phenotype_pairs(profiles, families, profiles)), [
            ("001", "002", 1 / 3), ("001", "003", 0), ("002", "003", 0),
        ])
        families["002"] = families["001"]
        self.assertEqual(list(phenotypes.phenotype_pairs(profiles, families, profiles)), [
            ("001", "003", 0), ("002", "003", 0),
        ])

    def test_permutations_are_reproducible_matched_and_adjust_only_testable_genes(self):
        # Four exchangeable singleton families. Two of six possible pairs match.
        # A fifth family with more terms is in a different annotation-count bin.
        profiles = {p: frozenset(terms) for p, terms in zip("ABCDE", ("X", "X", "Y", "Y", "XYZ"))}
        sheets = {p: pd.DataFrame(columns=[p]) for p in profiles}
        genes = {"high": "AB", "zero": "BC", "alone": "E", "fixed": "ABCDE"}
        profiles["other_cohort"] = frozenset("X")
        profiles["unaffected"] = frozenset("X")
        sheets["A"] = pd.DataFrame(columns=["A", "unaffected"])
        eligible = set("ABCDE") | {"other_cohort"}
        with patch.object(phenotypes, "_null_means", wraps=phenotypes._null_means) as simulate:
            result = phenotypes.analyse_phenotypes(profiles, genes, sheets, eligible, None)
            self.assertEqual(simulate.call_count, 1)
        self.assertEqual(set(result.profiles), set("ABCDE"))
        high, zero = result.summaries["high"], result.summaries["zero"]
        self.assertEqual(high["mean_phenotype_similarity"], 1.0)
        self.assertEqual(zero["mean_phenotype_similarity"], 0.0)
        self.assertEqual(zero["HPO_empirical_p"], 1.0)
        expected = high["expected_HPO_overlap"]
        self.assertEqual(expected, zero["expected_HPO_overlap"])
        self.assertAlmostEqual(expected, 1 / 3, delta=0.02)
        self.assertAlmostEqual(high["HPO_overlap_difference"], 1 - expected)
        self.assertAlmostEqual(high["HPO_empirical_p"], (1 + 10_000 * expected) / 10_001)
        self.assertAlmostEqual(high["HPO_FDR"], 2 * high["HPO_empirical_p"])
        self.assertEqual(zero["HPO_FDR"], 1.0)
        for gene in ("alone", "fixed"):
            for key in ("expected_HPO_overlap", "HPO_overlap_difference", "HPO_empirical_p", "HPO_FDR"):
                self.assertIsNone(result.summaries[gene][key])
        self.assertIsNone(result.summaries["alone"]["mean_phenotype_similarity"])
        self.assertEqual(result.summaries["fixed"]["n_phenotype_pairs"], 10)
        reversed_result = phenotypes.analyse_phenotypes(
            dict(reversed(list(profiles.items()))), dict(reversed(list(genes.items()))),
            dict(reversed(list(sheets.items()))), eligible, None, seed=0,
        )
        self.assertEqual(result.summaries, reversed_result.summaries)

    def test_family_permutations_preserve_carrier_multiplicity_and_ignore_sibling_overlap(self):
        # AB and CD can trade places, E has no sibling, and F has many more terms.
        profiles = {p: frozenset(terms) for p, terms in zip("ABCDEF", ("X", "X", "Y", "Y", "X", "XYZ"))}
        sheets = {k: pd.DataFrame(columns=list(k)) for k in ("AB", "CD", "E", "F")}
        result = phenotypes.analyse_phenotypes(
            profiles, {"all": "ABE", "siblings": "AB"}, sheets, set(profiles), None,
            permutations=10_000, seed=33,
        )
        all_carriers = result.summaries["all"]
        self.assertEqual(all_carriers["n_phenotyped_families"], 2)
        self.assertEqual(all_carriers["n_phenotype_pairs"], 2)
        self.assertEqual(all_carriers["mean_phenotype_similarity"], 1)
        self.assertAlmostEqual(all_carriers["expected_HPO_overlap"], 0.5, delta=.02)
        self.assertAlmostEqual(all_carriers["HPO_empirical_p"], 0.5, delta=.02)
        self.assertEqual(result.summaries["siblings"]["n_phenotype_pairs"], 0)
        self.assertIsNone(result.summaries["siblings"]["mean_phenotype_similarity"])

    def test_permutations_can_exchange_members_of_the_same_annotation_bin(self):
        profiles = {p: frozenset(terms) for p, terms in zip("ABCD", ("X", "Y", "XYZ", "X"))}
        sheets = {"F1": pd.DataFrame(columns=["A", "B", "C"]), "F2": pd.DataFrame(columns=["D"])}
        result = phenotypes.analyse_phenotypes(profiles, {"gene": "AD"}, sheets, set(profiles), None)
        # Family F1 must contribute exactly one of A or B. C has a larger profile.
        row = result.summaries["gene"]
        self.assertAlmostEqual(row["expected_HPO_overlap"], .5, delta=.02)
        self.assertAlmostEqual(row["HPO_empirical_p"], .5, delta=.02)

    def test_sampling_large_strata_is_without_replacement(self):
        draws = phenotypes._sample_indices(np.random.default_rng(0), 1000, 10, 1000)
        self.assertEqual(draws.shape, (1000, 10))
        self.assertTrue(np.all(np.diff(np.sort(draws, axis=1), axis=1) > 0))
        self.assertTrue((draws >= 0).all() and (draws < 1000).all())

    def test_large_cohort_score_cache_and_small_cohort_matrix_agree(self):
        profiles = [frozenset("XY"), frozenset("YZ"), frozenset("Z")]
        pairs = np.array([0, 0, 1]), np.array([1, 2, 2])
        for size in (1, 1000):
            lookup = phenotypes._similarities(profiles * size)
            np.testing.assert_allclose(lookup(*pairs), [1 / 3, 0, 1 / 2])

    def test_semantic_lookup_scores_only_unique_unordered_pairs(self):
        profiles = [frozenset("XY"), frozenset("YZ"), frozenset("Z")]
        for size in (1, 1000):
            calls = []

            def score(a, b):
                calls.append((a, b))
                return len(a & b) / 2

            lookup = phenotypes._similarities(profiles * size, score)
            first, second = np.array([0, 1, 2]), np.array([1, 0, 0])
            for pair in ((first, second), (second, first)):
                np.testing.assert_allclose(lookup(*pair), [0.5, 0.5, 0])
            self.assertEqual(len(calls), 2)

    def test_ties_count_as_exceedances_when_other_groups_are_available(self):
        profiles = {p: frozenset("XY") for p in "ABCD"}
        sheets = {p: pd.DataFrame(columns=[p]) for p in profiles}
        analysis = phenotypes.analyse_phenotypes(
            profiles, {"gene": "ABC"}, sheets, set(profiles), None, permutations=19,
        )
        self.assertIsNone(analysis.z_scores["gene"])
        summary = analysis.summaries["gene"]
        self.assertEqual(summary["mean_phenotype_similarity"], 1)
        self.assertEqual(summary["HPO_overlap_difference"], 0)
        self.assertEqual(summary["HPO_empirical_p"], 1)
        self.assertEqual(summary["HPO_FDR"], 1)

    def test_shared_terms_count_distinct_carrier_families_against_profiled_background(self):
        profiles = {
            "A": frozenset("XYZ"), "B": frozenset("XYZ"), "C": frozenset("XY"),
            "D": frozenset("XY"), "E": frozenset("Z"), "F": frozenset("X"),
            "parent": frozenset("XYZ"), "other": frozenset("XYZ"),
        }
        sheets = {k: pd.DataFrame(columns=list(k)) for k in ("AB", "CD", "E", "F", "G")}
        sheets["F"] = pd.DataFrame(columns=["F", "parent"])
        analysis = phenotypes.analyse_phenotypes(
            profiles, {"gene": "ABCEG", "one_family": "AB"}, sheets, set("ABCDEFG"), None,
        )
        # G lacks a profile. F and the non-carrier sibling D supply background only.
        self.assertEqual(analysis.summaries["gene"]["n_phenotyped_families"], 3)
        book = Workbook(write_only=True)
        target = self.root / "terms.xlsx"
        with patch.object(phenotypes, "EXCEL_MAX_ROWS", 3):
            phenotypes.write_phenotype_sheets(book, analysis)
        book.save(target)
        tables = pd.read_excel(target, sheet_name=None)
        shared = pd.concat([tables["shared_phenotypes"], tables["shared_phenotypes_2"]])
        self.assertEqual(shared.Gene.tolist(), ["gene"] * 3)
        self.assertEqual(shared.hpo_id.tolist(), list("XYZ"))
        self.assertEqual(shared.n_carrier_families_with_term.tolist(), [2, 2, 2])
        self.assertEqual(shared.n_phenotyped_carrier_families.tolist(), [3, 3, 3])
        self.assertEqual(shared.n_cohort_families_with_term.tolist(), [3, 2, 2])
        self.assertEqual(shared.n_phenotyped_cohort_families.tolist(), [4, 4, 4])
        self.assertEqual(shared.cohort_prevalence.tolist(), [.75, .5, .5])
        np.testing.assert_allclose(shared.carrier_prevalence, 2 / 3)
        pairs = pd.concat([frame for key, frame in tables.items() if key.startswith("Phenotype_pairs")])
        self.assertEqual(len(pairs), 5)
        self.assertFalse(((pairs.participant_id_1 == "A") & (pairs.participant_id_2 == "B")).any())

    def test_optional_headers_column_order_and_blank_ids(self):
        for header, reverse in [
            ("", False), ("", True), ("hpo_id\tproband_id\n", True),
            ("participant_id\thpo_id\n", False),
        ]:
            rows = [("", "HP:0000003"), ("001", " "), (" 001 ", " HP:0000001 "),
                    (" ", "HP:0000004"), ("003", ""), ("002", "HP:0000002")]
            with self.subTest(header=header, reverse=reverse):
                self.tsv.write_text(header + "\nshort\n" + "".join(
                    "\t".join(pair[::-1] if reverse else pair) + "\n" for pair in rows
                ))
                self.assertEqual(phenotypes.load_phenotypes(self.tsv), {
                    "001": {"HP:0000001"}, "002": {"HP:0000002"},
                })

    def test_invalid_rows(self):
        for content, message in [
            ("person\tterm\n", "participant_id and hpo_id"),
            ("001\tbad_id\n", "line 1"),
            ("HP:0000001\t001\nbad_id\t002\n", "line 2"),
            ("participant_id\thpo_id\n001\tbad_id\n", "line 2"),
        ]:
            self.tsv.write_text(content)
            with self.subTest(content=content), self.assertRaisesRegex(ValueError, message):
                phenotypes.load_phenotypes(self.tsv)

    def test_workbook_only_counts_phenotyped_carriers_and_splits_pair_tabs(self):
        dfs = {
            "F1": pd.DataFrame([
                ("A", 1, "0/1"), ("A", 2, "0/2"), ("B", 3, "0/1")
            ], columns=["Gene", "pos", "001"]),
            "F2": pd.DataFrame([
                ("A", 4, "1/2", "0/1"), ("B", 5, "./.", "0/1"),
            ], columns=["Gene", "pos", "002", "004"]),
            "F3": pd.DataFrame({"Gene": ["A"], "pos": [6], "003": ["2|2"]}),
        }
        for family, frame in dfs.items():
            dfs[family] = frame.assign(chrom="1", ref="A", alts="T,C", FORMAT="GT", parent="0/1")
        summarize = partial(
            concatenate_dfs,
            proband_ids={"001", "002", "003", "004"}, male_probands=set(),
            gene_map={"A": "UA", "B": "UB"}, uniprot_db={}, x_genes=set(),
            phenotypes=phenotypes.load_phenotypes(self.tsv),
        )
        output = self.root / "genes.xlsx"
        with patch.object(phenotypes, "EXCEL_MAX_ROWS", 3):
            generate_per_gene_df(dfs, {"F1", "F3"}, output, summarize=summarize)
        stats = pd.read_excel(output, index_col="Gene")
        self.assertEqual(stats["n_phenotype_pairs"].to_dict(), {"A": 3, "B": 0})
        self.assertEqual(stats["n_phenotype_pairs_undiagnosed"].to_dict(), {"A": 1, "B": 0})
        self.assertAlmostEqual(stats.loc["A", "mean_phenotype_similarity"], 1 / 9)
        self.assertEqual(stats.loc["A", "mean_phenotype_similarity_undiagnosed"], 0)
        self.assertTrue(pd.isna(stats.loc["B", "mean_phenotype_similarity"]))
        self.assertTrue(pd.isna(stats.loc["B", "mean_phenotype_similarity_undiagnosed"]))
        book = load_workbook(output, read_only=True)
        try:
            self.assertIn("shared_phenotypes", book.sheetnames)
            first, second = list(book["Phenotype_pairs"].values), list(book["Phenotype_pairs_2"].values)
            self.assertEqual(len(first), 3)
            self.assertEqual(first[0], second[0])
            self.assertEqual(first[1][:3], ("A", "001", "002"))
            self.assertAlmostEqual(first[1][3], 1 / 3)
            self.assertEqual(second[1], ("A", "002", "003", 0))
        finally:
            book.close()

    def test_cli_reads_participant_ids_and_only_writes_optional_tab_when_enabled(self):
        workbook = self.root / "cohort.xlsx"
        rows = pd.DataFrame({
            "chrom": ["1"], "pos": [10], "ref": ["G"], "alts": ["T"], "Gene": ["ENSG1"],
            "SYMBOL": ["A"], "FORMAT": ["GT:DP"], "HGVSc": ["TX:c.1G>T"], "HGVSp": ["P:p.A1B"],
            "filter": ["PASS"], "001": ["0/1:17"], "002": ["1|0:25"], "parent": ["0/1:21"],
        })
        rows.to_excel(workbook, sheet_name="F1", index=False)
        ped = self.root / "cohort.ped"
        ped.write_text("F1\t001\t0\t0\t1\t2\nF1\t002\t0\t0\t2\t2\nF1\tparent\t0\t0\t1\t1\n")
        args = [
            "--plots", "none", "--input", str(workbook), "--ped", str(ped),
            "--output", str(self.root),
        ]
        output = self.root / "cohort_per_gene.xlsx"
        with (
            patch.object(reference_data, "load_gene_map", return_value={"A": "UA"}),
            patch.object(reference_data, "load_uniprot_db", return_value={}),
            patch.object(reference_data, "load_x_genes", return_value=set()),
        ):
            run_vase_ui.main([*args, "--phenotype-similarity", str(self.tsv)])
            result = pd.read_excel(output)
            self.assertEqual(result.loc[0, "n_families"], 1)
            self.assertEqual(result.loc[0, "n_phenotyped_families"], 1)
            self.assertEqual(result.loc[0, "n_phenotype_pairs"], 0)
            self.assertTrue(pd.isna(result.loc[0, "mean_phenotype_similarity"]))
            self.assertTrue(pd.isna(result.loc[0, "HPO_empirical_p"]))
            self.assertTrue(pd.read_excel(output, sheet_name="Phenotype_pairs").empty)
            self.assertTrue(pd.read_excel(output, sheet_name="shared_phenotypes").empty)
            run_vase_ui.main(args)
            with pd.ExcelFile(output) as book:
                self.assertNotIn("Phenotype_pairs", book.sheet_names)
                self.assertNotIn("shared_phenotypes", book.sheet_names)
                self.assertNotIn("n_phenotype_pairs", book.parse(0))

    def test_cli_runs_independent_seeded_tests_for_selected_families(self):
        workbook = self.root / "study.xlsx"
        ped = self.root / "study.ped"
        selected = self.root / "selected.txt"
        rules = self.root / "rules.txt"
        ped.write_text("".join(f"F{p}\t{p}\t0\t0\t1\t2\n" for p in "ABCD"))
        selected.write_text("FA\nFB\nFC\n")
        rules.write_text("n_families > 0\n")
        self.tsv.write_text("participant_id\thpo_id\n" + "".join(
            f"{person}\tHP:000000{term}\n" for person, term in zip("ABCD", "1122")
        ))
        members = {"PAIR": "AB", "ZERO": "AD", "SINGLE": "D"}
        sheets = {}
        with pd.ExcelWriter(workbook) as writer:
            for person in "ABCD":
                row = pd.DataFrame({
                    "chrom": "1", "pos": [1, 2, 3], "ref": "A", "alts": "T",
                    "Gene": ["ENSG1", "ENSG2", "ENSG3"], "SYMBOL": list(members),
                    "HGVSc": "TX:c.1A>T", "HGVSp": "P:p.A1T", "filter": "PASS",
                    "FORMAT": "GT:DP",
                    person: ["0/1:25" if person in people else "0/0:25" for people in members.values()],
                })
                sheets["F" + person] = row
                row.to_excel(writer, sheet_name="F" + person, index=False)
        with (
            patch.object(reference_data, "load_gene_map", return_value={g: g for g in members}),
            patch.object(reference_data, "load_uniprot_db", return_value={}),
            patch.object(reference_data, "load_x_genes", return_value=set()),
        ):
            run_vase_ui.main([
                "--input", str(workbook), "--ped", str(ped), "--output", str(self.root),
                "--plots", "none", "--offline", "--undiagnosed", str(selected),
                "--gene-hit-rules", str(rules), "--phenotype-similarity", str(self.tsv),
                "--phenotype-permutations", "55", "--phenotype-seed", "11",
            ])
        tables = pd.read_excel(self.root / "study_per_gene.xlsx", sheet_name=None)
        stats = tables["Sheet1"].set_index("Gene")
        profiles = phenotypes.load_phenotypes(self.tsv)
        for suffix, people in [("", "ABCD"), ("_undiagnosed", "ABC")]:
            expected = phenotypes.analyse_phenotypes(
                profiles, members, {"F" + p: sheets["F" + p] for p in people}, set("ABCD"),
                None, permutations=55, seed=11,
            ).summaries
            for field in ("HPO_empirical_p", "HPO_FDR", "expected_HPO_overlap"):
                self.assertAlmostEqual(stats.at["PAIR", field + suffix], expected["PAIR"][field])
            candidates = tables["Candidate_genes" + suffix].set_index("Gene")
            self.assertAlmostEqual(candidates.at["PAIR", "HPO_FDR"], expected["PAIR"]["HPO_FDR"])
        self.assertEqual(stats.at["ZERO", "HPO_empirical_p"], 1)
        self.assertTrue(pd.isna(stats.at["ZERO", "HPO_empirical_p_undiagnosed"]))
        self.assertAlmostEqual(stats.at["PAIR", "HPO_FDR"], 2 * stats.at["PAIR", "HPO_empirical_p"])
        self.assertAlmostEqual(
            stats.at["PAIR", "HPO_FDR_undiagnosed"], stats.at["PAIR", "HPO_empirical_p_undiagnosed"]
        )
