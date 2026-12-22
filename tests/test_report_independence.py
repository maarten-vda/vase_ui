"""Exercise complete, offline reports across workbook and CLI invocation boundaries."""

from contextlib import redirect_stdout
from io import StringIO
from pathlib import Path
import re
from tempfile import TemporaryDirectory
import unittest
from unittest.mock import patch
import warnings

import pandas as pd

import run_vase_ui as report
from vase_ui import loader, reference_data
from vase_ui.models import ReportOptions


class ReportIndependenceTests(unittest.TestCase):
    def setUp(self):
        folder = TemporaryDirectory()
        self.addCleanup(folder.cleanup)
        self.root = Path(folder.name)
        # Both workbooks have the same sample names and multiallelic site.
        # The first proband is P1 (male, mother present), the second P2 (female).
        self.write_pair(
            "first", "F1", "P1\t0\tP2\t1\t2\nP2\t0\t0\t2\t1",
            [
                ("1", 10, "C,G", "BOTH", "1/1:0,20,0", "0/2:10,0,10"),
                ("X", 20, "T", "XGENE", "1/1:0,20", "0/0:20,0"),
            ],
        )
        self.write_pair(
            "second", "F2", "P1\t0\t0\t1\t1\nP2\t0\t0\t2\t2",
            [
                ("1", 10, "C,G", "BOTH", "0/1:10,10,0", "0/2:8,0,12"),
                ("X", 30, "T", "XGENE", "0/1:12,8", "1/1:0,20"),
            ],
        )

    def write_pair(self, name, family, pedigree, variants):
        rows = pd.DataFrame(variants, columns=["chrom", "pos", "alts", "SYMBOL", "P1", "P2"])
        rows = rows.assign(
            ref="A", FORMAT="GT:AD", Gene="ENSG_" + rows["SYMBOL"], filter="PASS",
            Consequence="missense_variant", HGVSc="TX:c.1A>C", HGVSp="P:p.K1N",
        )
        rows.to_excel(self.root / f"{name}.xlsx", sheet_name=family, index=False)
        lines = "".join(f"{family}\t{line}\n" for line in pedigree.splitlines())
        (self.root / f"{name}.ped").write_text(lines, encoding="utf-8")

    def run_cli(self, output_name, names, *options, plots="none"):
        output = self.root / output_name
        args = [
            "--plots", plots, "--output", str(output),
            "--input", ",".join(str(self.root / f"{name}.xlsx") for name in names),
            "--ped", ",".join(str(self.root / f"{name}.ped") for name in names),
            *options,
        ]
        proteins = {
            "U1": {"gene_name": "Shared gene", "length": 100},
            "UX": {"gene_name": "X-linked gene", "length": 200},
        }
        with (
            patch.object(reference_data, "load_gene_map", return_value={"BOTH": "U1", "XGENE": "UX"}),
            patch.object(reference_data, "load_uniprot_db", return_value=proteins),
            patch.object(reference_data, "load_x_genes", return_value=["XGENE"]),
            redirect_stdout(StringIO()),
        ):
            report.main(args)
        return output

    def test_overlapping_genes_have_separate_html_rows_but_one_cohort_site(self):
        rows = pd.read_excel(self.root / "first.xlsx").iloc[[0, 0, 0, 0]].copy()
        rows["SYMBOL"] = ["BOTH", "BOTH", "XGENE", "WRONG"]
        rows["Gene"] = "ENSG_" + rows["SYMBOL"]
        rows["Feature"] = ["TX_FIRST", "TX_MANE", "TX_OTHER", "TX_WRONG"]
        rows["MANE_SELECT"] = ["", "NM_123", "", ""]
        rows["ALLELE"] = [1, 1, 1, 2]
        rows.to_excel(self.root / "first.xlsx", sheet_name="F1", index=False)
        output = self.run_cli("shared", ["first"], "--offline")
        for name in ("first_report.html", "first_per_gene.html"):
            page = (output / name).read_text(encoding="utf-8")
            if name == "first_report.html":
                self.assertIn("Variant Statistics for family ID F1", page)
                self.assertEqual(re.findall(r'<span class="stat-number">(.*?)</span>', page), ["1", "1", "0"])
            self.assertEqual(page.count("TX_MANE"), 1)
            self.assertEqual(page.count("TX_OTHER"), 1)
            self.assertNotIn("TX_FIRST", page)
            self.assertNotIn("TX_WRONG", page)
        genes = pd.read_excel(output / "first_per_gene.xlsx", index_col="Gene")
        self.assertEqual(genes.n_unique_variants.to_dict(), {"BOTH": 1, "XGENE": 1})
        stats = pd.read_csv(output / "first_stats.tsv", sep="\t", index_col="Statistic")
        self.assertEqual(stats.at["Number of unique variants", "Count"], 1)
        self.assertEqual(stats.at["Number of variants scaled by probands", "Count"], 1)

    def test_workbooks_use_their_own_pedigree_in_both_input_orders(self):
        for names in [("first", "second"), ("second", "first")]:
            output = self.run_cli("-".join(names), names)
            for name, peer, family, sites, doublets, hom, hemi in [
                ("first", "second", "F1", ["1-10-A-C", "X-20-A-T"], 1, 2, 1),
                ("second", "first", "F2", ["1-10-A-G", "X-30-A-T"], 0, 1, 0),
            ]:
                with self.subTest(order=names, workbook=name):
                    family_html = (output / f"{name}_report.html").read_text(encoding="utf-8")
                    gene_html = (output / f"{name}_per_gene.html").read_text(encoding="utf-8")
                    self.assertIn(f'const PROBAND_TABS = ["{family}"];', family_html)
                    self.assertIn('const GENE_LIST = ["BOTH", "XGENE"];', gene_html)
                    for page in (family_html, gene_html):
                        links = re.findall(r"gnomad\.broadinstitute\.org/variant/([^?]+)\?", page)
                        self.assertCountEqual(links, sites)
                        self.assertNotIn("shared_gene_", page)

                    stats = pd.read_csv(output / f"{name}_stats.tsv", sep="\t", index_col="Statistic")
                    counts = stats["Count"]
                    self.assertFalse(stats.index.str.contains("shared_gene_").any())
                    self.assertEqual(counts["Number of doublets"], doublets)
                    self.assertEqual(counts["Number of singletons"], 1 - doublets)
                    self.assertEqual(counts["Number of unique homozygous variants"], hom)
                    self.assertEqual(counts["Number of unique hemizygous variants"], hemi)

                    genes = pd.read_excel(output / f"{name}_per_gene.xlsx", index_col="Gene")
                    self.assertNotIn("in_panel", genes)
                    self.assertEqual(genes["n_chrX_hemizygotes"].to_dict(), {"BOTH": 0, "XGENE": hemi})
                    self.assertEqual(genes["n_hom_probands"].to_dict(), {"BOTH": hom - 1, "XGENE": 1})
                    self.assertEqual(genes.filter(like="n_isec_").to_dict(), {
                        f"n_isec_{peer}.xlsx": {"BOTH": 1, "XGENE": 0},
                    })
                    self.assertEqual(genes[f"shared_gene_{peer}.xlsx"].to_dict(), {
                        "BOTH": True, "XGENE": True,
                    })

    def test_workbooks_share_options_but_own_their_sheets_and_proband_sets(self):
        options = ReportOptions(gene_panel=frozenset({"BOTH"}), panel_filter=True)
        with redirect_stdout(StringIO()):
            first, second = [
                loader.load_report(
                    self.root / f"{name}.xlsx", self.root / f"{name}.ped", self.root / name, options
                )
                for name in ("first", "second")
            ]
        self.assertIs(first.options, second.options)
        self.assertEqual(first.probands, {"P1"})
        self.assertEqual(first.male_probands, {"P1"})
        self.assertEqual(second.probands, {"P2"})
        self.assertEqual(second.male_probands, set())
        self.assertEqual(first.families["F1"]["SYMBOL"].tolist(), ["BOTH"])
        self.assertEqual(second.families["F2"]["SYMBOL"].tolist(), ["BOTH"])
        self.assertIsNot(first.pedigree, second.pedigree)
        self.assertEqual(first.output_prefix, self.root / "first")
        self.assertEqual(second.input_path, self.root / "second.xlsx")

    def test_panel_annotates_all_genes_and_only_filters_when_requested(self):
        panel = self.root / "genes.txt"
        panel.write_text(" BOTH \n", encoding="utf-8")
        for name, options, expected in [
            ("annotated", [], {"BOTH": True, "XGENE": False}),
            ("filtered", ["--panel-filter"], {"BOTH": True}),
        ]:
            with self.subTest(name=name):
                output = self.run_cli(name, ["first"], "--panel", str(panel), *options)
                genes = pd.read_excel(output / "first_per_gene.xlsx", index_col="Gene")
                self.assertEqual(genes["in_panel"].to_dict(), expected)
                html = (output / "first_per_gene.html").read_text(encoding="utf-8")
                self.assertEqual("XGENE" in html, "XGENE" in expected)

    def test_gene_hit_file_is_shared_across_workbooks_and_reloaded_on_the_next_run(self):
        rules = self.root / "my genes.rules"
        rules.write_text("n_hemizygotes > 0\n")
        with patch.object(report, "load_gene_hit_rules", wraps=report.load_gene_hit_rules) as load:
            output = self.run_cli("custom", ["first", "second"], "--gene-hit-rules", str(rules))
            load.assert_called_once()
        for name, expected in [("first", ["XGENE"]), ("second", [])]:
            sheets = pd.read_excel(output / f"{name}_per_gene.xlsx", sheet_name=None)
            self.assertEqual(sheets["Candidate_genes"].Gene.tolist(), expected)
            self.assertEqual(sheets["Sheet1"].Gene.tolist(), ["BOTH", "XGENE"])

        rules.write_text("Gene == 'BOTH'\n")
        changed = self.run_cli("changed", ["first"], "--gene-hit-rules", str(rules))
        defaults = self.run_cli("default", ["first"])
        for directory, expected in [(changed, ["BOTH"]), (defaults, [])]:
            hits = pd.read_excel(directory / "first_per_gene.xlsx", sheet_name="Candidate_genes")
            self.assertEqual(hits.Gene.tolist(), expected)

    def test_gene_counts_use_pedigree_and_clinvar_across_transcripts(self):
        workbook = self.root / "first.xlsx"
        rows = pd.read_excel(workbook)
        rows["P3"] = ["0/0:20,0,0", "0/0:20,0"]
        rows["CLIN_SIG"] = [None, "benign"]
        later = rows.iloc[[1]].assign(CLIN_SIG=" Pathogenic / Likely_pathogenic ")
        pd.concat([rows, later]).to_excel(workbook, sheet_name="F1", index=False)
        (self.root / "first.ped").write_text(
            "F1\tP1\tP3\tP2\t1\t2\nF1\tP2\t0\t0\t2\t1\nF1\tP3\t0\t0\t1\t1\n"
        )
        output = self.run_cli("counts", ["first"])
        genes = pd.read_excel(output / "first_per_gene.xlsx", index_col="Gene")
        for column in ("n_de_novo_variants", "n_de_novo_calls", "n_clinvar_pathogenic"):
            self.assertEqual(genes[column].to_dict(), {"BOTH": 0, "XGENE": 1})
        counts = pd.read_csv(output / "first_stats.tsv", sep="\t", index_col="Statistic")["Count"]
        self.assertEqual(counts["Number of unique de novo variants"], 1)

    def test_trio_uses_text_ids_and_each_rows_format_in_all_reports(self):
        rows = pd.DataFrame([
            ("1", 10, "BOTH", "GT:DP", "0|2:30", "0|0:25", "0/0:24"),
            ("1", 11, "BOTH", "DP:GT", "30:2|2", "25:0|0", "24:0/0"),
            ("1", 12, "BOTH", "GT", "1/0", "0/0", "0/."),
            ("X", 13, "XGENE", "GT", 1, 0, 0),
            ("1", 14, "BOTH", "GT", "1/.", "0/0", "0/0"),
        ], columns=["chrom", "pos", "SYMBOL", "FORMAT", 12, "0002", "0003"])
        rows = rows.assign(
            ref="A", alts="C,G", Gene="ENSG_" + rows["SYMBOL"], filter="PASS",
            Consequence="missense_variant", HGVSc="TX:c.1A>C", HGVSp="P:p.K1N",
        )
        rows.to_excel(self.root / "trio.xlsx", sheet_name="007", index=False)
        (self.root / "trio.ped").write_text(
            "007\t12\t0002\t0003\t1\t2\n007\t0002\t0\t0\t1\t1\n007\t0003\t0\t0\t2\t1\n"
        )
        output = self.run_cli("mixed", ["trio"])
        counts = pd.read_csv(output / "trio_stats.tsv", sep="\t", index_col="Statistic")["Count"]
        self.assertEqual(counts["Number of trios"], 1)
        self.assertEqual(counts["Number of unique variants"], 4)
        self.assertEqual(counts["Number of unique de novo variants"], 3)
        self.assertEqual(counts["Number of unique heterozygous variants"], 2)
        self.assertEqual(counts["Number of unique homozygous variants"], 1)
        self.assertEqual(counts["Number of unique hemizygous variants"], 1)
        genes = pd.read_excel(output / "trio_per_gene.xlsx", index_col="Gene")
        self.assertEqual(genes["n_de_novo_calls"].to_dict(), {"BOTH": 2, "XGENE": 1})
        self.assertEqual(genes.loc["BOTH", "n_het_probands"], 2)
        self.assertEqual(genes.loc["BOTH", "n_hom_probands"], 1)
        self.assertEqual(genes.loc["XGENE", "n_chrX_hemizygotes"], 1)
        for view in ("report", "per_gene"):
            page = (output / f"trio_{view}.html").read_text(encoding="utf-8")
            for text in ("0002", "0003", "Haploid alternate", "Partial call", "Heterozygous", "Homozygous"):
                self.assertIn(text, page)

    def test_empty_panel_with_undiagnosed_families(self):
        panel = self.root / "empty.txt"
        panel.write_text("", encoding="utf-8")
        families = self.root / "families.txt"
        families.write_text("F1\n", encoding="utf-8")
        args = ["--panel", str(panel), "--undiagnosed", str(families)]
        annotated = self.run_cli("annotated", ["first"], *args)
        genes = pd.read_excel(annotated / "first_per_gene.xlsx")
        self.assertEqual(genes["in_panel"].tolist(), [False, False])
        filtered = self.run_cli("filtered", ["first"], *args, "--panel-filter")
        genes = pd.read_excel(filtered / "first_per_gene.xlsx")
        self.assertEqual(list(genes)[:4], ["Gene", "full_name", "gene_length", "in_panel"])
        self.assertTrue(genes.empty)

    def test_plots_only_pairs_probands_and_skips_report_inputs(self):
        panel = self.root / "genes.txt"
        panel.write_text("BOTH\n", encoding="utf-8")
        with (
            patch.object(report, "generate_plots") as plot,
            patch.object(loader, "load_go_scores", side_effect=AssertionError),
            patch.object(loader, "group_variants", side_effect=AssertionError),
            patch.object(report, "get_gene_variant_sets", side_effect=AssertionError),
        ):
            self.run_cli(
                "plots", ["second", "first"], "--no-reports",
                "--make_go_enrichments", "missing.tsv", "--undiagnosed", "missing.txt",
                "--panel", str(panel), "--panel-filter", plots="basic",
            )
        self.assertEqual(plot.call_count, 2)
        for call, name, family, proband in zip(
            plot.call_args_list, ["second", "first"], ["F2", "F1"], ["P2", "P1"], strict=True
        ):
            sheets, probands, prefix, mode = call.args
            self.assertEqual((prefix, mode), (self.root / "plots" / name, "basic"))
            self.assertEqual(probands, {proband})
            self.assertEqual(list(sheets), [family])
            self.assertEqual(sheets[family]["SYMBOL"].tolist(), ["BOTH"])
            self.assertNotIn("P1%raw", sheets[family])

    def test_failed_write_does_not_leave_report_state_or_change_warning_filters(self):
        filters = list(warnings.filters)
        with (
            patch.object(report.html, "generate_html_report", side_effect=RuntimeError("write failed")),
            self.assertRaisesRegex(RuntimeError, "write failed"),
        ):
            self.run_cli("broken", ["first"])
        self.assertEqual(warnings.filters, filters)
        output = self.run_cli("retry", ["second"])
        self.assertTrue((output / "second_stats.tsv").is_file())
        self.assertEqual(warnings.filters, filters)
        for name in (
            "probands_list", "male_probands_list", "ped_file_df", "go_enrichments_df",
            "gene_dict", "uniprot_db_dict", "x_genes",
        ):
            self.assertNotIn(name, vars(report))

    def test_generated_go_scores_are_saved_once_and_shared_across_workbooks(self):
        counts = self.root / "counts.tsv"
        counts.write_text("BOTH\t2\n", encoding="utf-8")
        scores = self.root / "results" / "go_enrichment_scores.tsv"

        def generate_scores(command, *, check):
            self.assertTrue(check)
            self.assertEqual(command[2:], ["--input", str(counts), "--output", str(scores)])
            scores.write_text(
                "Key\tF_enrichment_norm\tP_enrichment_norm\tC_enrichment_norm\n"
                "U1\t0.25\t0.5\t0.75\n",
                encoding="utf-8",
            )

        with patch.object(loader.subprocess, "run", side_effect=generate_scores) as generate:
            output = self.run_cli("results", ["first", "second"], "--make_go_enrichments", str(counts))
        generate.assert_called_once()
        self.assertTrue(scores.is_file())
        for name in ("first", "second"):
            genes = pd.read_excel(output / f"{name}_per_gene.xlsx", index_col="Gene")
            self.assertEqual(genes.loc["BOTH", "mean_go_enrichment"], 0.5)

    def test_go_scores_do_not_carry_over_to_next_invocation(self):
        scores = self.root / "scores.tsv"
        scores.write_text(
            "Key\tF_enrichment_norm\tP_enrichment_norm\tC_enrichment_norm\n"
            "U1\t0.25\t0.5\t0.75\nUX\t0.75\t0.75\t0.75\n",
            encoding="utf-8",
        )
        scored = self.run_cli("scored", ["first"], "--make_go_enrichments", str(scores))
        plain = self.run_cli("plain", ["first"])
        go_label = (
            r'<span class="stat-number">([^<]+)</span>\s*'
            r'<span class="stat-label">Mean GO Enrichment Score</span>'
        )
        for output, means, labels in [
            (scored, [0.5, 0.75], ["0.5", "0.75"]),
            (plain, ["N/A", "N/A"], ["No data", "No data"]),
        ]:
            with self.subTest(run=output.name, report="Excel"):
                genes = pd.read_excel(output / "first_per_gene.xlsx", keep_default_na=False)
                self.assertEqual(genes["mean_go_enrichment"].tolist(), means)
                if output == plain:
                    for column in ("f_enrichment", "p_enrichment", "c_enrichment"):
                        self.assertEqual(genes[column].tolist(), ["N/A", "N/A"])
            with self.subTest(run=output.name, report="HTML"):
                html = (output / "first_per_gene.html").read_text(encoding="utf-8")
                self.assertEqual(re.findall(go_label, html), labels)
