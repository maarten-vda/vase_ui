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

import process_multisample_sheet as legacy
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

                    stats = pd.read_csv(output / f"{name}_stats.tsv", sep="\t", index_col="Statistic")
                    counts = stats["Count"]
                    self.assertEqual(counts["Number of doublets"], doublets)
                    self.assertEqual(counts["Number of singletons"], 1 - doublets)
                    self.assertEqual(counts["Number of unique homozygous variants"], hom)
                    self.assertEqual(counts["Number of unique hemizygous variants"], hemi)

                    genes = pd.read_excel(output / f"{name}_per_gene.xlsx", index_col="Gene")
                    self.assertEqual(genes["n_chrX_hemizygotes"].to_dict(), {"BOTH": 0, "XGENE": hemi})
                    self.assertEqual(genes["n_hom_probands"].to_dict(), {"BOTH": hom - 1, "XGENE": 1})
                    self.assertEqual(genes.filter(like="n_isec_").to_dict(), {
                        f"n_isec_{peer}.xlsx": {"BOTH": 1, "XGENE": 0},
                    })

    def test_workbooks_share_options_but_own_their_sheets_and_proband_sets(self):
        options = ReportOptions(gene_panel=frozenset({"BOTH"}))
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
                "--go_scores", "missing.tsv", "--undiagnosed", "missing.txt",
                "--panel_path", str(panel), plots="basic",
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
            self.assertNotIn(name, vars(legacy))

    def test_go_scores_do_not_carry_over_to_next_invocation(self):
        scores = self.root / "scores.tsv"
        scores.write_text(
            "Key\tF_enrichment_norm\tP_enrichment_norm\tC_enrichment_norm\n"
            "U1\t0.25\t0.5\t0.75\nUX\t0.75\t0.75\t0.75\n",
            encoding="utf-8",
        )
        scored = self.run_cli("scored", ["first"], "--go_scores", str(scores))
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
