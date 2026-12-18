import io
import tempfile
import unittest
from contextlib import redirect_stderr
from pathlib import Path
from unittest.mock import Mock, patch

import pandas as pd

import run_vase_ui as report
from vase_ui import cli


class MultipleReportTests(unittest.TestCase):
    def test_parses_comma_separated_paths_and_rejects_empty_entries(self):
        self.assertEqual(
            cli.parse_path_list(" one.xlsx, two.xlsx ", "--input"),
            ["one.xlsx", "two.xlsx"],
        )
        with self.assertRaisesRegex(ValueError, "--input"):
            cli.parse_path_list("one.xlsx,,two.xlsx", "--input")

    def test_main_rejects_different_input_and_ped_counts(self):
        stderr = io.StringIO()
        with redirect_stderr(stderr), self.assertRaises(SystemExit) as error:
            report.main(["--input", "one.xlsx,two.xlsx", "--ped", "one.ped"])
        self.assertEqual(error.exception.code, 2)
        self.assertIn("one PED file for each input", stderr.getvalue())

    def test_builds_output_paths_from_input_stems(self):
        self.assertEqual(
            cli.build_output_names(["one.xlsx", "two.xlsx"]),
            ["one", "two"],
        )
        self.assertEqual(
            cli.build_output_names(
                ["one.xlsx", "two.xlsx"], "reports"
            ),
            ["reports/one", "reports/two"],
        )
        with self.assertRaisesRegex(ValueError, "duplicate output"):
            cli.build_output_names(
                ["first/sample.xlsx", "second/sample.xlsx"], "reports"
            )

    def test_intersections_count_unique_variants_per_gene_and_peer(self):
        first = {
            "GENE1": {("1", "10", "A", "C"), ("1", "11", "G", "A")},
            "GENE2": {("2", "20", "C", "T")},
        }
        second = {
            "GENE1": {("1", "10", "A", "C"), ("1", "12", "T", "G")},
        }
        third = {"GENE2": {("2", "20", "C", "T")}}

        counts = report.get_intersection_counts(
            first, {"second.xlsx": second, "third.xlsx": third}
        )

        self.assertEqual(counts["second.xlsx"], {"GENE1": 1})
        self.assertEqual(counts["third.xlsx"], {"GENE2": 1})
        self.assertEqual(counts["second.xlsx"]["GENE2"], 0)
        self.assertEqual(counts["third.xlsx"]["GENE1"], 0)

    def test_writes_per_gene_intersection_columns(self):
        concatenated = pd.DataFrame({"Gene": ["GENE1"]})
        stats = {"GENE1": {"total_n_variants": 2}}
        intersection_counts = {"other.xlsx": {"GENE1": 1}}

        with tempfile.TemporaryDirectory() as temp_dir:
            output_path = Path(temp_dir) / "per_gene.xlsx"
            summarize = Mock(return_value=(concatenated, stats, 1, ""))
            report.generate_per_gene_df(
                {}, [], output_path, intersection_counts, summarize=summarize
            )
            summarize.assert_called_once_with({})
            result = pd.read_excel(output_path)

        self.assertEqual(result.loc[0, "n_isec_other.xlsx"], 1)
        self.assertTrue(result.loc[0, "shared_gene_other.xlsx"])

    def test_main_pairs_each_report_with_ped_and_calculates_peer_intersections(self):
        report_data = {
            "first.xlsx": {
                "F1": pd.DataFrame(
                    [
                        ["1", 10, "A", "C", "GENE1"],
                        ["1", 11, "G", "A", "GENE1"],
                    ],
                    columns=["chrom", "pos", "ref", "alts", "SYMBOL"],
                )
            },
            "second.xlsx": {
                "F2": pd.DataFrame(
                    [
                        ["1", 10, "A", "C", "GENE1"],
                        ["1", 12, "T", "G", "GENE1"],
                    ],
                    columns=["chrom", "pos", "ref", "alts", "SYMBOL"],
                )
            },
        }
        generated_intersections = []
        stats_pedigrees = []
        stats_paths = []

        def fake_generate_per_gene_df(
            families, selected, output, intersections, *, summarize, gene_panel, predictor_means,
            gene_hit_rules, undiagnosed_predictor_means, undiagnosed_intersections, gencc
        ):
            self.assertIsNone(gene_panel)
            self.assertEqual(len(gene_hit_rules.include), 8)
            self.assertEqual(summarize.keywords["proband_ids"], {"P1"} if "F1" in families else {"P2"})
            self.assertIsNone(summarize.keywords["go_enrichments_df"])
            generated_intersections.append((output, intersections))
            return pd.DataFrame(), pd.DataFrame(columns=["Gene"]), pd.DataFrame(), pd.DataFrame()

        with tempfile.TemporaryDirectory() as temp_dir:
            ped_paths = [Path(temp_dir) / "first.ped", Path(temp_dir) / "second.ped"]
            ped_paths[0].write_text("F1\tP1\t0\t0\t1\t2\n")
            ped_paths[1].write_text("F2\tP2\t0\t0\t2\t2\n")
            args = [
                "--input",
                "first.xlsx,second.xlsx",
                "--ped",
                ",".join(str(path) for path in ped_paths),
                "--output",
                str(Path(temp_dir) / "parent" / "output"),
            ]
            output_dir = Path(temp_dir) / "parent" / "output"

            with (
                patch.object(
                    report.loader,
                    "load_and_process_vase_report",
                    side_effect=lambda path: report_data[path],
                ),
                patch.object(
                    report.annotations,
                    "prepare_annotations",
                    side_effect=lambda df, _, sample_ids: df.rename(columns={"SYMBOL": "Gene"}),
                ),
                patch.object(
                    report.html,
                    "generate_html_table_section",
                    return_value="<section></section>",
                ),
                patch.object(report.html, "generate_html_report"),
                patch.object(
                    report,
                    "generate_per_gene_df",
                    side_effect=fake_generate_per_gene_df,
                ),
                patch.object(
                    report,
                    "write_cohort_stats",
                    side_effect=lambda ped, _samples, _variants, output_path: (
                        stats_pedigrees.append(ped["individual_id"].iloc[0]),
                        stats_paths.append(output_path),
                    ),
                ),
                patch.object(report.html, "generate_per_gene_html"),
            ):
                report.main(args)
            self.assertTrue(output_dir.is_dir())

        self.assertEqual(stats_pedigrees, ["P1", "P2"])
        self.assertEqual(
            stats_paths,
            [
                str(output_dir / "first_stats.tsv"),
                str(output_dir / "second_stats.tsv"),
            ],
        )
        self.assertEqual(
            [output for output, _ in generated_intersections],
            [
                str(output_dir / "first_per_gene.xlsx"),
                str(output_dir / "second_per_gene.xlsx"),
            ],
        )
        self.assertEqual(
            generated_intersections[0][1]["second.xlsx"]["GENE1"], 1
        )
        self.assertEqual(
            generated_intersections[1][1]["first.xlsx"]["GENE1"], 1
        )


if __name__ == "__main__":
    unittest.main()
