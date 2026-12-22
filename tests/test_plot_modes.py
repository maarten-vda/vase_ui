import re
import unittest
from contextlib import redirect_stderr
from io import StringIO
from pathlib import Path
from tempfile import TemporaryDirectory
from unittest.mock import patch

import pandas as pd

import cohort_plots as charts
import run_vase_ui as report
from vase_ui import reference_data
from vase_ui.plots import common


class PlotModes(unittest.TestCase):
    def setUp(self):
        folder = TemporaryDirectory()
        self.addCleanup(folder.cleanup)
        self.output = Path(folder.name)
        data = Path(report.__file__).parent / 'test_data'
        self.args = ['--input', str(data / 'tooltip_annotations_vase.xlsx'),
                     '--ped', str(data / 'tooltip_annotations.ped'), '--output', folder.name]

    def run_cli(self, *options):
        report.main([*self.args, *options])

    def test_mutually_exclusive(self):
        error = StringIO()
        with redirect_stderr(error), self.assertRaises(SystemExit) as exc:
            self.run_cli('--plots', 'none', '--no-reports')
        self.assertEqual(exc.exception.code, 2)
        self.assertIn('mutually exclusive', error.getvalue())

    def test_default_runs_only_reports(self):
        self.check_reports_only()

    def test_unknown_plot_rejected(self):
        config = self.output / 'plots.toml'
        config.write_text('[plots]\ninclude = ["typo"]\n')
        error = StringIO()
        with redirect_stderr(error), self.assertRaises(SystemExit):
            self.run_cli('--params', str(config))
        self.assertIn('Invalid parameter plots.include', error.getvalue())

    def test_plot_selection_conflicts_with_either_explicit_mode(self):
        config = self.output / 'plots.toml'
        config.write_text('[plots]\ninclude = ["read_depth"]\n')
        for mode in ('none', 'all'):
            error = StringIO()
            with self.subTest(mode=mode), redirect_stderr(error), self.assertRaises(SystemExit) as exc:
                self.run_cli('--plots', mode, '--params', str(config))
            self.assertEqual(exc.exception.code, 2)
            self.assertIn(f'Choose either --plots {mode} or [plots].include', error.getvalue())

    def test_saved_defaults_do_not_enable_plots(self):
        from vase_ui.params import has_plot_selection, load_params, write_params

        config = self.output / 'saved.toml'
        write_params(config, load_params())
        self.assertFalse(has_plot_selection(config))

    def test_implicit_plot_mode_and_unrelated_settings(self):
        from vase_ui import cli
        parser = cli.build_parser()
        config = self.output / 'plots.toml'
        for setting, flags, expected in [
            ('top_genes = 5', [], 'none'),
            ('top_genes = 5', ['--plots', 'all'], 'all'),
            ('include = ["ideogram"]', [], 'all'),
        ]:
            with self.subTest(setting=setting, flags=flags):
                config.write_text(f'[plots]\n{setting}\n')
                args = parser.parse_args([*self.args, '--params', str(config), *flags])
                cli.validate_args(parser, args)
                self.assertEqual(args.plots, expected)

    def test_selected_plots_only(self):
        config = self.output / 'plots.toml'
        config.write_text('[plots]\ninclude = ["top_genes", "gene_recurrence"]\n')
        with patch.object(common, 'save_figure', side_effect=lambda fig, prefix, pdf: pdf.savefig(fig)):
            self.run_cli('--no-reports', '--params', str(config))
        root = self.output / 'tooltip_annotations_vase_plots'
        self.assertCountEqual([p.name for p in root.rglob('*_legend.txt')],
                              ['top_genes_legend.txt', 'gene_recurrence_legend.txt'])
        book = (root / 'tooltip_annotations_vase_visualisations.pdf').read_bytes()
        self.assertEqual(len(re.findall(rb'/Type /Page\b', book)), 2)

    def test_workflow_is_generated_once_across_workbooks(self):
        with patch('vase_ui.plots.workflow.write_workflow_pdf') as workflow, \
             patch.object(report, 'generate_plots') as plots, \
             patch.object(report.loader, 'load_report') as load:
            report.main([
                '--input', 'one.xlsx,two.xlsx', '--ped', 'one.ped,two.ped',
                '--output', str(self.output), '--plots', 'all', '--no-reports',
                '--plot-programmatic-workflow',
            ])
        workflow.assert_called_once_with(self.output / 'vase_workflow.pdf')
        self.assertEqual(load.call_count, 2)
        self.assertEqual(plots.call_count, 2)

    def test_none_runs_only_reports(self):
        self.check_reports_only("--plots", "none")

    def check_reports_only(self, *options):
        with patch.object(report, 'generate_plots', side_effect=AssertionError), \
             patch.object(reference_data, 'load_gene_map', return_value={'TP53': 'P04637'}), \
             patch.object(reference_data, 'load_uniprot_db', return_value={}):
            self.run_cli(*options)
        self.assertCountEqual([p.suffix for p in self.output.iterdir()], ['.xlsx', '.html', '.html', '.tsv'])

    def test_complete_book(self):
        # Save actual PDF pages while avoiding high-resolution rasterisation in this test.
        def page(fig, prefix, pdf):
            pdf.savefig(fig)

        with patch.object(common, 'save_figure', side_effect=page) as save:
            self.run_cli('--plots', 'all', '--no-reports')
        root = self.output / 'tooltip_annotations_vase_plots'
        self.assertEqual(set(self.output.iterdir()), {root})
        self.assertEqual({d.name for d in root.iterdir() if d.is_dir()}, set(charts.CATEGORIES))
        names = {Path(call.args[1]).name for call in save.call_args_list}
        self.assertTrue({'tooltip_annotations_vase_read_depth', 'tooltip_annotations_vase_ideogram',
                         'allele_balance', 'depth_vs_balance', 'sift', 'gnomad_genomes',
                         'annotation_completeness', 'top_genes', 'clin_sig'} <= names)
        book = (root / 'tooltip_annotations_vase_visualisations.pdf').read_bytes()
        self.assertEqual(len(re.findall(rb'/Type /Page\b', book)), len(names))

    def test_carrier_and_annotation_aggregation(self):
        df = pd.DataFrame({
            'chrom': [1, 1, 2], 'pos': [5, 5, 7], 'ref': ['A']*3, 'alts': ['C,G']*3,
            'SYMBOL': ['A', 'B', 'C'], 'INHERITANCE': ['AR', 'AD', 'AD'],
            'FORMAT': ['AD:GT:DP:GQ']*3,
            'P1': ['15,3,5:2|0:27:85']*2 + ['0,4,9:1/2:13:42'],
            'P2': ['20,0,0:0/0:20:99']*3, 'parent': ['10,10:0/1:20:98']*3,
            'SIFT': ['deleterious(0.04)', '0.01', '.'], 'REVEL_score': ['0.3&0.7', '.', '0.9'],
        })
        calls = charts.carrier_calls({'F': df}, ['P1', 'P2'])
        self.assertEqual(len(calls), 2)
        first, second = calls.values()
        self.assertEqual(first.balance, .25)
        self.assertEqual(first.quality, 85)
        self.assertEqual(first.genes, {'A', 'B'})
        self.assertEqual(first.models, {'AD', 'AR'})
        self.assertIsNone(second.balance)
        df.index = [0, 0, 1]
        scores = charts.score_table(df)
        self.assertEqual(scores['SIFT'].dropna().tolist(), [.01])
        self.assertEqual(scores['REVEL'].tolist(), [.7, .9])
