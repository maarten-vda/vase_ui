import unittest
from pathlib import Path
from tempfile import TemporaryDirectory
from unittest.mock import Mock, call

import matplotlib as mpl
import numpy as np
import pandas as pd

from vase_ui.plots import common, generate_plots
from vase_ui.plots.cohort import additional_figures, carrier_figures
from vase_ui.plots.ideogram import draw_ideogram, load_centromeres, variant_density
from vase_ui.plots.quality_control import carrier_calls, carrier_depths


class PlotCollectionTests(unittest.TestCase):
    def test_export_formats_and_book_resolution(self):
        figure, book = Mock(), Mock()
        common.save_figure(figure, Path('example'), book)
        book.savefig.assert_called_once_with(figure, dpi=600)
        self.assertEqual(
            figure.savefig.call_args_list,
            [call(f'example.{ext}', dpi=600) for ext in ('svg', 'pdf', 'png')],
        )

    def test_full_collection_page_order_and_style(self):
        data = Path(__file__).resolve().parents[1] / 'test_data'
        sheets = pd.read_excel(data / 'tooltip_annotations_vase.xlsx', sheet_name=None)
        original = sheets['FAM001'].copy()
        pages = []

        def record_page(figure, prefix, pdf):
            self.assertIsNotNone(pdf)
            self.assertEqual(mpl.rcParams['font.family'], ['DejaVu Sans'])
            self.assertEqual(mpl.rcParams['svg.fonttype'], 'none')
            self.assertEqual(mpl.rcParams['pdf.fonttype'], 42)
            pages.append(Path(prefix).relative_to(root).as_posix())

        with TemporaryDirectory() as folder, mpl.rc_context({'font.family': 'serif'}):
            prefix = Path(folder) / 'sample'
            root = Path(folder) / 'sample_plots'
            generate_plots(sheets, ['TEST_PROBAND'], prefix, 'all', export=record_page)
            self.assertEqual(mpl.rcParams['font.family'], ['serif'])
        pd.testing.assert_frame_equal(sheets['FAM001'], original)
        self.assertEqual(pages, [
            'variant_characteristics/sample_ideogram',
            'quality_control/sample_read_depth',
            'quality_control/genotype_quality',
            'quality_control/allele_balance',
            'quality_control/depth_vs_balance',
            'variant_characteristics/zygosity',
            'cohort_statistics/variants_per_proband',
            'cohort_statistics/recurrence',
            'cohort_statistics/top_genes',
            'cohort_statistics/inheritance_by_proband',
            'variant_characteristics/variant_type',
            'variant_characteristics/substitutions',
            'variant_characteristics/consequence',
            'variant_characteristics/impact',
            'variant_characteristics/inheritance',
            'variant_characteristics/clin_sig',
            'pathogenicity/cadd_phred',
            'pathogenicity/alphamissense',
            'pathogenicity/spliceai',
            'pathogenicity/esm1b',
            'pathogenicity/varity_r',
            'pathogenicity/sift',
            'pathogenicity/polyphen',
            'quality_control/qual',
            'population_frequency/gnomad_exomes',
            'population_frequency/gnomad_genomes',
            'cohort_statistics/annotation_completeness',
        ])

    def test_burden_recurrence_and_rankings_use_distinct_carrier_pairs(self):
        rows = pd.DataFrame({
            'chrom': ['1', 'chr1', '1'], 'pos': [10, 10, 20], 'ref': 'A', 'alts': 'G',
            'SYMBOL': ['A', 'B', 'A'], 'INHERITANCE': ['AD', 'AR', 'AD'],
            'FORMAT': 'GT:DP', 'P1': ['0/1:20', '0/1:20', '1/1:.'],
            'P2': ['1|0:35', '1|0:35', '0/0:9'], 'P3': '0/0:30', 'parent': '0/1:10',
        })
        frames = common.plot_frames({'F1': rows})
        probands = ['P1', 'P2', 'P3', 'not_in_workbook']
        calls = carrier_calls(frames, probands)
        self.assertEqual(carrier_depths(calls), ([20, 35], 1))
        figures = {name: fig for _, name, fig in carrier_figures(frames, calls, probands)}
        burden = figures['variants_per_proband'].axes[0]
        self.assertEqual([bar.get_height() for bar in burden.patches], [1, 1, 1])
        self.assertEqual(burden.get_yscale(), 'linear')
        recurrence = figures['recurrence'].axes[0]
        self.assertEqual([bar.get_height() for bar in recurrence.patches], [1, 1])
        self.assertEqual(recurrence.get_yscale(), 'log')
        self.assertEqual(recurrence.get_xscale(), 'linear')
        self.assertLess(recurrence.get_ylim()[0], 1)
        self.assertIn(1, recurrence.get_yticks())
        genes = figures['top_genes'].axes[0]
        self.assertEqual([bar.get_width() for bar in genes.patches], [2, 2])
        stack = figures['inheritance_by_proband'].axes[0]
        self.assertEqual(sum(bar.get_height() for bar in stack.patches), 3)
        self.assertIn('Multiple models', stack.get_legend_handles_labels()[1])

    def test_log_recurrence_preserves_empty_bins_and_singletons(self):
        rows = pd.DataFrame({
            'chrom': '1', 'pos': range(101), 'ref': 'A', 'alts': 'G', 'FORMAT': 'GT',
            'P1': '0/1', 'P2': ['0/0'] * 100 + ['0/1'], 'P3': ['0/0'] * 100 + ['0/1'],
        })
        frames = {'F1': rows}
        probands = ['P1', 'P2', 'P3']
        calls = carrier_calls(frames, probands)
        figures = {name: fig for _, name, fig in carrier_figures(frames, calls, probands)}
        axis = figures['recurrence'].axes[0]
        self.assertEqual([bar.get_height() for bar in axis.patches], [100, 0, 1])
        self.assertEqual(axis.get_yscale(), 'log')
        lower, upper = axis.get_ylim()
        self.assertTrue(0 < lower < 1 and upper > 100)

    def test_density_scale_and_centromere_midpoints(self):
        variants = pd.DataFrame({'chrom': [1, 1, 'MT'], 'pos': [1, 1_000_000, 5]})
        bins, _ = variant_density(variants)
        centromeres = load_centromeres()
        fig = draw_ideogram(bins, centromeres)
        axis = fig.axes[-1]
        self.assertIn('3 unique variants', fig.texts[1].get_text())
        self.assertIn('1 MT (count only)', fig.texts[1].get_text())
        self.assertEqual(len(axis.collections), 24)
        self.assertTrue(all(mesh.norm.gamma == .5 and mesh.norm.vmax == 2 for mesh in axis.collections))
        triangles = [line for line in axis.lines if line.get_marker() == 'v']
        self.assertEqual(len(triangles), 24)
        np.testing.assert_allclose(
            [line.get_xdata()[0] for line in triangles],
            [sum(centromeres[chrom]) / 2_000_000 for chrom in bins if chrom != 'MT'],
        )

    def test_completeness_counts_distinct_variants_across_sheets(self):
        rows = pd.DataFrame({
            'chrom': ['1', 'chr1', '1'], 'pos': [10, 10, 20], 'ref': 'A', 'alts': 'G',
            'Consequence': ['missense', 'missense&splice', 'splice'],
            'CADD_PHRED': [10, 20, None],
        })
        frames = common.plot_frames({'F1': rows.iloc[:1], 'F2': rows.iloc[1:]})
        figures = {name: fig for _, name, fig in additional_figures(frames, {}, [])}
        axis = figures['annotation_completeness'].axes[0]
        coverage = {label.get_text(): bar.get_width()
                    for label, bar in zip(axis.get_yticklabels(), axis.patches)}
        self.assertEqual(coverage, {'Molecular consequence': 100, 'CADD PHRED': 50})

    def test_empty_input_and_calls_without_depth_do_not_create_spurious_plots(self):
        rows = pd.DataFrame({
            'chrom': ['1'], 'pos': [10], 'ref': 'A', 'alts': 'G',
            'FORMAT': 'GT:DP', 'P1': '0/1:.',
        })
        export = Mock()
        with TemporaryDirectory() as folder:
            prefix = Path(folder) / 'sample'
            generate_plots({'F': rows.iloc[:0]}, ['P1'], prefix, 'all', export=export)
            export.assert_not_called()
            self.assertFalse(list(Path(folder).iterdir()))
            generate_plots({'F': rows}, ['P1'], prefix, 'all', export=export,
                           plot_params={'include': ['ideogram', 'read_depth'], 'ideogram_bin_bp': 1000000})
            export.assert_called_once()
            self.assertEqual(Path(export.call_args.args[1]).name, 'sample_ideogram')
