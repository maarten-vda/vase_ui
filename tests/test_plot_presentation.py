"""Scientific annotations, print layouts and collated figure legends."""

from pathlib import Path
from tempfile import TemporaryDirectory
import unittest
from unittest.mock import patch
from xml.etree import ElementTree

from matplotlib.backends.backend_pdf import PdfPages
import numpy as np
import pandas as pd

from vase_ui.plots import common, generate_plots
from vase_ui.plots.pathogenicity import score_figures
from vase_ui.plots.quality_control import quality_figures
from vase_ui.plots.variant_characteristics import variant_figures


class PlotPresentationTests(unittest.TestCase):
    def test_equal_balance_lines_and_boundary_values(self):
        figures = {name: fig for _, name, fig in quality_figures([], [0, .5, 1], [(10, .5)] * 2)}
        balance = figures['allele_balance'].axes[0]
        self.assertEqual(balance.get_xlim(), (0, 1))
        self.assertEqual(sum(bar.get_height() for bar in balance.patches), 3)
        self.assertEqual(list(balance.lines[0].get_xdata()), [.5, .5])
        joint = figures['depth_vs_balance']
        self.assertEqual(list(joint.axes[0].lines[0].get_ydata()), [.5, .5])
        np.testing.assert_array_equal(joint.axes[1].get_yticks(), [1, 2])

    def test_transition_transversion_ratio_per_allele_including_undefined_case(self):
        for alts, ratio in [('G,C', '1.00'), ('G', 'undefined'), ('C', '0.00')]:
            with self.subTest(alts=alts):
                rows = pd.DataFrame({'ref': ['A', 'A'], 'alts': alts}, index=[1, 1])
                fig = next(fig for _, name, fig in variant_figures(rows, {}) if name == 'substitutions')
                self.assertIn('Ti/Tv = ' + ratio, fig.texts[1].get_text())

    def test_zero_frequencies_have_separate_bar_including_all_zero_case(self):
        for values, zero_count in [([0, .02], 1), ([0, 0], 2), ([.1, .005], 0)]:
            with self.subTest(values=values):
                scores = pd.DataFrame({'gnomAD genomes': values})
                _, _, figure = next(score_figures(scores, 4, {}))
                positive, zero = figure.axes
                self.assertEqual(zero.patches[0].get_height(), zero_count)
                self.assertEqual(sum(p.get_height() for p in positive.patches), 2 - zero_count)
                self.assertEqual(positive.get_ylim(), zero.get_ylim())
                self.assertEqual(zero.get_xticklabels()[0].get_text(), 'Zero')
                self.assertIn('2 missing', figure.texts[1].get_text())

    def test_print_sizes_panel_labels_vector_text_and_collated_legends(self):
        rows = pd.DataFrame({
            'chrom': '1', 'pos': [1, 2], 'ref': 'A', 'alts': 'G', 'FORMAT': 'GT:DP:GQ:AD',
            'P1': ['0/1:20:90:10,10', '0/1:.:95:12,10'],
        })
        for style, column, width in [('publication', 85, 180), ('thesis', 165, 165)]:
            with self.subTest(style=style), TemporaryDirectory() as folder:
                prefix = Path(folder) / 'result'
                root = Path(folder) / 'result_plots'
                sizes = {}
                captions = []

                def export(fig, path, pdf):
                    sizes[Path(path).name] = 25.4 * fig.get_figwidth()
                    pdf.savefig(fig)
                    if Path(path).parent.name == 'multi_panel':
                        fig.savefig(f'{path}.svg')

                def check_page(fig, *, bbox_inches):
                    self.assertLess(bbox_inches.y0, 0)
                    captions.append(fig.texts[-1].get_text())

                extra = [(common.DISCOVERY, name, common.panel(name, 'Test')[0], f'{name} legend.')
                         for name in ['go_held_out_genes', 'go_validation_curve']]
                with patch.object(PdfPages, 'savefig', side_effect=check_page):
                    generate_plots({'Family': rows}, ['P1'], prefix, 'all', figure_style=style,
                                   extra_figures=extra, export=export)
                self.assertAlmostEqual(sizes['result_read_depth'], column)
                self.assertAlmostEqual(sizes['sequencing_quality'], width)
                self.assertAlmostEqual(sizes['go_validation'], width)
                self.assertEqual(len(captions), len(list(root.rglob('*_legend.txt'))))
                self.assertIn('FORMAT/DP', ' '.join(captions))
                self.assertIn('go_validation_curve legend.', ' '.join(captions).replace('\n', ' '))
                summary = (root / common.QC / 'result_read_depth_legend.txt').read_text()
                self.assertIn('20.0×', summary)
                self.assertIn('excluded (n = 1)', summary)
                svg = ElementTree.parse(root / 'multi_panel' / 'sequencing_quality.svg')
                labels = {el.text for el in svg.findall('.//{*}text')}
                self.assertTrue({'A', 'B', 'C', 'D', 'Allele balance', 'Read depth'} <= labels)
                self.assertFalse(any(t and 'Figure 1.' in t for t in labels))


if __name__ == '__main__':
    unittest.main()
