import unittest
from pathlib import Path
from tempfile import TemporaryDirectory

import pandas as pd

from vase_ui.plots.quality_control import plot_read_depths, proband_read_depths


class ReadDepthTests(unittest.TestCase):
    def test_one_depth_per_proband_variant_and_no_reference_or_parent_calls(self):
        df = pd.DataFrame([
            ('1', 1, 'GT:AD:DP', '0/1:5,6:14', '0/0:20,0:20'),
            ('chr1', 1, 'GT:AD:DP', '0/1:5,6:14', '0|0:21,0:21'),
            ('2', 2, 'DP:GT', '32:1|1', '9:1/2'),
            ('X', 3, 'GT:DP', '1:17', '0:15'),
            ('3', 4, 'GT:DP', './.:99', '0|1:0'),
            ('3', 5, 'GT:DP', '0/1:.', '1/1:-7'),
            ('3', 6, 'GT:AD', '0/1:8,7', '0/0:10,0'),
        ], columns=['chrom', 'pos', 'FORMAT', 'P1', 'P2'])
        df = df.assign(ref='A', alts='C,G', parent='0/1:40:40')
        depths, missing = proband_read_depths({'F': df}, ['P1', 'P2'])
        self.assertCountEqual(depths, [14, 32, 9, 17, 0])
        self.assertEqual(missing, 3)

    def test_workbook_and_exports(self):
        path = Path(__file__).resolve().parents[1] / 'test_data' / 'tooltip_annotations_vase.xlsx'
        sheets = pd.read_excel(path, sheet_name=None)
        depths, missing = proband_read_depths(sheets, ['TEST_PROBAND'])
        self.assertEqual(depths, [34, 40])
        self.assertEqual(missing, 0)
        with TemporaryDirectory() as directory:
            prefix = Path(directory) / 'report'
            plot_read_depths([], prefix)
            self.assertFalse(list(Path(directory).iterdir()))
            plot_read_depths(depths, prefix)
            for suffix in ['svg', 'pdf', 'png']:
                self.assertGreater(Path(f'{prefix}_read_depth.{suffix}').stat().st_size, 0)
