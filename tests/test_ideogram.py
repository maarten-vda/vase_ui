import unittest
from pathlib import Path
from tempfile import TemporaryDirectory
from xml.etree import ElementTree

import numpy as np
import pandas as pd
from PIL import Image

from vase_ui.plots.ideogram import plot_variant_ideogram, variant_density
from vase_ui.reference_data import GRCH38_LENGTHS, load_centromeres


def synthetic_genome():
    """10,000 distinct positions with three hotspots and uniform background per bp."""
    rng = np.random.default_rng(42)
    positions = {(chrom, 1) for chrom in GRCH38_LENGTHS if chrom != 'MT'}
    for chrom, start, size in [('3', 40_000_000, 180), ('11', 85_000_000, 240),
                               ('X', 120_000_000, 120)]:
        for offset in rng.choice(6_000_000, size, replace=False):
            positions.add((chrom, start + int(offset) + 1))
    chroms = [c for c in GRCH38_LENGTHS if c != 'MT']
    lengths = np.array([GRCH38_LENGTHS[c] for c in chroms])
    for chrom in rng.choice(chroms, 10_000 - len(positions), p=lengths / lengths.sum()):
        while True:
            key = (str(chrom), int(rng.integers(1, GRCH38_LENGTHS[chrom] + 1)))
            if key not in positions:
                positions.add(key)
                break
    return pd.DataFrame(sorted(positions), columns=['chrom', 'pos']).assign(ref='A', alts='T')


class IdeogramTests(unittest.TestCase):
    def test_numeric_autosomes_and_x_with_coordinates_only(self):
        df = pd.DataFrame({
            'chrom': [i % 22 + 1 for i in range(20_000)] + ['X'] * 300,
            'pos': range(1, 20_301),
        })
        bins, skipped = variant_density(df)
        self.assertEqual(skipped, 0)
        self.assertEqual(sum(bins[str(i)].sum() for i in range(1, 23)), 20_000)
        self.assertEqual(bins['X'].sum(), 300)

    def test_one_based_edges_aliases_and_duplicate_alleles(self):
        df = pd.DataFrame([
            (1, 1, 'A'), ('chr1', 1, 'A'), ('1.0', 1, 'G'),
            (1.0, 1_000_000, 'T'), ('01', 1_000_001, 'A'),
            ('chrY', 57227415, 'G'), ('chrM', 16569, 'G'),
            ('Y', 57227416, 'T'), ('2', 0, 'G'), ('X', 1.5, 'A'),
            ('GL123', 1, 'A'), ('X', None, 'G'), ('X', np.inf, 'G'),
        ], columns=['chrom', 'pos', 'alts'])
        with self.assertWarnsRegex(UserWarning, 'Skipped 6 ideogram rows') as warning:
            bins, skipped = variant_density(df)
        self.assertIn('unsupported chromosome or contig=1', str(warning.warning))
        self.assertIn('missing or non-integer position=3', str(warning.warning))
        self.assertIn('position outside GRCh38 chromosome bounds=2', str(warning.warning))
        self.assertEqual(skipped, 6)
        self.assertEqual(bins['1'][:2].tolist(), [3, 1])
        self.assertEqual(bins['Y'][-1], 1)
        self.assertEqual(bins['MT'][0], 1)

    def test_genome_wide_hotspots_and_exports(self):
        df = synthetic_genome()
        bins, skipped = variant_density(df)
        self.assertEqual(skipped, 0)
        self.assertEqual(sum(b.sum() for b in bins.values()), 10_000)
        for chrom, start, minimum in [('3', 40, 180), ('11', 85, 240), ('X', 120, 120)]:
            self.assertGreaterEqual(bins[chrom][start:start + 6].sum(), minimum)
            self.assertIn(bins[chrom].argmax(), range(start, start + 6))
        centromeres = load_centromeres()
        self.assertEqual(set(centromeres), set(bins) - {'MT'})
        self.assertEqual(centromeres['1'], (122026459, 124932724))
        with TemporaryDirectory() as folder:
            prefix = Path(folder) / 'cohort'
            result = plot_variant_ideogram(df, prefix)
            self.assertEqual(result, {'plotted': 10_000, 'skipped': 0})
            with Image.open(f'{prefix}_ideogram.png') as png:
                self.assertAlmostEqual(png.info['dpi'][0], 600, delta=.1)
                self.assertGreater(png.width, 4200)
            svg = ElementTree.parse(f'{prefix}_ideogram.svg')
            labels = set(svg.getroot().itertext())
            self.assertTrue((set(bins) - {'MT'}) <= labels)
            self.assertIn('Unique variants per 1 Mb window', labels)
            self.assertTrue(Path(f'{prefix}_ideogram.pdf').read_bytes().startswith(b'%PDF'))
