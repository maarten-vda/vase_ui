import unittest

import numpy as np
import pandas as pd

from vase_ui.plots.quality_control import (
    Carrier, carrier_calls, carrier_depths, quality_figures, variant_quality,
)


def worksheet(rows):
    return pd.DataFrame(rows, columns=["pos", "FORMAT", "child"]).assign(
        chrom="1", ref="A", alts="C,G"
    )


class GenotypePlotTests(unittest.TestCase):
    def test_only_variant_quality_uses_five_point_bins_and_caps_high_scores(self):
        scores = np.array([0, 4.99, 5, 9995, 10_000, 11_234, np.nan, np.inf])
        figure = variant_quality(scores)
        axis = figure.axes[0]
        self.assertEqual(axis.get_xlim(), (0, 10_000))
        bins = axis.patches[0].get_data()
        np.testing.assert_array_equal(bins.edges, np.arange(0, 10_001, 5))
        self.assertEqual(bins.values[:2].tolist(), [2, 1])
        self.assertEqual(bins.values[-1], 3)
        self.assertEqual(bins.values.sum(), 6)
        self.assertIn("1 above 10,000 in final bin", figure.texts[1].get_text())
        self.assertEqual(scores[5], 11_234)
        self.assertIsNone(variant_quality(np.array([np.nan, np.inf])))

        _, name, genotype = next(quality_figures([98, 99], [], []))
        self.assertEqual(name, "genotype_quality")
        self.assertEqual([bar.get_height() for bar in genotype.axes[0].patches], [1, 1])

    def test_duplicate_format_fields_use_last_supplied_sample_field(self):
        rows = worksheet([
            (1, "GT:DP:GT:DP:AD:AD:GQ:GQ", "0/0:5:0|2:12:5,1,2:9,1,3:0:6.5"),
            (2, "GT:GT:DP", "1/1:0/0:20"),
            (3, "GT:DP:GT:DP", "1:7"),
            (4, "GT:DP:GT", "0/1:8:"),
            (5, "GT:DP:DP", "0/1:18:."),
        ])
        calls = carrier_calls({"F": rows}, ["child"])
        self.assertEqual(calls, {
            ("child", ("1", 1, "A", "C,G")): Carrier(
                depth=12, quality=6.5, balance=0.25, zygosity="Heterozygous"
            ),
            ("child", ("1", 3, "A", "C,G")): Carrier(depth=7, zygosity="Haploid alternate"),
            ("child", ("1", 5, "A", "C,G")): Carrier(zygosity="Heterozygous"),
        })

    def test_partial_alt_calls_contribute_depth_without_zygosity_or_balance(self):
        rows = worksheet([
            (1, "GQ:GT:AD:DP", "0:1/.:10,2:0"),
            (2, "GT:DP", ".|2:21"),
            (3, "GT:DP", "0/.:9"),
            (4, "GT:DP", "./.:10"),
            (5, "GT:DP", "0|0:17"),
            (6, "AD:DP", "0/1:22"),
            (7, "GT:DP", "1|2:-5"),
        ])
        sheets = {"F": rows, "no_format": rows.drop(columns="FORMAT").assign(pos=99)}
        detailed = carrier_calls(sheets, ["child"])
        basic = carrier_calls(sheets, ["child"], detailed=False)
        self.assertEqual(list(detailed.values()), [
            Carrier(depth=0, quality=0.0), Carrier(depth=21), Carrier(zygosity="Heterozygous")
        ])
        self.assertEqual(list(basic.values()), [Carrier(depth=0), Carrier(depth=21), Carrier()])
        self.assertEqual(carrier_depths(basic), ([0, 21], 1))
        self.assertEqual(carrier_depths(detailed), carrier_depths(basic))

    def test_balance_needs_depths_for_the_called_ref_and_alt_only(self):
        rows = worksheet([
            (1, "AD:GT", "6,.,2:2|0"),
            (2, "AD:GT", "0,12,0:0/2"),
            (3, "AD:GT", "5,4:0/2"),
            (4, "AD:GT", "5,4,.:0/2"),
            (5, "AD:GT", "5,4,3:1/2"),
        ])
        calls = carrier_calls({"F": rows}, ["child"])
        self.assertEqual([c.balance for c in calls.values()], [0.25, None, None, None, None])
        self.assertTrue(all(c.zygosity == "Heterozygous" for c in calls.values()))

    def test_transcripts_update_each_measure_independently_and_union_labels(self):
        rows = worksheet([
            (1, "GT:DP:GQ:AD", "0/1:20:7:15,5"),
            (1, "GT:DP:GQ:AD", "0|2:.:0:8,1,0"),
            (1, "GT:DP:GQ:AD", "1/1:0:.:0,4"),
            (1, "GT:DP:GQ:AD", "1/.:.:-3:3,2"),
            (1, "GT:DP:GQ:AD", "0/0:40:99:40,0"),
        ]).assign(SYMBOL=["A", "B", "A", "C", "D"], INHERITANCE=["AR", "AD", "AR", ".", "X"])
        sheets = {"first": rows.iloc[:2], "second": rows.iloc[2:]}
        calls = carrier_calls(sheets, ["child"])
        self.assertEqual(list(calls.values()), [
            Carrier(
                depth=0, quality=0.0, balance=0.0, zygosity="Homozygous alternate",
                genes={"A", "B", "C"}, models={"AR", "AD"},
            )
        ])
        self.assertEqual(
            list(carrier_calls(sheets, ["child"], detailed=False).values()), [Carrier(depth=0)]
        )
