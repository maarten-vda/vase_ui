import unittest

import numpy as np
import pandas as pd
from matplotlib.backends.backend_agg import FigureCanvasAgg

from vase_ui.plots.pathogenicity import correlation, score_figures, score_table
from vase_ui.plots.variant_characteristics import variant_figures, variant_types


class VariantPlotTests(unittest.TestCase):
    def test_multiallelic_sites_count_each_alt_and_keep_signed_lengths(self):
        variants = pd.DataFrame({"ref": ["a", "ACG"], "alts": ["g, C,ATT,<DEL>", "A,ACT"]})
        types, substitutions, lengths = variant_types(variants)
        self.assertEqual(types, {"SNV": 2, "Insertion": 1, "Deletion": 1, "Other": 2})
        self.assertEqual(substitutions, {"Transition": 1, "Transversion": 1})
        self.assertEqual(lengths, [2, -2])

    def test_distinct_variants_per_label_across_transcripts(self):
        rows = pd.DataFrame(
            {
                "ref": ["A", "A", "C"],
                "alts": ["C,G", "C,G", "A"],
                "Consequence": ["missense&splice", "missense", "splice"],
                "CLIN_SIG": ["benign", "benign", "."],
            },
            index=[0, 0, 1],
        )
        completeness = {}
        figures = {name: fig for _, name, fig in variant_figures(rows, completeness)}
        self.assertEqual(
            list(figures),
            ["variant_type", "substitutions", "indel_length", "consequence", "clin_sig"],
        )
        self.assertIsNone(figures["indel_length"])
        self.assertEqual(figures["variant_type"].texts[1].get_text(), "3 alternate alleles")
        axes = figures["consequence"].axes[0]
        self.assertEqual(
            [label.get_text() for label in axes.get_yticklabels()], ["splice", "missense"]
        )
        self.assertEqual([bar.get_width() for bar in axes.patches], [2, 1])
        self.assertEqual(
            completeness, {"Molecular consequence": 100, "ClinVar clinical significance": 50}
        )

    def test_clinvar_normalises_before_counting_and_keeps_long_labels_distinct(self):
        prefix = "conflicting classifications of "
        rows = pd.DataFrame(
            {
                "ref": "A", "alts": "C",
                "CLIN_SIG": [
                    " Likely_Pathogenic & likely   pathogenic ", "LIKELY PATHOGENIC",
                    "likely_pathogenic|Pathogenic / Likely_pathogenic",
                    "pathogenic%2Flikely_pathogenic",
                    prefix + "pathogenicity", prefix + "pathogenicity for drug response", ".",
                ],
            },
            index=[0, 0, 1, 1, 2, 3, 4],
        )
        completeness = {}
        fig = next(fig for _, name, fig in variant_figures(rows, completeness) if name == "clin_sig")
        FigureCanvasAgg(fig).draw()
        ax = fig.axes[0]
        counts = {
            label.get_text().replace("\n", " "): bar.get_width()
            for label, bar in zip(ax.get_yticklabels(), ax.patches, strict=True)
        }
        self.assertEqual(len(ax.patches), 4)
        self.assertEqual(counts, {
            "likely pathogenic": 2, "pathogenic/likely pathogenic": 1,
            prefix + "pathogenicity": 1, prefix + "pathogenicity for drug response": 1,
        })
        self.assertEqual(completeness["ClinVar clinical significance"], 80)

    def test_predictor_reductions_and_spliceai_delta_scores(self):
        rows = pd.DataFrame(
            {
                "CADD_phred": ["12&31", 18, "."],
                "ESM1b_score": ["-3|-1", -7, "inf"],
                "oe_lof_upper": [0.7, 0.4, 0.8],
                "SpliceAI": ["A|GENE|0.1|0|0|0|52,C|GENE|0|0.9|0|0|-40", None, "."],
                "gnomADe_AF": [0, -0.1, 1.1],
            },
            index=[0, 0, 1],
        )
        expected = pd.DataFrame({
            "CADD PHRED": [31, np.nan],
            "SpliceAI": [0.9, np.nan],
            "ESM1b": [-7, np.nan],
            "LOEUF": [0.4, 0.8],
            "gnomAD exomes": [0, np.nan],
        })
        pd.testing.assert_frame_equal(score_table(rows), expected)

    def test_correlation_requires_three_shared_values_and_excludes_quality_and_frequency(self):
        scores = pd.DataFrame({
            "SIFT": [0.3, 0.2, 0.1, 1.0],
            "REVEL": [0.1, 0.2, 0.8, np.nan],
            "pLI": [1, 1, 1, 1],
            "QUAL": [42, 20, 31, 40],
            "gnomAD genomes": [0.2, 0.3, 0.1, 0.5],
        })
        self.assertIsNone(correlation(scores.iloc[1:]))
        fig = correlation(scores)
        FigureCanvasAgg(fig).draw()
        axes = fig.axes[0]
        self.assertEqual([label.get_text() for label in axes.get_xticklabels()], ["SIFT", "REVEL"])
        np.testing.assert_allclose(axes.images[0].get_array(), [[1, -1], [-1, 1]])

    def test_score_figures_preserve_order_and_count_missing_frequencies_as_zero(self):
        scores = pd.DataFrame(
            {"VARITY-R": [0.3, np.nan], "QUAL": [20, 30], "gnomAD exomes": [0, 0.01]}
        )
        completeness = {}
        figures = list(score_figures(scores, 4, completeness))
        self.assertEqual(
            [(folder, name) for folder, name, _ in figures],
            [
                ("pathogenicity", "varity_r"),
                ("quality_control", "qual"),
                ("population_frequency", "gnomad_exomes"),
                ("pathogenicity", "predictor_correlation"),
            ],
        )
        self.assertEqual(completeness, {"VARITY-R": 25, "QUAL": 50, "gnomAD exomes": 50})
        self.assertIsNone(figures[-1][2])
        frequency = figures[2][2]
        self.assertEqual(frequency.axes[0].get_xscale(), "log")
        self.assertEqual(sum(bar.get_height() for bar in frequency.axes[0].patches), 1)
        self.assertEqual(
            frequency.texts[1].get_text(),
            "4 variants   ·   3 with AF = 0 (including 2 missing)",
        )

    def test_all_missing_frequency_field_counts_each_site_once(self):
        rows = pd.DataFrame({"gnomADg_AF": [".", None, ""]}, index=[0, 0, 1])
        completeness = {}
        _, name, figure = next(score_figures(score_table(rows), 2, completeness))
        self.assertEqual(name, "gnomad_genomes")
        self.assertEqual(figure.axes[1].patches[0].get_height(), 2)
        self.assertEqual(completeness, {"gnomAD genomes": 0})
