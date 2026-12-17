import unittest

import pandas as pd

from process_multisample_sheet import dataframe_to_html_table
from vase_ui.reports.tooltips import get_column_tooltip


class ColumnTooltipTests(unittest.TestCase):
    def test_known_column_returns_plain_text(self):
        self.assertEqual(
            get_column_tooltip("Gene"),
            "Gene symbol. See Transcript & Protein Annotations table for UniProt and transcript info.",
        )

    def test_unknown_column_preserves_original_name(self):
        self.assertEqual(get_column_tooltip("gene"), "Placeholder tooltip text for gene.")

    def test_table_escapes_tooltip_text_and_column_names(self):
        table = dataframe_to_html_table(pd.DataFrame({"qual": [350], 'A & "B"': [1]}))

        self.assertEqual(table.count('role="tooltip"'), 2)
        self.assertIn("Check Allelic Depth if QUAL &lt; 350.", table)
        self.assertIn('aria-label="Tooltip for A &amp; &quot;B&quot;"', table)
        self.assertIn("Placeholder tooltip text for A &amp; &quot;B&quot;.", table)
