import re
import unittest
from pathlib import Path
from tempfile import TemporaryDirectory

import pandas as pd

from vase_ui.reports.html import (
    dataframe_to_html_table,
    generate_gene_sections,
    generate_html_report,
    generate_html_table_section,
    generate_per_gene_html,
)


def stat_values(section):
    return re.findall(r'<span class="stat-number">(.*?)</span>', section)


class ReportHtmlTests(unittest.TestCase):
    def test_database_links_and_display_markup(self):
        frame = pd.DataFrame({
            "Gene": ["A & B", ""],
            "gnomAD_ID": [" 17-1-C-T/A ", None],
            "gnomAD exomes AF": [0.02, 0.1],
            "UniProt": ["P+123", None],
            "merged_proband_columns": ["<b>P1</b><br>Heterozygous", None],
        })
        table = dataframe_to_html_table(frame)
        self.assertIn('search=A+%26+B"', table)
        self.assertIn(">A &amp; B</a>", table)
        self.assertEqual(table.count("variant/17-1-C-T%2FA?dataset=gnomad_r4"), 2)
        self.assertIn('<td>0.1</td>', table)
        self.assertIn('https://www.uniprot.org/uniprotkb/P%2B123"', table)
        self.assertEqual(table.count('target="_blank" rel="noopener noreferrer"'), 4)
        self.assertIn("<td><b>P1</b><br>Heterozygous</td>", table)

    def test_family_tables_keep_matching_rows_and_filter_indices(self):
        frame = pd.DataFrame({
            "HGVS coding": ["c.30C>T", "c.10A>G"],
            "Gene": ["X", "Y"],
            "filter": ["PASS", "LowQual"],
            "qual": [500, 200],
            "FORMAT": ["GT:DP", "DP:GT"],
        }, index=[7, 2])
        section = generate_html_table_section(frame, "001")
        self.assertIn("Variant Statistics for family ID 001", section)
        self.assertEqual(stat_values(section), ["2", "1", "1"])
        tables = re.findall(r'<table id="001-(.*?)_table">(.*?)</table>', section, re.S)
        self.assertEqual([key for key, _ in tables], [
            "core", "inheritance", "vep", "other_predictors", "gene", "freq", "clinical", "remaining",
        ])
        for key, table in tables:
            with self.subTest(table=key):
                self.assertIn(f'id="001-{key}_section"', section)
                self.assertEqual(re.findall(r"<tr><td>(.*?)</td>", table), ["c.30C>T", "c.10A>G"])
                count = table.count("<th>")
                self.assertEqual(table.count('role="tooltip"'), count)
                self.assertEqual(table.count("<td>"), 2 * count)
                for index in range(count):
                    self.assertIn(f'onclick="toggleFilter(this, {index})"', table)

    def test_gene_sections_keep_occurrences_and_match_statistics_by_gene(self):
        variants = pd.DataFrame({
            "Gene": ["Z", "A", None, "Z", ""],
            "HGVS coding": ["c.20A>T", "c.1C>G", "-", "c.12G>A", "-"],
            "filter": ["PASS", "PASS", "PASS", "fail", "PASS"],
            "undiagnosed_variant": [True, False, False, True, False],
        }, index=[4, 2, 2, 4, 9])
        stats = pd.DataFrame({
            "Gene": ["A", "Z"], "n_recurrent": [0, 1],
            "f_enrichment": ["N/A", 0], "p_enrichment": ["N/A", 0.6],
            "c_enrichment": ["N/A", 0.9],
        }, index=[6, 5])
        original = variants.copy()
        sections = generate_gene_sections(variants, stats, stats.iloc[1:])
        self.assertEqual([gene for gene, _ in sections], ["Z", "A"])
        z, a = (body for _, body in sections)
        self.assertEqual(stat_values(z), ["2", "1", "1", "1", "1", "0.5"])
        self.assertEqual(stat_values(a), ["1", "1", "0", "0", "0", "No data"])
        self.assertEqual(z.count('class="header-label">undiagnosed_variant</span>'), 8)
        self.assertLess(z.index("c.20A>T"), z.index("c.12G>A"))
        self.assertNotIn("c.1C>G", z)
        sections = generate_gene_sections(variants, stats)
        self.assertEqual(stat_values(sections[0][1])[4], "No data")
        pd.testing.assert_frame_equal(variants, original)

    def test_empty_families_and_missing_gene_names(self):
        for frame in (None, pd.DataFrame()):
            self.assertEqual(
                generate_html_table_section(frame, "F2"),
                "<div id=F2 class='content-wrapper active'><p>No variants identified in family F2</p></div>",
            )
        for frame in (pd.DataFrame(), pd.DataFrame({"Gene": ["", None]})):
            self.assertEqual(generate_gene_sections(frame, pd.DataFrame()), [])

    def test_family_order_gene_sorting_and_relative_navigation(self):
        items = [("Z", "<p>first</p>"), ("A", "<p>second</p>")]
        with TemporaryDirectory() as folder:
            family = Path(folder) / "sample_report.html"
            gene = Path(folder) / "sample_per_gene.html"
            self.assertEqual(generate_html_report(items, family, gene), [family])
            self.assertEqual(generate_per_gene_html(items, gene, family), [gene])
            family_page = family.read_text(encoding="utf-8")
            gene_page = gene.read_text(encoding="utf-8")
        self.assertIn('const PROBAND_TABS = ["Z", "A"];', family_page)
        self.assertIn('const DEFAULT_PROBAND = "Z";', family_page)
        self.assertIn("<p>first</p><p>second</p>", family_page)
        self.assertIn('const GENE_LIST = ["A", "Z"];', gene_page)
        self.assertIn('const DEFAULT_GENE = "A";', gene_page)
        self.assertIn("<p>second</p><p>first</p>", gene_page)
        for page, destination in ((family_page, gene), (gene_page, family)):
            self.assertIn(f'href="{destination.name}" class="stationary-button"', page)
            self.assertNotRegex(page, r"\{\{[A-Z_]+\}\}")
