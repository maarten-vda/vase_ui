import io
import json
import re
import tempfile
import unittest
from contextlib import redirect_stderr
from pathlib import Path

from vase_ui.reports.html import generate_html_report, generate_per_gene_html
from vase_ui.reports.splitting import generate_html_chunks


class GenerateHtmlChunksTests(unittest.TestCase):
    def render(self, sections, all_ids, file_map, current_file, default_section):
        metadata = json.dumps(
            {
                "ids": all_ids,
                "files": file_map,
                "current": current_file,
                "default": default_section,
            },
            separators=(",", ":"),
        )
        return f"{metadata}{sections}"

    def test_splits_sections_and_keeps_global_selector_file_map(self):
        with tempfile.TemporaryDirectory() as temp_dir:
            output_file = Path(temp_dir) / "report.html"
            sections = [(f"family-{index}", "x" * 70) for index in range(5)]

            paths = generate_html_chunks(
                sections,
                output_file,
                self.render,
                "Family",
                max_bytes=450,
            )

            self.assertGreater(len(paths), 1)
            self.assertEqual(
                [path.name for path in paths],
                [f"report_part_{index:03d}.html" for index in range(1, len(paths) + 1)],
            )
            for path in paths:
                html = path.read_text(encoding="utf-8")
                self.assertLessEqual(path.stat().st_size, 450)
                self.assertIn('"ids":["family-0","family-1","family-2","family-3","family-4"]', html)

            assigned_files = {}
            for path in paths:
                html = path.read_text(encoding="utf-8")
                file_map = json.loads(html.split("}", 1)[0] + "}")["files"]
                assigned_files.update(file_map)
            self.assertEqual(set(assigned_files), {section_id for section_id, _ in sections})
            self.assertTrue(all(filename in {path.name for path in paths} for filename in assigned_files.values()))

    def test_keeps_oversized_single_section_and_warns(self):
        with tempfile.TemporaryDirectory() as temp_dir:
            output_file = Path(temp_dir) / "report.html"
            stderr = io.StringIO()
            with redirect_stderr(stderr):
                paths = generate_html_chunks(
                    [("large-family", "x" * 500)],
                    output_file,
                    self.render,
                    "Family",
                    max_bytes=100,
                )

                output_path = Path(temp_dir) / "report.html"
                self.assertEqual(paths, [output_path])
                self.assertGreater(output_path.stat().st_size, 100)
            self.assertIn("large-family", stderr.getvalue())

    def test_report_templates_embed_global_selectors_and_route_targets(self):
        with tempfile.TemporaryDirectory() as temp_dir:
            family_output = Path(temp_dir) / "families.html"
            gene_output = Path(temp_dir) / "genes.html"
            families = [
                (f"family-{index}", f"<div id='family-{index}'>{'x' * 10_000}</div>")
                for index in range(3)
            ]
            genes = [
                (f"GENE{index}", f"<div id='GENE{index}'>{'x' * 10_000}</div>")
                for index in range(3)
            ]

            # Include the shared animation and navigation assets in the
            # budget. Each page must still be small enough to force a split.
            limit = 110_000
            family_paths = generate_html_report(
                families, family_output, gene_output, max_bytes=limit
            )
            gene_paths = generate_per_gene_html(
                genes, gene_output, family_output, max_bytes=limit
            )

            self.assertGreater(len(family_paths), 1)
            self.assertGreater(len(gene_paths), 1)
            for entry, first in [(family_output, family_paths[0]), (gene_output, gene_paths[0])]:
                redirect = entry.read_text(encoding="utf-8")
                self.assertIn(first.name, redirect)
                self.assertIn("location.search + location.hash", redirect)
            expected_families = {section_id for section_id, _ in families}
            expected_genes = {section_id for section_id, _ in genes}

            for paths, map_name, expected_ids, selector_name in (
                (family_paths, "PROBAND_FILE_MAP", expected_families, "PROBAND_TABS"),
                (gene_paths, "GENE_FILE_MAP", expected_genes, "GENE_LIST"),
            ):
                for path in paths:
                    html = path.read_text(encoding="utf-8")
                    self.assertLessEqual(path.stat().st_size, limit)
                    self.assertLess(html.index('<dialog id="vase-loading"'), html.index("<div id="))
                    self.assertIn("prefers-reduced-motion", html)
                    self.assertIn("reportLoader.navigate(targetUrl", html)
                    self.assertIn("await prepareTables(section)", html)
                    self.assertIn("await reportLoader.finish()", html)
                    self.assertNotIn("{{LOADING_SCREEN}}", html)
                    self.assertNotIn("{{REPORT_NAVIGATION}}", html)
                    raw_map = re.search(
                        rf"const {map_name} = new Map\((.*?)\);", html, re.DOTALL
                    ).group(1)
                    self.assertEqual(
                        {section_id for section_id, _ in json.loads(raw_map)},
                        expected_ids,
                    )
                    self.assertIn(
                        f"const {selector_name} = {json.dumps(sorted(expected_ids))};",
                        html,
                    )
                    self.assertIn("targetUrl.searchParams.set(", html)
                    self.assertIn("window.location.href = targetUrl.href;", html)


if __name__ == "__main__":
    unittest.main()
