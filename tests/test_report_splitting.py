import io
import tempfile
import unittest
from contextlib import redirect_stderr
from pathlib import Path

from vase_ui.reports.splitting import generate_html_chunks, script_json


def body_only(body, *_):
    return body


class ReportSplittingTests(unittest.TestCase):
    def setUp(self):
        folder = tempfile.TemporaryDirectory()
        self.addCleanup(folder.cleanup)
        self.output = Path(folder.name) / "report.html"

    def test_exact_utf8_limit_and_one_byte_over(self):
        sections = [("A", "α"), ("B", "β")]
        paths = generate_html_chunks(sections, self.output, body_only, "Family", max_bytes=4)
        self.assertEqual(paths, [self.output])
        self.assertEqual(self.output.read_bytes(), "αβ".encode("utf-8"))

        paths = generate_html_chunks(sections, self.output, body_only, "Family", max_bytes=3)
        self.assertEqual([p.read_text(encoding="utf-8") for p in paths], ["α", "β"])

    def test_repartitions_when_numbered_filenames_expand_the_file_map(self):
        def render(body, ids, file_map, current, default):
            filenames = ",".join(name for _, name in file_map)
            return f"{current}|{default}|{filenames}|{body}"

        # Two sections fit exactly with provisional filenames. Numbering the
        # files then makes that pair too large, so every map must be rebuilt.
        sections = [(name, name * 50) for name in "ABC"]
        limit = len("report.html|A|report.html,report.html,report.html|") + 100
        paths = generate_html_chunks(sections, self.output, render, "Family", max_bytes=limit)
        self.assertEqual(len(paths), 3)
        filenames = "report_part_001.html,report_part_002.html,report_part_003.html"
        for path, (name, content) in zip(paths, sections):
            self.assertLessEqual(path.stat().st_size, limit)
            self.assertEqual(
                path.read_text(encoding="utf-8"),
                f"{path.name}|{name}|{filenames}|{content}",
            )

    def test_empty_report_writes_one_page_even_when_template_is_oversized(self):
        def render(body, ids, file_map, current, default):
            self.assertEqual((body, ids, file_map, current, default), ("", [], [], "report.html", ""))
            return "empty"

        stderr = io.StringIO()
        with redirect_stderr(stderr):
            paths = generate_html_chunks([], self.output, render, "Per-gene", max_bytes=4)
        self.assertEqual(paths, [self.output])
        self.assertEqual(self.output.read_bytes(), b"empty")
        self.assertEqual(
            stderr.getvalue(),
            "Warning: Per-gene HTML with no report sections is 5 bytes, "
            "exceeding the 4-byte limit and cannot be split further.\n",
        )

    def test_duplicate_section_ids_are_rejected_before_writing(self):
        sections = [("A", "first"), ("A", "second")]
        with self.assertRaisesRegex(ValueError, "Family report section IDs must be unique"):
            generate_html_chunks(sections, self.output, body_only, "Family")
        self.assertFalse(self.output.exists())

    def test_nonpositive_byte_limits_are_rejected(self):
        for limit in (0, -1):
            with self.subTest(limit=limit):
                with self.assertRaisesRegex(ValueError, "max_bytes must be greater than zero"):
                    generate_html_chunks([], self.output, body_only, "Family", max_bytes=limit)

    def test_script_json_escapes_markup_in_selector_values(self):
        self.assertEqual(script_json(["<A&B>"]), r'["\u003cA\u0026B\u003e"]')
