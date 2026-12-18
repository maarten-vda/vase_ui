"""Split family and gene reports into complete, navigable HTML files."""

from collections.abc import Callable, Sequence
import json
from pathlib import Path
import sys

from ..params import DEFAULTS

MAX_HTML_FILE_SIZE_BYTES = DEFAULTS["reports"]["max_html_file_size_bytes"]


def script_json(value: object) -> str:
    """Encode report metadata for insertion into an HTML script element."""
    return json.dumps(value).replace('<', '\\u003c').replace('>', '\\u003e').replace('&', '\\u0026')


def numbered_html_paths(output_file: str | Path, count: int) -> list[Path]:
    """Keep the original filename for a single page and number split parts from one."""
    output_path = Path(output_file)
    if count == 1:
        return [output_path]
    return [
        output_path.with_name(f"{output_path.stem}_part_{index:03d}{output_path.suffix}")
        for index in range(1, count + 1)
    ]


def generate_html_chunks(
    section_items: Sequence[tuple[str, str]],
    output_file: str | Path,
    render_html: Callable[[str, list[str], list[tuple[str, str]], str, str], str],
    report_kind: str,
    max_bytes: int = MAX_HTML_FILE_SIZE_BYTES,
) -> list[Path]:
    """Write complete sections in order, measuring each rendered page in UTF-8 bytes.

    The renderer receives the page body, all section IDs, the global file map,
    the current filename and the default section ID. A page that cannot be split
    further is written with a warning if it exceeds the limit.
    """
    if max_bytes <= 0:
        raise ValueError("max_bytes must be greater than zero")

    section_ids = [section_id for section_id, _ in section_items]
    if len(section_ids) != len(set(section_ids)):
        raise ValueError(f"{report_kind} report section IDs must be unique")

    output_path = Path(output_file)
    # Estimate the page overhead before the number of parts is known.
    provisional_file_map = [(section_id, output_path.name) for section_id in section_ids]
    longest_default = max(
        section_ids,
        key=lambda section_id: len(script_json(section_id).encode("utf-8")),
        default="",
    )
    empty_page = render_html(
        "",
        section_ids,
        provisional_file_map,
        output_path.name,
        longest_default,
    )
    base_size = len(empty_page.encode("utf-8"))

    chunks = []
    current_chunk = []
    current_size = base_size
    for section_id, section_html in section_items:
        section_size = len(section_html.encode("utf-8"))
        if current_chunk and current_size + section_size > max_bytes:
            chunks.append(current_chunk)
            current_chunk = []
            current_size = base_size
        current_chunk.append((section_id, section_html))
        current_size += section_size

    if current_chunk or not chunks:
        chunks.append(current_chunk)

    # Numbered filenames can enlarge every page through the shared file map.
    while True:
        paths = numbered_html_paths(output_path, len(chunks))
        file_map = [
            (section_id, path.name)
            for path, chunk in zip(paths, chunks, strict=True)
            for section_id, _ in chunk
        ]

        pages = []
        adjusted_chunks = []
        needs_repartition = False
        for path, chunk in zip(paths, chunks, strict=True):
            default_section = chunk[0][0] if chunk else ""
            # Write the same bytes used to enforce the size limit.
            page_bytes = render_html(
                "".join(section_html for _, section_html in chunk),
                section_ids,
                file_map,
                path.name,
                default_section,
            ).encode("utf-8")

            if len(page_bytes) > max_bytes and len(chunk) > 1:
                midpoint = len(chunk) // 2
                adjusted_chunks.extend((chunk[:midpoint], chunk[midpoint:]))
                needs_repartition = True
            else:
                adjusted_chunks.append(chunk)
                pages.append((path, page_bytes, chunk))

        if needs_repartition:
            chunks = adjusted_chunks
            continue

        for path, page_bytes, chunk in pages:
            page_size = len(page_bytes)
            if page_size > max_bytes:
                section_description = (
                    f"containing only section {chunk[0][0]!r}"
                    if chunk
                    else "with no report sections"
                )
                print(
                    f"Warning: {report_kind} HTML {section_description} is {page_size:,} bytes, "
                    f"exceeding the {max_bytes:,}-byte limit and cannot be split further.",
                    file=sys.stderr,
                )
            path.write_bytes(page_bytes)
            print(f"{report_kind} HTML report generated and saved to {path} ({page_size:,} bytes)")

        return paths
