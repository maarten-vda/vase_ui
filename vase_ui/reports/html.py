"""Render family and per-gene reports using the bundled HTML templates."""

from collections.abc import Sequence
from html import escape
from pathlib import Path
from urllib.parse import quote, quote_plus

import pandas as pd

from ..go_validation import mean_go_score
from ..reference_data import DATA_DIR
from .splitting import MAX_HTML_FILE_SIZE_BYTES, generate_html_chunks, script_json
from .tables import create_annotation_tables
from .tooltips import get_column_tooltip


_IDENTIFIERS = ("HGVS coding", "HGVS protein", "Gene")
_GNOMAD_COLUMNS = {"gnomADe_AF", "gnomAD exomes AF", "gnomAD_exomes_AF", "gnomAD_ID"}


def _column_header(index: int, column: object) -> str:
    name = str(column)
    tooltip = escape(get_column_tooltip(name))
    label = escape(name)
    return (
        '<th>'
        '<div class="header-cell">'
        f'<span class="header-label">{label}</span>'
        '<span class="header-tooltip-wrap">'
        f'<button type="button" class="header-tooltip" aria-label="Tooltip for {label}">?</button>'
        f'<span class="header-tooltip-panel" role="tooltip">{tooltip}</span>'
        '</span>'
        f'<button type="button" class="filter-btn" onclick="toggleFilter(this, {index})" '
        f'aria-label="Open filters for {label}">▾</button>'
        '</div>'
        '</th>\n'
    )


def _cell(column: object, value: object, gnomad_id: str) -> str:
    text = "" if pd.isna(value) else str(value)
    if column == "Gene" and text:
        url = (
            "https://www.omim.org/search?index=entry&limit=10&sort=score+desc%2C+prefix_sort+desc"
            f"&search={quote_plus(text)}"
        )
    elif column in _GNOMAD_COLUMNS and text and gnomad_id:
        variant = quote(gnomad_id, safe="")
        url = f"https://gnomad.broadinstitute.org/variant/{variant}?dataset=gnomad_r4"
    elif column == "UniProt" and text:
        url = f"https://www.uniprot.org/uniprotkb/{quote_plus(text)}"
    else:
        # The current annotation and sample formatters already supply <br> and <b> tags.
        return f"<td>{text}</td>"
    return f'<td><a href="{url}" target="_blank" rel="noopener noreferrer">{escape(text)}</a></td>'


def dataframe_to_html_table(df: pd.DataFrame) -> str:
    """Render the header controls and rows expected by both interactive templates."""
    if df.empty:
        return "<tr><td colspan='100%'>No data available</td></tr>"

    headers = "".join(_column_header(i, col) for i, col in enumerate(df.columns))
    rows = []
    for _, row in df.iterrows():
        variant = row.get("gnomAD_ID", "")
        gnomad_id = "" if pd.isna(variant) else str(variant).strip()
        cells = "".join(_cell(col, value, gnomad_id) for col, value in zip(df.columns, row))
        rows.append(f"<tr>{cells}</tr>")

    body = "\n".join(rows)
    return f"<thead><tr>{headers}</tr></thead><tbody>\n{body}</tbody>"


def _mean_go_enrichment(stats: pd.DataFrame) -> float | str:
    """The HTML header averages all three scores, including recorded zeroes."""
    if "mean_go_enrichment" in stats:
        value = stats["mean_go_enrichment"].iloc[0]
        return "No data" if pd.isna(value) or value in ("", "N/A") else round(float(value), 2)
    mean = mean_go_score(*(stats[f"{aspect}_enrichment"].iloc[0] for aspect in "fpc"))
    return "No data" if mean is None else round(mean, 2)


def generate_per_view_header(
    sheet_name: str,
    variant_count: str,
    pass_count: str,
    fail_count: str,
    per_gene_df_line: pd.DataFrame | None,
    per_gene_undiag_df_line: pd.DataFrame | None,
) -> str:
    """Open the selected section and display its existing family or gene statistics."""
    if per_gene_df_line is not None:
        n_recurrent = per_gene_df_line["n_recurrent"].iloc[0]
        if per_gene_undiag_df_line is None:
            n_recurrent_undiagnosed = "No data"
        elif per_gene_undiag_df_line.empty:
            n_recurrent_undiagnosed = 0
        else:
            n_recurrent_undiagnosed = per_gene_undiag_df_line["n_recurrent"].iloc[0]
        mean_go_enrichment = _mean_go_enrichment(per_gene_df_line)
        mango = ""
        if "mean_go_enrichment_norm" in per_gene_df_line:
            value = per_gene_df_line["mean_go_enrichment_norm"].iloc[0]
            label = "No data" if pd.isna(value) else f"{value:.3f}"
            seed = per_gene_df_line.iloc[0].get("mango_is_seed")
            if pd.notna(seed) and seed:
                label += " (seed)"
            mango = f"""<div class="grid-item" title="Weighted mean ranked across the GO background. Seeds were used for training.">
            <span class="stat-number">{label}</span><span class="stat-label">MANGO percentile</span>
            </div>"""
        humap = ""
        if "humap_score_norm" in per_gene_df_line:
            row = per_gene_df_line.iloc[0]
            label = "No data"
            if pd.notna(row.humap_score_norm):
                label = f"{row.humap_score_norm:.3f}" + (" (seed)" if row.humap_is_seed else "")
            humap = f'''<div class="grid-item" title="Network percentile from 0 to 1. Seeds were used for training.">
            <span class="stat-number">{label}</span><span class="stat-label">hu.MAP RWR percentile</span>
            </div>'''

        return f"""<div id={sheet_name} class="content-wrapper">
        <!-- Statistics Section -->
        <section class="stats-grid">
        <div class="grid-item merged-header">
        Variant Statistics for gene {sheet_name}
        </div>
        <div class="grid-item">
        <span class="stat-number">{variant_count}</span>
        <span class="stat-label">Total Variants</span>
        </div>
        <div class="grid-item">
        <span class="stat-number">{pass_count}</span>
        <span class="stat-label">PASS Variants</span>
        </div>
        <div class="grid-item">
        <span class="stat-number">{fail_count}</span>
        <span class="stat-label">FAIL Variants</span>
        </div>
        <div class="grid-item">
        <span class="stat-number">{n_recurrent}</span>
        <span class="stat-label">Recurrent Alleles</span>
        </div>
        <div class="grid-item">
        <span class="stat-number">{n_recurrent_undiagnosed}</span>
        <span class="stat-label">Recurrent Alleles in Undiagnosed Families</span>
        </div>
        <div class="grid-item">
        <span class="stat-number">{mean_go_enrichment}</span>
        <span class="stat-label">Mean GO Enrichment Score</span>
        </div>
        {mango}
        {humap}
    </section>"""

    return f"""<div id={sheet_name} class="content-wrapper">
                <!-- Statistics Section -->
                <section class="stats">
                    <div class="stat-item">
                        <h2 style="font-size: 1.5em; color: white;">Variant Statistics for family ID {sheet_name}</h2>
                    </div>
                    <div class="stat-item">
                        <span class="stat-number">{variant_count}</span>
                        <span class="stat-label">Total Variants</span>
                    </div>
                    <div class="stat-item">
                        <span class="stat-number">{pass_count}</span>
                        <span class="stat-label">PASS Variants</span>
                    </div>
                    <div class="stat-item">
                        <span class="stat-number">{fail_count}</span>
                        <span class="stat-label">FAIL Variants</span>
                    </div>
                </section>"""


# Keys match the navigation targets and table IDs in both templates.
_TABLE_SECTIONS = (
    (
        "core", "Core Information Table", "Core Variant Information",
        "Essential information for variant evaluation including location, gene mapping, impact "
        "assessment, allele frequency, and quality metrics.",
    ),
    (
        "inheritance", "Inheritance and Genotype Table", "Inheritance & Genotype Analysis",
        "Inheritance patterns, allele counts, trio genotypes, and quality scores for "
        "family-based analysis.",
    ),
    (
        "vep", "VEP Scores Table", "VEP Prediction Scores",
        "Comprehensive pathogenicity predictions from multiple algorithms including SIFT, "
        "PolyPhen, CADD, and conservation scores.",
    ),
    (
        "other_predictors", "Other Predictors Table", "Other Predictors",
        "Scores from other in silico predictors like pLI and SpliceAI.",
    ),
    (
        "gene", "Gene and Protein Information", "Transcript & Protein Annotations",
        "Detailed gene and protein information including transcript IDs, exon positions, and "
        "functional annotations.",
    ),
    (
        "freq", "Detailed Allele Frequencies", "Population Allele Frequencies",
        "Comprehensive allele frequency data across different populations and databases "
        "(gnomAD, 1000 Genomes).",
    ),
    (
        "clinical", "Clinical Table", "Clinical Information",
        "Comprehensive clinical significance data including G2P annotations and disease "
        "associations.",
    ),
    (
        "remaining", "Remaining Annotations", "Additional Annotations",
        "Supplementary annotations and metadata not covered in the primary analysis sections.",
    ),
)


def generate_variant_report_html(
    variant_count: str,
    pass_count: str,
    fail_count: str,
    core_table: pd.DataFrame,
    inheritance_table: pd.DataFrame,
    vep_table: pd.DataFrame,
    other_predictors_table: pd.DataFrame,
    gene_table: pd.DataFrame,
    freq_table: pd.DataFrame,
    clinical_table: pd.DataFrame,
    remaining_table: pd.DataFrame,
    sheet_name: str,
    per_gene_df_line: pd.DataFrame | None = None,
    per_gene_undiag_df_line: pd.DataFrame | None = None,
) -> str:
    """Render the eight aligned tables in sidebar order for one family or gene."""
    header = generate_per_view_header(
        sheet_name, variant_count, pass_count, fail_count, per_gene_df_line, per_gene_undiag_df_line
    )
    tables = (
        core_table, inheritance_table, vep_table, other_predictors_table,
        gene_table, freq_table, clinical_table, remaining_table,
    )
    sections = []
    for (key, comment, title, description), table in zip(_TABLE_SECTIONS, tables, strict=True):
        css_class = key.replace("_", "-")
        sections.append(f"""                <!-- {comment} -->
                <section class="table-section" id="{sheet_name}-{key}_section">
                    <div class="table-header {css_class}">
                        {title}
                    </div>
                    <div class="table-description">
                        {description}
                    </div>
                    <div class="table-container">
                        <table id="{sheet_name}-{key}_table">
                            {dataframe_to_html_table(table)}
                        </table>
                    </div>
                </section>""")

    content = "\n\n".join(sections)
    return header + f"""
            <!-- Main Content -->
            <div class="content">
{content}
            </div>
        </div>
    """


def _render_section(
    df: pd.DataFrame,
    name: str,
    essential_columns: Sequence[str],
    stats: pd.DataFrame | None = None,
    undiagnosed_stats: pd.DataFrame | None = None,
) -> str:
    """Keep the same row order across the tables used by the interactive filters."""
    tables = create_annotation_tables(df, essential_columns)
    # Overlapping genes share a site in a family. Gene sections retain the
    # distinct family observations for that gene, even at the same site.
    filters = df["filter"]
    site = ["chrom", "pos", "ref", "alts"]
    if stats is None and set(site).issubset(df):
        filters = filters[~df.duplicated(site)]
    passed = (filters == "PASS").sum()
    failed = (filters != "PASS").sum()
    return generate_variant_report_html(
        str(len(filters)), str(passed), str(failed), *tables, name, stats, undiagnosed_stats
    )


def generate_html_table_section(df: pd.DataFrame | None, sheet_name: str) -> str:
    """Render one family, including families with no variants after filtering."""
    if df is None or df.empty:
        return (
            f"<div id={sheet_name} class='content-wrapper active'>"
            f"<p>No variants identified in family {sheet_name}</p></div>"
        )
    return _render_section(df, sheet_name, _IDENTIFIERS)


def generate_per_gene_html_table_section(
    df: pd.DataFrame,
    per_gene_df_line: pd.DataFrame,
    undiagnosed_per_gene_df_line: pd.DataFrame | None,
    gene: str,
) -> str:
    """Include undiagnosed status when available in the per-gene view."""
    return _render_section(
        df, gene, (*_IDENTIFIERS, "undiagnosed_variant"),
        per_gene_df_line, undiagnosed_per_gene_df_line,
    )


def generate_gene_sections(
    variants: pd.DataFrame,
    stats: pd.DataFrame,
    undiagnosed_stats: pd.DataFrame | None = None,
) -> list[tuple[str, str]]:
    """Collect rows for each gene in worksheet order before sorting the final report."""
    if variants.empty or "Gene" not in variants:
        return []

    # Index the existing frames once instead of scanning all rows for every gene.
    groups = variants.groupby("Gene", sort=False, observed=True).indices
    if not groups or all(gene == "" for gene in groups):
        return []
    stats_rows = stats.groupby("Gene", sort=False, observed=True).indices
    if undiagnosed_stats is not None:
        undiagnosed_rows = undiagnosed_stats.groupby("Gene", sort=False, observed=True).indices

    sections = []
    for gene, rows in groups.items():
        if gene == "":
            continue
        subset = None
        if undiagnosed_stats is not None:
            subset = undiagnosed_stats.iloc[undiagnosed_rows.get(gene, [])]
        section = generate_per_gene_html_table_section(
            variants.iloc[rows], stats.iloc[stats_rows.get(gene, [])], subset, gene
        )
        sections.append((gene, section))
    return sections


def _write_report(
    section_items: Sequence[tuple[str, str]],
    output: str | Path,
    other_view: str | Path,
    max_bytes: int,
    *,
    per_gene: bool,
) -> list[Path] | None:
    """Fill the view-specific template with the global selector and each part's sections."""
    if per_gene:
        template_path = DATA_DIR / "per_gene_view_template.html"
        kind = "Per-gene"
        tabs_key, default_key = "{{GENE_LIST}}", "{{DEFAULT_GENE}}"
        file_map_key, other_link_key = "{{GENE_FILE_MAP}}", "{{PER_FAMILY_FPATH}}"
    else:
        template_path = DATA_DIR / "template_multisample.html"
        kind = "Family"
        tabs_key, default_key = "{{PROBAND_TABS}}", "{{DEFAULT_PROBAND}}"
        file_map_key, other_link_key = "{{PROBAND_FILE_MAP}}", "{{PER_GENE_FPATH}}"

    if not template_path.exists():
        print(f"Template file {template_path} not found!")
        return None

    template = template_path.read_text(encoding="utf-8")
    loading_screen = (DATA_DIR / "loading_screen.html").read_text(encoding="utf-8")
    navigation = (DATA_DIR / "report_navigation.js").read_text(encoding="utf-8")
    # Inline all assets before measuring the size of each standalone HTML part.
    template = template.replace("{{LOADING_SCREEN}}", loading_screen.split("<body>")[1].split("</body>")[0])
    template = template.replace("{{REPORT_NAVIGATION}}", navigation)
    other_filename = quote(Path(other_view).name, safe="")
    if per_gene:
        section_items = sorted(section_items, key=lambda section: section[0])

    def render_html(
        body: str,
        section_ids: list[str],
        file_map: list[tuple[str, str]],
        current_file: str,
        default_section: str,
    ) -> str:
        page = template.replace("{{TABLE_SECTION}}", body)
        page = page.replace(tabs_key, script_json(section_ids))
        page = page.replace(default_key, script_json(default_section))
        page = page.replace(file_map_key, script_json(file_map))
        page = page.replace("{{CURRENT_REPORT_FILE}}", script_json(current_file))
        return page.replace(other_link_key, other_filename)

    paths = generate_html_chunks(section_items, output, render_html, kind, max_bytes)
    if len(paths) > 1:
        # The companion report may already have been written. Keep its link valid
        # regardless of which report was split, without retaining both in memory.
        target = quote(paths[0].name, safe="")
        Path(output).write_text(
            '<!doctype html><html lang="en"><meta charset="utf-8"><title>VASE UI</title>'
            f'<script>location.replace({script_json(target)} + location.search + location.hash)</script>'
            f'<a href="{escape(target)}">Open report</a></html>',
            encoding="utf-8",
        )
    return paths


def generate_html_report(
    section_items: Sequence[tuple[str, str]],
    output_file: str | Path,
    per_gene_output: str | Path,
    max_bytes: int = MAX_HTML_FILE_SIZE_BYTES,
) -> list[Path] | None:
    """Write family sections in workbook order."""
    return _write_report(section_items, output_file, per_gene_output, max_bytes, per_gene=False)


def generate_per_gene_html(
    section_items: Sequence[tuple[str, str]],
    output: str | Path,
    per_family_output: str | Path,
    max_bytes: int = MAX_HTML_FILE_SIZE_BYTES,
) -> list[Path] | None:
    """Write per-gene sections and selector entries in alphabetical order."""
    return _write_report(section_items, output, per_family_output, max_bytes, per_gene=True)
