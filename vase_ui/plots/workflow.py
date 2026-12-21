"""Render the script overview and four detailed panels without any workbook or pedigree."""

from pathlib import Path

import matplotlib as mpl
from matplotlib.backends.backend_pdf import PdfPages
from matplotlib.figure import Figure
from matplotlib.font_manager import FontProperties
from matplotlib.patches import FancyBboxPatch, Polygon, Rectangle
from matplotlib.textpath import TextToPath

from .common import FIGURE_STYLE, save_figure

W, H = 1020, 1320
INK, MUTED, RULE = "#1d3346", "#354f63", "#baccd7"
NAVY, TEAL, VIOLET, RUST = "#1f5075", "#00696b", "#594791", "#964220"
TINT = {NAVY: "#eaf1f7", TEAL: "#e4f4f1", VIOLET: "#f0edf9", RUST: "#fbeee5"}
MONO = "DejaVu Sans Mono"
FONTS = TextToPath()


def ref(module: str, symbol: str) -> str:
    """Stable anchors for the optional, source-linked documentation view."""
    return f"{module.replace('/', '-')}-{symbol}"


def rect(a, x, y, w, h, fill, edge="none", lw=.7):
    a.add_patch(Rectangle((x, y), w, h, fc=fill, ec=edge, lw=lw))


def text(a, x, y, value, size=8, color=INK, bold=False, mono=False,
         width=None, center=False, link=None):
    font = FontProperties(family=MONO if mono else "DejaVu Sans",
                          weight="bold" if bold else "normal", size=size)
    if width:
        length = FONTS.get_text_width_height_descent(value, font, ismath=False)[0] * 2
        if length > width:
            size *= width / length
            if size < 7.0:
                print(f"Small label ({size:.1f} pt): {value}")
            font.set_size(size)
    obj = a.text(x, y, value, fontproperties=font, va="center",
                 ha="center" if center else "left", color=color)
    if link and a.get_gid():
        obj.set_url("#" + link)


def path(a, points, color=MUTED, arrow=True, dashed=False):
    a.plot(*zip(*points), color=color, lw=1, solid_capstyle="butt", zorder=2,
           ls=(0, (4, 2)) if dashed else "-")
    if arrow:
        (u, v), (x, y) = points[-2:]
        dx = (x > u) - (x < u)
        dy = (y > v) - (y < v)
        triangle = [(x, y), (x - dx*10 + dy*5, y - dy*10 + dx*5),
                   (x - dx*10 - dy*5, y - dy*10 - dx*5)]
        a.add_patch(Polygon(triangle, fc=color, lw=0, zorder=2))


def down(a, x, y, end, color=MUTED):
    path(a, [(x, y), (x, end - 2)], color)


def header(a, key, title, note, color):
    a.set(xlim=(0, W), ylim=(H, 0))
    a.set_axis_off()
    rect(a, 24, 24, 56, 56, color)
    text(a, 52, 52, key, 15, "white", True, center=True)
    text(a, 98, 36, title, 13.2, color, True)
    text(a, 98, 69, note, 8.3, MUTED, width=895,
         link=ref("run_vase_ui.py", "main") if key == "A" else None)


def node(a, x, y, w, h, color, module, function, *lines, jump=None):
    """Draw a processing stage with a source reference and an optional panel marker."""
    rect(a, x, y, w, h, TINT[color])
    rect(a, x, y, 5, h, color)
    fname = module.removeprefix("plots/")
    if fname == "__init__.py":
        fname = module
    target = ref(module, function)
    name = function if function[0].isupper() else function + "()"
    title = fname + "  " + name
    text(a, x + 17, y + 19, title, 8.3, color, True, True,
         w - (80 if jump else 30), link=target)
    if jump:
        rect(a, x + w - 48, y + 7, 39, 30, color)
        text(a, x + w - 28, y + 22, jump, 8.2, "white", True, center=True, link=jump)
    if lines:
        gap = min(22, (h - 40) / len(lines))
        for i, s in enumerate(lines):
            text(a, x + 17, y + 33 + gap * (i + .5), s, width=w - 29)


def band(a, x, y, w, title, color=INK, height=40):
    rect(a, x, y, w, height, color)
    text(a, x + w/2, y + height/2, title, 8.3, "white", True, True, w-22, True)


def fork(a, y1, y2, left=260, right=760, color=MUTED, join=False):
    mid = (y1+y2)/2
    if join:
        path(a, [(left, y1), (left, mid), (right, mid), (right, y1)], color, False)
        down(a, 510, mid, y2, color)
    else:
        path(a, [(510, y1), (510, mid)], color, False)
        for x in (left, right):
            path(a, [(510, mid), (x, mid), (x, y2-2)], color)


def control(a):
    header(a, "A", "VASE UI execution order",
           "run_vase_ui.py   main(argv)     •     The Docker entry point invokes the same script.", NAVY)
    node(a, 24, 105, 972, 86, NAVY, "cli.py", "validate_args",
         "Pair XLSX and PED paths. Validate flags, output stems and gene hit rules before loading reports.",
         "With --plot-programmatic-workflow, plots/workflow.py writes this PDF once. With no inputs, stop here.")
    down(a, 510, 191, 214)
    node(a, 24, 214, 972, 104, NAVY, "loader.py", "load_go_scores",
         "Load optional GenCC, panel and HPO data. For reports or full plots, also read undiagnosed",
         "family IDs and load or generate Gene Ontology scores and validation data.",
         "main() stores these inputs and the panel filter flag in a shared ReportOptions object from models.py.", jump="D")
    down(a, 510, 318, 341)
    band(a, 24, 341, 972, "for input_file, ped_file, output_name in report_paths", NAVY)
    rect(a, 24, 381, 972, 570, "#f8fafc", RULE)
    down(a, 452, 381, 411)
    node(a, 49, 411, 808, 105, NAVY, "loader.py", "load_report",
         "load_pedigree() reads six PED fields. load_and_process_vase_report() reads all sheets",
         "into a family → DataFrame dictionary. With --panel-filter, filter_families() matches",
         "SYMBOL exactly and retains empty sheets. A workbook read failure stops main().")
    down(a, 452, 516, 540)
    node(a, 49, 540, 808, 85, NAVY, "models.py", "VaseReport",
         "__post_init__() derives probands from affected == 2 and male_probands using sex == 1.",
         "transcripts.py checks each annotation against affected carriers before plotting and scoring.")
    down(a, 242, 625, 654)
    band(a, 49, 654, 386, "args.plots != 'none' ?", TEAL, 56)
    path(a, [(435, 682), (505, 682)], TEAL)
    text(a, 468, 666, "yes", 7.5, TEAL, True, center=True)
    node(a, 508, 643, 450, 82, TEAL, "plots/__init__.py", "generate_plots",
         "Read the retained transcript rows.", "Return without replacing the family sheets.", jump="B")
    path(a, [(733, 725), (733, 742), (242, 742)], TEAL, False)
    down(a, 242, 710, 765)
    text(a, 258, 726, "no", 7.5, MUTED, True)
    band(a, 49, 765, 386, "args.no_reports ?", NAVY, 52)
    path(a, [(435, 791), (916, 791), (916, 931)], NAVY)
    text(a, 457, 774, "yes     continue to the next pair", 7.8, NAVY, True)
    down(a, 242, 817, 845)
    text(a, 258, 831, "no", 7.5, MUTED, True)
    node(a, 49, 845, 808, 80, VIOLET, "annotations.py", "prepare_annotations",
         "Replace each sheet with prepare_annotations(group_variants(df), report.probands).",
         "Append the completed VaseReport to reports only after all its sheets are ready.", jump="C")
    path(a, [(857, 884), (913, 884)], VIOLET)
    path(a, [(916, 932), (975, 932), (975, 396), (458, 396)], NAVY, dashed=True)
    text(a, 784, 943, "next pair", 7.1, NAVY, True)
    down(a, 510, 951, 993)
    text(a, 24, 972, "After the loop", 8.1, NAVY, True)
    text(a, 548, 972, "An empty reports list ends the run.", 8, MUTED)
    node(a, 24, 993, 972, 84, VIOLET, "intersections.py", "get_gene_variant_sets",
         "Only for multiple reports, build sites_by_file[filename][gene] as a set of (chrom, pos, ref, alts).",
         "Whole numbers become integer strings. Chromosome aliases and ordered ALT strings remain distinct.")
    down(a, 510, 1077, 1101)
    node(a, 24, 1101, 972, 82, VIOLET, "intersections.py", "get_intersection_counts",
         "For each report, intersect its gene-specific sets with each other file’s sets. Store the size of each",
         "intersection by peer filename and gene. A single workbook receives an empty dictionary.")
    down(a, 510, 1183, 1207)
    node(a, 24, 1207, 972, 89, VIOLET, "run_vase_ui.py", "_write_report",
         "Write one report at a time in input order. The family HTML precedes the gene workbook, cohort TSV",
         "and per-gene HTML. Only the intersection columns use data from other workbooks.", jump="C")


def plots(a):
    header(a, "B", "Plot generation before report grouping",
           "plots/__init__.py   generate_plots(dfs, probands, output_name, mode)     •     Modules below are in plots/ unless noted.", TEAL)
    node(a, 24, 105, 972, 84, TEAL, "plots/common.py", "plot_frames",
         "Skip empty frames and make shallow copies. reference_data.py normalises chromosome aliases for plotting.",
         "Return early if no rows remain. Use (chrom, pos, ref, alts) as the variant key.")
    fork(a, 189, 227, color=TEAL)
    band(a, 24, 227, 472, "Proband columns + FORMAT", TEAL)
    band(a, 524, 227, 472, "pd.concat() of variant keys", TEAL)
    down(a, 260, 267, 292)
    down(a, 760, 267, 292)
    node(a, 24, 292, 472, 135, TEAL, "plots/quality_control.py", "carrier_calls",
         "genotypes.py reads GT, AD, DP and GQ by",
         "FORMAT position with parse_genotype().",
         "A called ALT creates a Carrier keyed by",
         "(proband, variant). Keep the last usable values.")
    node(a, 524, 292, 472, 135, TEAL, "plots/ideogram.py", "variant_density",
         "plot_variant_ideogram() passes all site rows.",
         "Validate GRCh38 bounds, trim alleles and",
         "discard duplicate keys across families. Bin",
         "each site at (position − 1) // 1,000,000.")
    for x in (260, 760):
        down(a, x, 427, 452)
    node(a, 24, 452, 472, 130, TEAL, "plots/quality_control.py", "carrier_depths",
         "Separate missing DP values. If measurements",
         "remain, plot_read_depths() draws a histogram",
         "of total read depth with its median. Repeated",
         "transcripts contribute one call per carrier site.")
    node(a, 524, 452, 472, 130, TEAL, "plots/ideogram.py", "draw_ideogram",
         "For valid sites, load_centromeres() in",
         "reference_data.py merges UCSC intervals.",
         "Map counts to a square-root colour scale.",
         "Report the mitochondrial total separately.")
    fork(a, 582, 621, color=TEAL, join=True)
    band(a, 24, 621, 972, "basic and all    •    save_figure() exports each available plot    •    basic returns here", TEAL)
    down(a, 510, 661, 689)
    node(a, 24, 689, 972, 83, TEAL, "plots/cohort.py", "additional_figures",
         "With --plots all, generate_plots() has already requested detailed calls and opened figure_book().",
         "Iterate over the extra figures below. Each yield supplies a category, a filename stem and a figure or None.")
    fork(a, 772, 811, color=TEAL)
    node(a, 24, 811, 472, 159, TEAL, "plots/cohort.py", "carrier_figures",
         "Count carriers per site and per gene, burden",
         "per proband and model counts. Keep probands",
         "present on sheets even when burden is zero.",
         "quality_control.py supplies quality_figures()",
         "for genotype quality and allele balance.")
    node(a, 524, 811, 472, 159, TEAL, "plots/variant_characteristics.py", "variant_figures",
         "cohort.py concatenates annotation columns",
         "and assigns a shared group index per site.",
         "variant_types() counts each ALT allele. Count",
         "site–label pairs across transcripts, using",
         "annotations.py for ClinVar label parsing.")
    for x in (260, 760):
        down(a, x, 970, 995)
    node(a, 24, 995, 472, 134, TEAL, "plots/cohort.py", "inheritance_stack",
         "When models exist, rank probands by burden.",
         "A call with overlapping models contributes",
         "once to the multiple-model category. The",
         "zygosity plot also counts carrier calls.")
    node(a, 524, 995, 472, 134, TEAL, "predictors.py", "score_table",
         "Take per-site minima for SIFT, ESM1b and",
         "LOEUF, maxima otherwise. score_figures()",
         "plots scores, QUAL, gnomAD frequencies and",
         "Spearman correlations with ≥3 shared sites.")
    fork(a, 1129, 1164, color=TEAL, join=True)
    node(a, 24, 1164, 972, 85, TEAL, "plots/common.py", "save_figure",
         "Add discovery.py plots for recurrence, filtering and available GO data. Export SVG, PDF and PNG.",
         "presentation.py supplies legends and multi-panel layouts for the collated PDF.")
    text(a, 24, 1279, "cohort_plots.py re-exports helpers for older imports. The CLI calls the package directly.",
         8.3, MUTED, True, link=ref("cohort_plots.py", "module"))


def reports(a):
    header(a, "C", "From family sheets to report files",
           "A prepares each sheet before comparing files. It then calls run_vase_ui.py   _write_report(report, intersection_counts).", VIOLET)
    node(a, 24, 105, 972, 86, VIOLET, "loader.py", "group_variants",
         "Group ALT-matched rows by gene and site within each family. Combine",
         "INHERITANCE and CLIN_SIG labels within each group. Prefer MANE Select, then VEP canonical transcripts.")
    down(a, 510, 191, 216)
    node(a, 24, 216, 972, 86, VIOLET, "annotations.py", "prepare_annotations",
         "Normalise SWISSPROT and qual. Try SpliceAI for empty-string Gene IDs. Match sample names to the PED.",
         "parse_sample_fields() locates GT by FORMAT and retains original calls in %raw columns.")
    fork(a, 302, 338, color=VIOLET)
    node(a, 24, 338, 472, 106, VIOLET, "genotypes.py", "parse_genotype",
         "Read fields by FORMAT position into Genotype.",
         "Keep the allele indices, allele depths, total",
         "depth and quality alongside the raw call.")
    node(a, 524, 338, 472, 106, VIOLET, "annotations.py", "make_hgvs_id",
         "Use HGVSc and HGVSp, or derive changes",
         "from sequence fields. Build the gnomAD ID",
         "using proband ALT indices when available.")
    fork(a, 444, 478, color=VIOLET, join=True)
    band(a, 24, 478, 972, "Keep rows with a Gene ID   →   rename Gene to Gencode Gene ID and SYMBOL to Gene", VIOLET)
    text(a, 24, 542, "Return to A for the remaining sheets, workbooks and intersections. Then write each report in this order.", 8, VIOLET, True, width=970)
    down(a, 510, 559, 581)
    node(a, 24, 581, 972, 83, RUST, "reports/html.py", "generate_html_report",
         "1    Format family sections and record which PED samples appear in each family sheet with",
         "get_report_samples_by_family(). Write <stem>_report.html before merging the sample columns.", jump="D")
    down(a, 510, 664, 688)
    node(a, 24, 688, 972, 106, VIOLET, "gene_statistics.py", "generate_per_gene_df",
         "2    Bind probands, sex, pedigree and GO scores to concatenate_dfs() with functools.partial. Summarise",
         "selected families first when present, then all families. _merge_sample_columns() makes merged2 from",
         "raw calls and merged_proband_columns from display text. Concatenate frames and group by gene symbol.")
    fork(a, 794, 828, color=VIOLET)
    node(a, 24, 828, 472, 152, VIOLET, "gene_statistics.py", "concatenate_dfs",
         "Count reported sites, carried alleles, families",
         "and ClinVar sites. Read complete genotypes",
         "by FORMAT. Compare HPO profiles across",
         "families with matched permutation tests.",
         "Join GO scores by accession (D).")
    node(a, 524, 828, 472, 152, VIOLET, "cohort_statistics.py", "de_novo_counts_by_gene",
         "Match both parents to sheet headers. Require",
         "two fully called reference genotypes and a",
         "proband carrier call. Maintain sets of probands",
         "by gene and site to distinguish de novo sites",
         "from de novo proband–site pairs.")
    fork(a, 980, 1013, color=VIOLET, join=True)
    node(a, 24, 1013, 972, 82, VIOLET, "intersections.py", "add_intersection_columns",
         "Add shared_gene_<file> and n_isec_<file> per peer alongside optional in_panel and _undiagnosed fields.",
         "Evaluate rules per cohort. Save candidates with evidence, rule counts and optional GenCC and HPO annotations.")
    down(a, 510, 1095, 1118)
    node(a, 24, 1118, 972, 79, VIOLET, "cohort_statistics.py", "write_cohort_stats",
         "3    calculate_cohort_stats() uses PED relationships and merged2. Count sites and proband–site pairs by",
         "zygosity and de novo status. Recurrence requires the same ALT in ≥2 families. Write <stem>_stats.tsv.")
    down(a, 510, 1197, 1220)
    node(a, 24, 1220, 972, 76, RUST, "reports/html.py", "generate_per_gene_html",
         "4    Use formatted variants, per-gene statistics and any selected subset to build gene sections.",
         "Write <stem>_per_gene.html and return to A for the next workbook.", jump="D")


def auxiliary(a):
    header(a, "D", "GO scoring and HTML rendering",
           "These two routines run at different points. A loads optional scores once. C renders family and gene views separately.", RUST)
    band(a, 24, 105, 472, "A   •   Optional Gene Ontology scores", NAVY)
    band(a, 524, 105, 472, "C   •   HTML for each view", RUST)
    # Two independent call chains. The diagrams share vertical rhythm, not data.
    left = [
        ("loader.py", "load_go_scores",
         "Both GO flags accept saved scores. For a",
         "gene list, --make_go_enrichments runs",
         "make_go_enrichments.py as a subprocess",
         "with the current parameter file."),
        ("make_go_enrichments.py", "main",
         "Read symbols and optional counts from",
         "a headerless TSV. read_genes() uses",
         "the cached symbol map in reference_data.py",
         "and queries UniProt for unmapped genes."),
        ("make_go_enrichments.py", "preload_goa",
         "Read positive annotations in the GAF file.",
         "The preprocess_json() helper",
         "indexes labels in go.json. Use separate sets",
         "for function, process and component (F/P/C)."),
        ("make_go_enrichments.py", "_count_terms",
         "get_go_terms() selects distinct terms per",
         "accession and aspect. Add the input proband",
         "count to each term. Return three tables of",
         "GO identifiers, labels and weighted counts."),
        ("make_go_enrichments.py", "_write_scores",
         "Group terms by accession. Each frequency",
         "is the fraction of background accessions",
         "carrying the term. Calculate raw scores",
         "using the two configured exponents."),
        ("go_validation.py", "GoModel.score",
         "Calculate minimum percentile ranks across",
         "the background for each aspect. Use the",
         "configured weights to combine the three",
         "ranks into the final mean score."),
        ("make_go_enrichments.py", "flatten_dict_to_tsv",
         "Rank raw scores with minimum ranks for ties.",
         "Divide ranks by the number of accessions.",
         "Write scores and term counts. go_validation.py",
         "rescores with each training gene held out."),
        ("gene_statistics.py", "get_go_enrichments",
         "In C, use the first row matching each UniProt",
         "accession. Read the three normalised scores.",
         "Use the weighted mean or legacy average.",
         "Missing values leave the mean unavailable."),
    ]
    right = [
        ("reports/formatting.py", "format_annotations",
         "Work on a shallow copy for display. Format",
         "strand, SpliceAI events and recognised calls.",
         "The raw fields remain available to statistics.",
         "All modules in this column are in reports/."),
        ("reports/html.py", "generate_html_table_section",
         "Family path (C1) iterates over sheets, with",
         "a message for empty families. Gene path (C4)",
         "uses generate_gene_sections() to index rows",
         "and attach statistics by gene symbol."),
        ("reports/tables.py", "create_annotation_tables",
         "_render_section() builds eight aligned tables",
         "for core fields, inheritance, VEP, predictors,",
         "gene and protein, frequency, clinical data and",
         "other annotations. Count PASS and non-PASS."),
        ("reports/html.py", "generate_variant_report_html",
         "Build the section header and convert each",
         "table with dataframe_to_html_table(). Use",
         "tooltips.py get_column_tooltip() for headers.",
         "Link genes, variants and UniProt accessions."),
        ("reports/html.py", "_write_report",
         "Load data/template_multisample.html or",
         "data/per_gene_view_template.html. Preserve",
         "family order or sort genes alphabetically.",
         "Pass a render_html callback to splitting.py."),
        ("reports/splitting.py", "generate_html_chunks",
         "Check unique section IDs. Estimate template",
         "overhead, pack whole sections, then render",
         "the global selector and file map. Measure",
         "each resulting page in UTF-8 bytes."),
        ("reports/splitting.py", "numbered_html_paths",
         "If a page exceeds 20,000,000 bytes, halve its",
         "section list and retry with updated filenames.",
         "Keep a single oversized section intact and",
         "warn. Only split reports get _part_001 etc."),
        ("reports/splitting.py", "script_json",
         "During rendering, serialise the file map,",
         "default section and selector IDs. The final",
         "files use template JavaScript for navigation,",
         "tooltips and filters across aligned tables."),
    ]
    for x, color, rows in [(24, NAVY, left), (524, RUST, right)]:
        for i, (module, function, *lines) in enumerate(rows):
            y = 165 + i*143
            down(a, x + 236, y - 20, y, color)
            node(a, x, y, 472, 123, color, module, function, *lines)


PANELS = dict(A=control, B=plots, C=reports, D=auxiliary)


def draw(keys: str, cols: int = 1, linked: bool = False) -> Figure:
    """Arrange one or more workflow panels, optionally linking labels for the HTML viewer."""
    rows = len(keys) // cols
    fig = Figure(figsize=(180/25.4*cols, 180/25.4*H/W*rows))
    for index, key in enumerate(keys):
        row, col = divmod(index, cols)
        a = fig.add_axes([col/cols, 1-(row+1)/rows, 1/cols, 1/rows])
        if linked:
            a.set_gid(key)
        PANELS[key](a)
    return fig


def draw_overview() -> Figure:
    """Map all application scripts to their roles, including the compatibility module."""
    # Layout coordinates use two units per typographic point.
    width, height = 1440, 1204
    fig = Figure(figsize=(width / 144, height / 144), facecolor="white")
    ax = fig.add_axes([0, 0, 1, 1], xlim=(0, width), ylim=(height, 0))
    ax.set_axis_off()

    def bubble(cx, cy, w, h, fill, edge, radius, lw=1):
        ax.add_patch(FancyBboxPatch(
            (cx - w / 2, cy - h / 2), w, h, boxstyle=f"round,pad=0,rounding_size={radius}",
            facecolor=fill, edgecolor=edge, linewidth=lw,
        ))

    def group(cx, y, w, h, title, color, rows):
        dark = color == INK
        bubble(cx, y + h / 2, w, h, INK if dark else TINT[color], "none", min(125, h / 2))
        text(ax, cx, y + 40, title, 16 if dark else 14, "white" if dark else color,
             bold=True, center=True)
        step = (h - 86) / len(rows)
        font = FontProperties(family=MONO, size=10, weight="bold" if dark else "normal")
        for i, row in enumerate(rows):
            cy = y + 62 + (i + .5) * step
            widths = [2 * FONTS.get_text_width_height_descent(name, font, False)[0] + 48
                      for name in row]
            left = cx - (sum(widths) + 16 * (len(row) - 1)) / 2
            for name, size in zip(row, widths, strict=True):
                center = left + size / 2
                bubble(center, cy, size, 48, "white", "none" if dark else color, 24, .85)
                text(ax, center, cy, name, 10, color, mono=True, center=True, bold=dark)
                left += size + 16

    group(720, 25, 760, 152, "VASE UI", INK, [
        ("run_vase_ui.py", "cli.py", "params.py", "vase_ui/__init__.py"),
    ])
    group(720, 232, 636, 152, "Input processing", NAVY, [
        ("loader.py", "models.py", "reference_data.py", "aliases.py"),
    ])
    group(195, 120, 348, 332, "Gene scoring", VIOLET, [
        ("make_go_enrichments.py",),
        ("go_validation.py",),
        ("scoring.py", "humap.py"),
        ("optimise.py",),
        ("complex_validation.py",),
    ])
    group(1245, 232, 348, 202, "Run documentation", NAVY, [
        ("workflow.py",),
        ("methods.py",),
    ])
    down(ax, 720, 177, 232, NAVY)
    path(ax, [(340, 101), (195, 101), (195, 118)], VIOLET, dashed=True)
    path(ax, [(369, 308), (400, 308)], VIOLET, dashed=True)
    path(ax, [(1100, 101), (1245, 101), (1245, 230)], NAVY, dashed=True)
    fork_y = 425
    path(ax, [(720, 384), (720, fork_y)], INK, False)
    for x, color in ((350, TEAL), (1067, VIOLET)):
        path(ax, [(720, fork_y), (x, fork_y), (x, 464)], color)

    group(350, 466, 650, 152, "Plot generation", TEAL, [
        ("plots/__init__.py", "common.py", "presentation.py"),
    ])
    down(ax, 350, 618, 660, TEAL)
    group(350, 660, 650, 518, "Variant and cohort plots", TEAL, [
        ("ideogram.py", "quality_control.py"),
        ("variant_characteristics.py",),
        ("pathogenicity.py", "discovery.py"),
        ("cohort.py", "cohort_plots.py"),
    ])
    group(1067, 466, 702, 152, "Variant processing", VIOLET, [
        ("annotations.py", "genotypes.py", "predictors.py"),
    ])
    down(ax, 1067, 618, 636, VIOLET)
    group(1067, 636, 702, 312, "Gene and cohort analysis", VIOLET, [
        ("intersections.py", "phenotypes.py"),
        ("hpo_similarity.py", "phenotype_validation.py"),
        ("gene_statistics.py", "cohort_statistics.py"),
        ("gene_hit_rules.py", "gencc.py", "transcripts.py"),
    ])
    down(ax, 1067, 948, 966, RUST)
    group(1067, 966, 702, 212, "HTML reports", RUST, [
        ("reports/__init__.py", "html.py", "tables.py"),
        ("formatting.py", "tooltips.py", "splitting.py"),
    ])
    return fig


def write_workflow_pdf(output: str | Path) -> None:
    """Write the complete workflow and export its first page as a standalone figure."""
    output = Path(output)
    with mpl.rc_context(FIGURE_STYLE):
        with PdfPages(output, metadata={"Title": "VASE UI program execution"}) as pdf:
            save_figure(draw_overview(), output.with_name(f"{output.stem}_overview"), pdf)
            for key in PANELS:
                pdf.savefig(draw(key))
