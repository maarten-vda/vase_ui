"""Generate VASE reports and visualisations for paired workbooks and pedigrees."""

from collections.abc import Sequence
from functools import partial
from pathlib import Path
from tempfile import TemporaryDirectory
import warnings

import pandas as pd

from vase_ui import annotations, cli, loader
from vase_ui.cohort_statistics import get_report_samples_by_family, write_cohort_stats
from vase_ui.gene_hit_rules import load_gene_hit_rules
from vase_ui.gene_statistics import concatenate_dfs, generate_per_gene_df
from vase_ui.go_validation import companion_paths
from vase_ui.intersections import IntersectionCounts, get_gene_variant_sets, get_intersection_counts
from vase_ui.models import ReportOptions, VaseReport
from vase_ui.phenotypes import load_phenotypes
from vase_ui.plots import generate_plots
from vase_ui.predictors import candidate_predictor_means
from vase_ui.reports import html
from vase_ui.reports.formatting import format_annotations


def _write_report(report: VaseReport, intersection_counts: IntersectionCounts) -> None:
    """Write all four report files using the same workbook and pedigree."""
    output_file = f"{report.output_prefix}_report.html"
    gene_workbook = f"{report.output_prefix}_per_gene.xlsx"
    per_gene_html = f"{report.output_prefix}_per_gene.html"
    stats_file = f"{report.output_prefix}_stats.tsv"

    family_sections = [
        (name, html.generate_html_table_section(format_annotations(df), name))
        for name, df in report.families.items()
    ]
    samples = get_report_samples_by_family(report.families, report.pedigree)
    print(f"Generating HTML report for {report.input_path}...")
    html.generate_html_report(family_sections, output_file, per_gene_html)
    del family_sections

    print(f"Generating per-gene statistics spreadsheet for {report.input_path}...")
    summarize = partial(
        concatenate_dfs,
        proband_ids=report.probands,
        male_probands=report.male_probands,
        pedigree=report.pedigree,
        go_enrichments_df=report.options.go_scores,
        phenotypes=report.options.phenotypes,
        offline=report.options.offline,
    )
    selected = report.options.undiagnosed_ids
    variants, genes, _, selected_genes = generate_per_gene_df(
        report.families, selected or (), gene_workbook, intersection_counts,
        summarize=summarize, gene_panel=report.options.gene_panel,
        predictor_means=report.predictor_means, gene_hit_rules=report.options.gene_hit_rules,
    )
    write_cohort_stats(report.pedigree, samples, variants, stats_file)
    print(f"Cohort statistics saved to {stats_file}")

    print(f"Generating per-gene HTML report for {report.input_path}...")
    gene_sections = html.generate_gene_sections(
        format_annotations(variants), genes, selected_genes if selected is not None else None
    )
    html.generate_per_gene_html(gene_sections, per_gene_html, output_file)


def _go_inputs(args, directory):
    """Read scores once and only use term counts and folds accompanying those scores."""
    scores = loader.load_go_scores(args.go_scores, args.make_go_enrichments, directory, offline=args.offline)
    terms = validation = None
    if scores is not None and args.plots == "all":
        path = args.go_scores or Path(directory or ".") / "go_enrichment_scores.tsv"
        term_file, fold_file = companion_paths(path)
        if term_file.is_file():
            terms = pd.read_csv(term_file, sep="\t")
        if fold_file.is_file():
            validation = pd.read_csv(fold_file, sep="\t")
    return scores, terms, validation


def main(argv: Sequence[str] | None = None) -> None:
    """Plot filtered transcript rows, then prepare and compare the requested reports."""
    parser = cli.build_parser()
    args = parser.parse_args(argv)
    report_paths = cli.validate_args(parser, args)
    gene_hit_rules = None
    if report_paths and not args.no_reports:
        workbooks = [Path(path).name for path, _, _ in report_paths] if len(report_paths) > 1 else []
        try:
            gene_hit_rules = load_gene_hit_rules(args.gene_hit_rules, workbooks=workbooks)
        except (OSError, ValueError) as error:
            parser.error(f"--gene-hit-rules: {error}")
    output_dir = Path(args.output or ".")
    if args.output:
        output_dir.mkdir(parents=True, exist_ok=True)

    if args.plot_programmatic_workflow:
        from vase_ui.plots.workflow import write_workflow_pdf

        workflow = output_dir / "vase_workflow.pdf"
        write_workflow_pdf(workflow)
        print(f"Programmatic workflow saved to {workflow}")
        print(f"Script overview saved to {output_dir / 'vase_workflow_overview'} (PDF, SVG, PNG)")
        if not report_paths or (args.no_reports and args.plots == "none"):
            return

    panel = loader.read_ids(args.panel) if args.panel else None
    selected = scores = terms = validation = phenotypes = None
    if not args.no_reports or args.plots == "all":
        selected = loader.read_ids(args.undiagnosed) if args.undiagnosed else None
        if args.phenotype_similarity:
            try:
                phenotypes = load_phenotypes(args.phenotype_similarity)
            except (ValueError, OSError) as error:
                parser.error(str(error))
        if args.no_reports and args.make_go_enrichments:
            with TemporaryDirectory() as directory:
                scores, terms, validation = _go_inputs(args, directory)
        else:
            scores, terms, validation = _go_inputs(args, args.output)
    options = ReportOptions(
        gene_panel=panel, panel_filter=args.panel_filter, undiagnosed_ids=selected,
        go_scores=scores, phenotypes=phenotypes, offline=args.offline,
        gene_hit_rules=gene_hit_rules,
    )

    with warnings.catch_warnings():
        warnings.simplefilter("ignore", FutureWarning)
        warnings.simplefilter("ignore", pd.errors.SettingWithCopyWarning)
        reports: list[VaseReport] = []
        for input_file, ped_file, output_name in report_paths:
            report = loader.load_report(input_file, ped_file, output_name, options)
            if report is None:
                parser.error(f"Could not load input report: {input_file}")

            if args.plots != "none":
                extras = None
                if args.plots == "all":
                    from vase_ui.plots.discovery import discovery_figures

                    extras = discovery_figures(report, terms, validation)
                generate_plots(
                    report.families, report.probands, report.output_prefix, args.plots,
                    figure_style=args.figure_style, extra_figures=extras,
                )
            if args.no_reports:
                continue

            # Retain predictor evidence from all transcripts before grouping for display.
            report.predictor_means = candidate_predictor_means(report.families.values())
            for name, df in report.families.items():
                report.families[name] = annotations.prepare_annotations(
                    loader.group_variants(df), report.probands
                )
            reports.append(report)

        sites_by_file = {}
        if len(reports) > 1:
            sites_by_file = {r.input_path.name: get_gene_variant_sets(r.families) for r in reports}
        for report in reports:
            name = report.input_path.name
            peers = {key: sites for key, sites in sites_by_file.items() if key != name}
            counts = get_intersection_counts(sites_by_file[name], peers) if peers else {}
            _write_report(report, counts)


if __name__ == "__main__":
    main()
