"""Generate VASE reports and visualisations for paired workbooks and pedigrees."""

from collections.abc import Sequence
from functools import partial
from itertools import chain
from pathlib import Path
from tempfile import TemporaryDirectory
import warnings
from subprocess import CalledProcessError

import pandas as pd

from vase_ui import aliases as identifiers
from vase_ui import annotations, cli, loader
from vase_ui.cohort_statistics import get_report_samples_by_family, write_cohort_stats
from vase_ui.gene_hit_rules import load_gene_hit_rules
from vase_ui.gene_statistics import concatenate_dfs, gene_carriers, generate_per_gene_df
from vase_ui.gencc import load_gencc
from vase_ui.go_validation import companion_paths
from vase_ui.intersections import IntersectionCounts, get_gene_variant_sets, get_intersection_counts
from vase_ui.models import ReportOptions, VaseReport
from vase_ui.params import load_params, write_params
from vase_ui.phenotype_validation import evaluate_metrics, load_diagnoses
from vase_ui.phenotypes import analyse_phenotypes, load_phenotypes
from vase_ui.plots import generate_plots
from vase_ui.predictors import candidate_predictor_means
from vase_ui.reports import html
from vase_ui.reports.formatting import format_annotations


def _prepare_sheets(report, sheets):
    sample_ids = set(report.pedigree["individual_id"].astype(str))
    for name, df in sheets.items():
        sheets[name] = annotations.prepare_annotations(
            loader.group_variants(df), report.probands, sample_ids=sample_ids,
        )


def _compare_for_plots(report, prepared):
    """Use the same grouped carrier calls for the figures and the later workbook."""
    _prepare_sheets(report, prepared)
    options = report.options
    carriers = {g: c.probands for g, c in gene_carriers(prepared, report.probands).items()}
    plot_data = []

    def analyse(scorer):
        return analyse_phenotypes(
            options.phenotypes, carriers, prepared, report.probands, report.pedigree, scorer=scorer,
            permutations=options.phenotype_permutations, seed=options.phenotype_seed,
        )

    report.phenotype_analysis = evaluate_metrics(
        analyse, options.params["phenotypes"]["metric"], options.diagnoses, report.output_prefix, plot_data,
    )
    return plot_data


def _write_report(
    report: VaseReport, intersection_counts: IntersectionCounts,
    undiagnosed_intersections: IntersectionCounts | None = None, *, methods=None,
) -> None:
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
    max_bytes = report.options.params["reports"]["max_html_file_size_bytes"]
    family_pages = html.generate_html_report(family_sections, output_file, per_gene_html, max_bytes)
    del family_sections

    print(f"Generating per-gene statistics spreadsheet for {report.input_path}...")
    summarize = partial(
        concatenate_dfs,
        proband_ids=report.probands,
        male_probands=report.male_probands,
        pedigree=report.pedigree,
        go_enrichments_df=report.options.go_scores,
        humap_scores=report.options.humap_scores,
        phenotypes=report.options.phenotypes,
        phenotype_permutations=report.options.phenotype_permutations,
        phenotype_seed=report.options.phenotype_seed,
        phenotype_metric=report.options.params["phenotypes"]["metric"],
        diagnoses=report.options.diagnoses,
        comparison_prefix=report.output_prefix,
        phenotype_analysis=report.phenotype_analysis,
        offline=report.options.offline,
    )
    selected = report.options.undiagnosed_ids
    counts = {}
    extra = {"cohort_counts": counts} if methods else {}
    if selected and report.options.diagnoses is not None:
        extra["summarize_subset"] = partial(summarize, diagnoses=None, phenotype_analysis=None)
    variants, genes, _, selected_genes = generate_per_gene_df(
        report.families, selected, gene_workbook, intersection_counts,
        summarize=summarize, gene_panel=report.options.gene_panel,
        predictor_means=report.predictor_means, gene_hit_rules=report.options.gene_hit_rules,
        undiagnosed_predictor_means=report.undiagnosed_predictor_means,
        undiagnosed_intersections=undiagnosed_intersections, gencc=report.options.gencc,
        **extra,
    )
    write_cohort_stats(report.pedigree, samples, variants, stats_file)
    print(f"Cohort statistics saved to {stats_file}")

    print(f"Generating per-gene HTML report for {report.input_path}...")
    gene_sections = html.generate_gene_sections(
        format_annotations(variants), genes, selected_genes if selected is not None else None
    )
    gene_pages = html.generate_per_gene_html(gene_sections, per_gene_html, output_file, max_bytes)
    if methods:
        methods.report(report, counts, len(variants), stats_file, gene_workbook)
        for base, pages in ((output_file, family_pages), (per_gene_html, gene_pages)):
            if pages:
                methods.outputs(base, *pages)


def _score_inputs(args, directory, params, methods=None):
    """Read scores once and only use term counts and folds accompanying those scores."""
    go_path = None
    genes = args.make_go_enrichments
    if genes and loader.is_score_file(genes, "go"):
        go_path, genes = genes, None
    scores = loader.load_go_scores(
        go_path, genes, directory, offline=args.offline, params_path=args.params,
        goa=args.goa, go=args.go,
    )
    if methods and scores is not None:
        methods.scores("go", go_path or genes, go_path or Path(directory) / "go_enrichment_scores.tsv",
                       params, generated=bool(genes))
    terms = validation = None
    if scores is not None and args.plots == "all":
        path = go_path or Path(directory or ".") / "go_enrichment_scores.tsv"
        term_file, fold_file = companion_paths(path)
        if term_file.is_file():
            terms = pd.read_csv(term_file, sep="\t")
        if fold_file.is_file():
            validation = pd.read_csv(fold_file, sep="\t")
    humap = humap_validation = None
    if args.make_humap_rwr:
        humap, path = loader.load_humap_scores(args.make_humap_rwr, directory, params, args.offline)
        if methods:
            methods.scores("humap", args.make_humap_rwr, path, params,
                           generated=path != Path(args.make_humap_rwr))
        fold_file = companion_paths(path)[1]
        if args.plots == "all" and fold_file.is_file():
            humap_validation = pd.read_csv(fold_file, sep="\t")
    return scores, terms, validation, humap, humap_validation


def _configure(args, directory, methods=None):
    params = load_params(args.params, cli_args=args)
    if args.optimise is not None:
        from vase_ui.optimise import optimise
        if args.optimise_mango_aspect_weights is not None:
            params["optimisation"]["refine_aspect_weights"] = True
            if params["optimisation"]["refinement_rounds"] == 0:
                raise ValueError("--optimise-mango-aspect-weights requires refinement_rounds greater than zero")
        if args.optimise:
            args.make_go_enrichments = args.make_humap_rwr = args.optimise
        inputs = {name: path for name, path in (("go", args.make_go_enrichments),
                                                ("humap", args.make_humap_rwr)) if path}
        if any(loader.is_score_file(path, model) for model, path in inputs.items()):
            raise ValueError("--optimise requires training genes, not saved scores")
        baseline = {model: params[model] for model in inputs}
        params = optimise(inputs, params, directory, args.offline, plots=args.plots != "none",
                          complexes=args.corum_complexes)
        args.params = directory / "optimised_params.toml"
        if methods:
            methods.optimisation(inputs, params, baseline)
    if not args.no_reports and args.optimise is None and (
        args.params or args.make_go_enrichments or args.make_humap_rwr
        or args.phenotype_metric or args.compare_phenotype_metrics
    ):
        snapshot = directory / "analysis_params.toml"
        if not args.params or Path(args.params).resolve() != snapshot.resolve():
            write_params(snapshot, params)
            if methods:
                methods.outputs(snapshot)
    return params


def main(argv: Sequence[str] | None = None) -> None:
    """Plot filtered transcript rows, then prepare and compare the requested reports."""
    parser = cli.build_parser()
    args = parser.parse_args(argv)
    report_paths = cli.validate_args(parser, args)
    try:
        data = identifiers.read_aliases(args.aliases)
    except (OSError, ValueError) as error:
        parser.error(str(error))
    with identifiers.using_aliases(data):
        return _dispatch(parser, args, report_paths)


def _dispatch(parser, args, report_paths):
    if args.optimise_use_cached is not None:
        from vase_ui.optimise import regenerate
        source = Path(args.optimise_use_cached)
        try:
            regenerate(source, Path(args.output) if args.output else source / "regenerated")
        except (OSError, ValueError, KeyError, SyntaxError) as error:
            parser.error(f"Cannot regenerate optimisation plots: {error}")
        return
    if args.optimise is not None:
        args.methods_report = True
    if not args.methods_report:
        return _run(parser, args, report_paths, None)

    from vase_ui.methods import MethodsReport
    try:
        methods = MethodsReport(args)
        _run(parser, args, report_paths, methods)
        methods.write()
    except OSError as error:
        parser.error(str(error))


def _run(parser, args, report_paths, methods):
    gene_hit_rules = gencc = None
    if report_paths and not args.no_reports:
        workbooks = [Path(path).name for path, _, _ in report_paths] if len(report_paths) > 1 else []
        try:
            gencc = load_gencc(args.gencc)
        except (OSError, ValueError) as error:
            parser.error(f"--gencc: {error}")
    output_dir = Path(args.output or ".")
    if args.output:
        output_dir.mkdir(parents=True, exist_ok=True)

    try:
        if args.optimise_humap_rwr_convergence:
            from vase_ui.convergence import analyse
            path = args.optimise_humap_rwr_convergence
            if loader.is_score_file(path, "humap"):
                raise ValueError("Convergence analysis requires training genes")
            params = load_params(args.params, cli_args=args)
            analyse(path, params, output_dir / "humap_convergence", args.offline, args.plots != "none")
            if methods:
                methods.configure(params, gene_hit_rules, gencc)
            return
        params = _configure(args, output_dir, methods)
    except (OSError, ValueError) as error:
        parser.error(str(error))
    if report_paths and not args.no_reports:
        try:
            gene_hit_rules = load_gene_hit_rules(args.gene_hit_rules, workbooks=workbooks,
                                                 recovery_cutoffs=params.get("recovery_cutoffs"))
        except (OSError, ValueError) as error:
            parser.error(f"--gene-hit-rules: {error}")
    if methods:
        methods.configure(params, gene_hit_rules, gencc)
    if not report_paths and args.optimise is not None:
        return

    if args.plot_programmatic_workflow:
        from vase_ui.plots.workflow import write_workflow_pdf

        workflow = output_dir / "vase_workflow.pdf"
        write_workflow_pdf(workflow)
        if methods:
            methods.outputs(workflow, *(output_dir / f"vase_workflow_overview.{ext}" for ext in ("pdf", "svg", "png")))
        print(f"Programmatic workflow saved to {workflow}")
        print(f"Script overview saved to {output_dir / 'vase_workflow_overview'} (PDF, SVG, PNG)")
        if not report_paths or (args.no_reports and args.plots == "none"):
            return

    panel = frozenset(map(identifiers.current.get().gene, loader.read_ids(args.panel))) if args.panel else None
    selected = scores = terms = validation = phenotypes = diagnoses = humap = humap_validation = None
    if not args.no_reports or args.plots == "all":
        selected = loader.read_ids(args.undiagnosed) if args.undiagnosed else None
        if args.phenotype_similarity:
            try:
                phenotypes = load_phenotypes(args.phenotype_similarity)
                if args.compare_phenotype_metrics:
                    diagnoses = load_diagnoses(args.diagnoses)
            except (ValueError, OSError) as error:
                parser.error(str(error))
        try:
            if args.no_reports:
                with TemporaryDirectory() as directory:
                    inputs = _score_inputs(args, directory, params, methods)
            else:
                inputs = _score_inputs(args, output_dir, params, methods)
            scores, terms, validation, humap, humap_validation = inputs
            if gene_hit_rules:
                gene_hit_rules.check_scores(params, scores, humap)
        except (OSError, ValueError, CalledProcessError) as error:
            parser.error(str(error))
    if not report_paths:
        return
    if methods:
        methods.analysis_inputs(panel, selected, phenotypes)
    options = ReportOptions(
        gene_panel=panel, panel_filter=args.panel_filter, undiagnosed_ids=selected,
        go_scores=scores, phenotypes=phenotypes, offline=args.offline,
        gene_hit_rules=gene_hit_rules, gencc=gencc,
        diagnoses=diagnoses,
        params=params, humap_scores=humap,
        phenotype_permutations=params["phenotypes"]["permutations"],
        phenotype_seed=params["phenotypes"]["random_seed"],
    )

    with warnings.catch_warnings():
        warnings.simplefilter("ignore", FutureWarning)
        if hasattr(pd.errors, "SettingWithCopyWarning"):
            warnings.simplefilter("ignore", pd.errors.SettingWithCopyWarning)
        reports: list[VaseReport] = []
        for input_file, ped_file, output_name in report_paths:
            report = loader.load_report(input_file, ped_file, output_name, options)
            if report is None:
                parser.error(f"Could not load input report: {input_file}")
            if methods:
                methods.workbook(report, ped_file)

            prepared = None
            if args.plots == "all":
                from vase_ui.plots.discovery import discovery_figures

                extras = discovery_figures(report, terms, validation, humap_validation)
                if diagnoses is not None:
                    from vase_ui.plots.discovery import phenotype_figures

                    prepared = report.families.copy()
                    try:
                        data = _compare_for_plots(report, prepared)
                    except (OSError, ValueError) as error:
                        parser.error(str(error))
                    extras = chain(extras, phenotype_figures(data))
                plots = generate_plots(
                    report.families, report.probands, report.output_prefix, args.plots,
                    figure_style=args.figure_style, extra_figures=extras, plot_params=params["plots"],
                )
                if methods:
                    methods.outputs(*plots)
            if args.no_reports:
                continue

            # Retain predictor evidence from all transcripts before grouping for display.
            report.predictor_means = candidate_predictor_means(report.families.values())
            if selected is not None:
                report.undiagnosed_predictor_means = candidate_predictor_means(
                    df for family, df in report.families.items() if family in selected
                )
            if prepared is not None:
                report.families = prepared
            else:
                _prepare_sheets(report, report.families)
            reports.append(report)

        sites_by_file = {}
        subset_sites = {}
        if len(reports) > 1:
            sites_by_file = {r.input_path.name: get_gene_variant_sets(r.families) for r in reports}
            if selected is not None:
                subset_sites = {
                    r.input_path.name: get_gene_variant_sets(
                        {family: df for family, df in r.families.items() if family in selected}
                    ) for r in reports
                }
        for report in reports:
            name = report.input_path.name
            peers = {key: sites for key, sites in sites_by_file.items() if key != name}
            counts = get_intersection_counts(sites_by_file[name], peers) if peers else {}
            subset_peers = {key: sites for key, sites in subset_sites.items() if key != name}
            subset_counts = get_intersection_counts(subset_sites[name], subset_peers) if subset_peers else {}
            try:
                _write_report(report, counts, subset_counts, methods=methods)
            except (OSError, ValueError) as error:
                parser.error(str(error))


if __name__ == "__main__":
    main()
