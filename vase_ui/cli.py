"""Command-line options, workbook and PED pairing, and output paths for VASE UI."""

import argparse
from collections.abc import Iterable
from pathlib import Path

from .hpo_similarity import METRICS


def build_parser() -> argparse.ArgumentParser:
    """Build the argument parser for the VASE UI command."""
    parser = argparse.ArgumentParser(description="Generate reports and plots from VASE Excel workbooks.")
    parser.add_argument("--aliases", metavar="TSV", help="Identifier aliases with columns Id, aliases, type")
    parser.add_argument(
        "--input", help="Comma-separated VASE Excel paths (required for analysis)"
    )
    parser.add_argument(
        "--output", metavar="OUTPUT_DIR",
        help="Directory for generated files (defaults to the current directory)",
    )
    parser.add_argument(
        "--panel", metavar="PATH",
        help="Add an in_panel column to the per-gene workbook using one gene symbol per line",
    )
    parser.add_argument(
        "--panel-filter", action="store_true",
        help="Restrict reports and plots to genes listed in --panel",
    )
    parser.add_argument(
        "--undiagnosed", help="Path to a list of undiagnosed family IDs matching the PED file"
    )
    parser.add_argument(
        "--phenotype-similarity", metavar="PHENOTYPES_TSV",
        help="Compare carrier HPO profiles from a TSV of proband IDs and HPO IDs in either order (header optional)",
    )
    parser.add_argument(
        "--phenotype-metric", choices=METRICS,
        help="HPO similarity metric for the report (default from [phenotypes] in params.toml)",
    )
    parser.add_argument(
        "--compare-phenotype-metrics", action="store_true",
        help="Benchmark all HPO metrics against --diagnoses and write per-workbook results",
    )
    parser.add_argument(
        "--diagnoses", metavar="TSV",
        help="Known diagnoses for --compare-phenotype-metrics (proband_id and causative_gene, optional header)",
    )
    parser.add_argument(
        "--phenotype-permutations", type=int, metavar="N",
        help="Matched permutations per testable gene with --phenotype-similarity (default: 10000)",
    )
    parser.add_argument(
        "--phenotype-seed", type=int, metavar="N",
        help="Nonnegative random seed for matched HPO comparisons (default: 0)",
    )
    parser.add_argument(
        "--gencc", metavar="TSV", help="Use a local GenCC submissions export (default: data/gencc.tsv when present)",
    )
    parser.add_argument(
        "--gene-hit-rules", metavar="PATH",
        help="Replace the Candidate_genes inclusion and exclusion rules "
             "(default: data/default_candidate_genes.rules)",
    )
    parser.add_argument(
        "--offline", action="store_true",
        help="Use local annotations only and skip UniProt web lookups for unmapped gene symbols",
    )
    parser.add_argument(
        "--params", metavar="TOML",
        help="Override bundled defaults. Explicit CLI values must agree with this file",
    )
    parser.add_argument("--goa", metavar="GAF.GZ", help="Override the compressed GO annotation file")
    parser.add_argument("--go", metavar="JSON", help="Override the GO ontology JSON file")
    parser.add_argument("--humap", metavar="FILE", help="Override the hu.MAP interaction pairs file")
    parser.add_argument(
        "--methods-report", action="store_true",
        help="Write analysis_manifest.json and methods_report.md in the output directory",
    )
    parser.add_argument("--corum-complexes", metavar="TSV",
                        help="Override the human CORUM complex table for optimisation")
    parser.add_argument("--optimise-mango-aspect-weights", nargs="?", const="", metavar="GENES",
                        help="Refine relative F/P/C weights during --optimise, or give GENES to tune MANGO alone")
    parser.add_argument("--optimise-humap-rwr-convergence", metavar="GENES",
                        help="Measure hu.MAP convergence and held-out ranking sensitivity")
    parser.add_argument("--optimise-use-cached", metavar="FOLDER",
                        help="With bare --optimise and --plots all, redraw saved results without fitting models")
    parser.add_argument("--optimise", nargs="?", const="", metavar="GENES",
                        help="Tune both models on GENES, or tune the models selected by --make_*")
    parser.add_argument("--make_humap_rwr", metavar="INPUT_TSV",
                        help="Generate hu.MAP diffusion scores from genes with optional counts or reuse scores")
    parser.add_argument(
        "--make_go_enrichments", metavar="INPUT_TSV",
        help="Generate GO scores from genes with optional counts or reuse a GO scores TSV",
    )
    parser.add_argument(
        "--ped", help="PED paths in the same order as --input (required for analysis)"
    )
    parser.add_argument(
        "--plots", choices=("none", "all"),
        help="Disable plots (none, default) or generate all plots (all). Omit --plots when --params lists plots",
    )
    parser.add_argument(
        "--figure-style", choices=("standard", "publication", "thesis"), default="standard",
        help="Select a figure layout. Publication and thesis combine related plots",
    )
    parser.add_argument(
        "--plot-programmatic-workflow", action="store_true",
        help="Write vase_workflow.pdf and a one-page script overview in PDF, SVG and PNG. "
             "Omit --input and --ped to generate just the workflow files.",
    )
    parser.add_argument(
        "--no-reports", action="store_true",
        help="Skip reports when generating plots or workflow diagrams",
    )
    return parser


def parse_path_list(value: str, argument_name: str) -> list[str]:
    """Strip whitespace around paths and reject gaps that would shift PED pairing."""
    paths = [path.strip() for path in value.split(",")]
    if any(not path for path in paths):
        raise ValueError(f"{argument_name} must be a comma-separated list of non-empty paths")
    return paths


def build_output_names(
    input_files: Iterable[str | Path], output_directory: str | Path | None = None
) -> list[str]:
    """Require distinct stems for output prefixes and peer intersection columns."""
    directory = Path(output_directory) if output_directory else Path(".")
    names = [str(directory / Path(path).stem) for path in input_files]
    if len(names) != len(set(names)):
        raise ValueError(
            "Input files produce duplicate output names; ensure their filenames have distinct stems"
        )
    return names


def validate_args(
    parser: argparse.ArgumentParser, args: argparse.Namespace
) -> list[tuple[str, str, str]]:
    """Validate options and pair each workbook with its PED and output prefix."""
    if args.params:
        from .params import has_plot_selection

        try:
            selected = has_plot_selection(args.params)
        except (OSError, ValueError) as error:
            parser.error(str(error))
        if selected:
            if args.plots is not None:
                parser.error(f"Choose either --plots {args.plots} or [plots].include in the --params file.")
            args.plots = "all"
    if args.plots is None:
        args.plots = "none"

    if args.no_reports and args.plots == "none" and not args.plot_programmatic_workflow:
        parser.error("--no-reports and --plots none are mutually exclusive. Use --plots all for figures only")

    if args.panel_filter and not args.panel:
        parser.error("--panel-filter requires --panel PATH")

    if args.phenotype_similarity and args.no_reports:
        parser.error("--phenotype-similarity requires the per-gene workbook, omit --no-reports")

    if ((args.phenotype_permutations is not None and args.phenotype_permutations < 1)
            or (args.phenotype_seed is not None and args.phenotype_seed < 0)):
        parser.error("--phenotype-permutations must be positive and --phenotype-seed nonnegative")
    if args.optimise_mango_aspect_weights is not None:
        if args.optimise_mango_aspect_weights:
            if args.optimise or args.make_go_enrichments or args.make_humap_rwr:
                parser.error("Supply GENES once. Use --optimise GENES --optimise-mango-aspect-weights for both models")
            args.make_go_enrichments = args.optimise_mango_aspect_weights
        if args.optimise_use_cached or not (args.optimise or args.make_go_enrichments):
            parser.error("--optimise-mango-aspect-weights requires a new MANGO search with training genes")
        if args.optimise is None:
            args.optimise = ""

    if args.compare_phenotype_metrics and args.optimise is not None:
        parser.error("--compare-phenotype-metrics and --optimise cannot be used together")
    if args.compare_phenotype_metrics and not args.diagnoses:
        parser.error("--compare-phenotype-metrics requires --diagnoses TSV")
    if args.diagnoses and not args.compare_phenotype_metrics:
        parser.error("--diagnoses requires --compare-phenotype-metrics")
    if not args.phenotype_similarity and (args.phenotype_permutations is not None
            or args.phenotype_seed is not None or args.phenotype_metric or args.compare_phenotype_metrics):
        parser.error("Phenotype scoring options require --phenotype-similarity")
    if args.gencc is not None and args.no_reports:
        parser.error("--gencc requires the per-gene workbook, omit --no-reports")

    if args.gene_hit_rules is not None and args.no_reports:
        parser.error("--gene-hit-rules requires the per-gene workbook, omit --no-reports")

    if args.corum_complexes and (args.optimise is None or args.optimise_use_cached is not None):
        parser.error("--corum-complexes requires a new --optimise run")
    if args.optimise_humap_rwr_convergence:
        if (args.optimise is not None or args.optimise_use_cached or args.input or args.ped
                or args.make_go_enrichments or args.make_humap_rwr or args.plot_programmatic_workflow):
            parser.error("Run --optimise-humap-rwr-convergence GENES as a standalone analysis")
        return []
    if args.optimise_use_cached is not None:
        if (args.optimise != "" or args.input or args.ped or args.params
                or args.goa or args.go or args.humap
                or args.make_go_enrichments or args.make_humap_rwr or args.plots == "none"):
            parser.error("--optimise-use-cached FOLDER requires bare --optimise with --plots all and no new inputs")
        return []
    if args.optimise is not None:
        if args.optimise and (args.make_go_enrichments or args.make_humap_rwr):
            parser.error("Use --optimise GENES for both models or --optimise with --make_* gene lists")
        if not (args.optimise or args.make_go_enrichments or args.make_humap_rwr):
            parser.error("--optimise requires a gene list or --make_* inputs")

    if args.plot_programmatic_workflow and args.input is None and args.ped is None:
        if (args.plots == "all" or args.panel or args.undiagnosed
                or args.make_go_enrichments or args.make_humap_rwr or args.optimise is not None
                or args.phenotype_similarity or args.gene_hit_rules is not None
                or args.gencc is not None):
            parser.error("analysis options require both --input and --ped")
        return []

    if (args.input is None and args.ped is None
            and (args.optimise is not None or args.make_go_enrichments or args.make_humap_rwr)):
        if args.no_reports and args.optimise is None:
            parser.error("Score generation without workbooks requires report output")
        if args.panel or args.undiagnosed or args.phenotype_similarity or args.gene_hit_rules or args.gencc:
            parser.error("report options require both --input and --ped")
        return []

    missing = [flag for flag, value in (("--input", args.input), ("--ped", args.ped)) if value is None]
    if missing:
        parser.error("the following arguments are required: " + ", ".join(missing))

    try:
        input_files = parse_path_list(args.input, "--input")
        ped_files = parse_path_list(args.ped, "--ped")
        output_names = build_output_names(input_files, args.output)
    except ValueError as error:
        parser.error(str(error))
    if len(input_files) != len(ped_files):
        parser.error(
            f"--input has {len(input_files)} file(s), but --ped has {len(ped_files)}; "
            "provide one PED file for each input in the same order"
        )
    return list(zip(input_files, ped_files, output_names, strict=True))
