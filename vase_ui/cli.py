"""Command-line options, workbook and PED pairing, and output paths for VASE UI."""

import argparse
from collections.abc import Iterable
from pathlib import Path


def build_parser() -> argparse.ArgumentParser:
    """Build the argument parser for the VASE UI command."""
    parser = argparse.ArgumentParser(description="Generate reports and plots from VASE Excel workbooks.")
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
        help="Compare carrier HPO profiles from a tab-separated participant_id and hpo_id file",
    )
    parser.add_argument(
        "--phenotype-permutations", type=int, default=10000, metavar="N",
        help="Matched permutations per testable gene with --phenotype-similarity (default: 10000)",
    )
    parser.add_argument(
        "--phenotype-seed", type=int, default=0, metavar="N",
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
    parser.add_argument("--go_scores", help="Path to an existing GO enrichment scores TSV file")
    parser.add_argument(
        "--make_go_enrichments", metavar="INPUT_TSV",
        help="Generate go_enrichment_scores.tsv in the output directory from this gene/proband count TSV",
    )
    parser.add_argument(
        "--ped", help="PED paths in the same order as --input (required for analysis)"
    )
    parser.add_argument(
        "--plots", choices=("none", "basic", "all"), default="basic",
        help="none disables data plots, basic draws density and read depth (default), "
             "all adds cohort figures and a combined PDF",
    )
    parser.add_argument(
        "--figure-style", choices=("standard", "publication", "thesis"), default="standard",
        help="Select a figure layout. Publication and thesis add multi-panel figures with --plots all",
    )
    parser.add_argument(
        "--plot-programmatic-workflow", action="store_true",
        help="Write vase_workflow.pdf and a one-page script overview in PDF, SVG and PNG. "
             "Omit --input and --ped to generate just the workflow files.",
    )
    parser.add_argument(
        "--no-reports", action="store_true",
        help="Generate figures only, skipping HTML, Excel and TSV reports",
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
    if args.no_reports and args.plots == "none" and not args.plot_programmatic_workflow:
        parser.error("--no-reports and --plots none are mutually exclusive")

    if args.panel_filter and not args.panel:
        parser.error("--panel-filter requires --panel PATH")

    if args.phenotype_similarity and args.no_reports:
        parser.error("--phenotype-similarity requires the per-gene workbook, omit --no-reports")

    if args.phenotype_permutations < 1 or args.phenotype_seed < 0:
        parser.error("--phenotype-permutations must be positive and --phenotype-seed nonnegative")
    if not args.phenotype_similarity and (args.phenotype_permutations != 10000 or args.phenotype_seed != 0):
        parser.error("--phenotype-permutations and --phenotype-seed require --phenotype-similarity")
    if args.gencc is not None and args.no_reports:
        parser.error("--gencc requires the per-gene workbook, omit --no-reports")

    if args.gene_hit_rules is not None and args.no_reports:
        parser.error("--gene-hit-rules requires the per-gene workbook, omit --no-reports")

    if args.go_scores and args.make_go_enrichments:
        parser.error("--go_scores and --make_go_enrichments cannot be used together")

    if args.plot_programmatic_workflow and args.input is None and args.ped is None:
        if (args.plots == "all" or args.panel or args.undiagnosed or args.go_scores
                or args.make_go_enrichments or args.phenotype_similarity or args.gene_hit_rules is not None
                or args.gencc is not None):
            parser.error("analysis options require both --input and --ped")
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
