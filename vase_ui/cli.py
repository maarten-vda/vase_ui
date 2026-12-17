"""Command-line options, workbook and PED pairing, and output paths for VASE UI."""

import argparse
from collections.abc import Iterable
from pathlib import Path


def build_parser() -> argparse.ArgumentParser:
    """Build the parser shared by both Python launchers."""
    parser = argparse.ArgumentParser(description="Generate reports and plots from VASE Excel workbooks.")
    parser.add_argument(
        "--input", required=True, help="Comma-separated paths to input VASE report Excel files"
    )
    parser.add_argument(
        "--output", metavar="OUTPUT_DIR",
        help="Directory for generated files (defaults to the current directory)",
    )
    parser.add_argument(
        "--panel", action="store_true", default=None, help="Filter by the built-in gene panel"
    )
    parser.add_argument("--panel_path", help="Path to a custom gene panel (one symbol per line)")
    parser.add_argument(
        "--undiagnosed", help="Path to a list of undiagnosed family IDs matching the PED file"
    )
    parser.add_argument("--go_scores", help="Path to an existing GO enrichment scores TSV file")
    parser.add_argument(
        "--make_go_enrichments", metavar="INPUT_TSV",
        help="Generate GO enrichment scores from this gene/proband count TSV using the bundled GO data",
    )
    parser.add_argument(
        "--ped", required=True, help="Comma-separated PED paths, in the same order as --input"
    )
    parser.add_argument(
        "--plots", choices=("none", "basic", "all"), default="basic",
        help="none disables figures, basic draws density and read depth (default), "
             "all adds cohort figures and a combined PDF",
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
    if args.no_reports and args.plots == "none":
        parser.error("--no-reports and --plots none are mutually exclusive")

    if args.go_scores and args.make_go_enrichments:
        parser.error("--go_scores and --make_go_enrichments cannot be used together")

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
    if args.output:
        Path(args.output).mkdir(parents=True, exist_ok=True)

    if args.panel and args.panel_path:
        parser.error(
            "Cannot use both --panel and --panel_path. Use --panel to filter by default gene panel "
            "or provide a custom panel with --panel_path."
        )

    return list(zip(input_files, ped_files, output_names, strict=True))
