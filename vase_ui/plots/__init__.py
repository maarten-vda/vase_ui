"""Visualisations of VASE variant and cohort data."""

from __future__ import annotations

from collections.abc import Callable, Collection, Mapping
from contextlib import nullcontext
from pathlib import Path
from typing import TYPE_CHECKING

if TYPE_CHECKING:
    from matplotlib.backends.backend_pdf import PdfPages
    from matplotlib.figure import Figure
    import pandas as pd


def generate_plots(
    dfs: Mapping[str, pd.DataFrame],
    probands: Collection[str],
    output_name: str | Path,
    mode: str,
    *,
    export: Callable[[Figure, str | Path, PdfPages | None], None] | None = None,
) -> None:
    """Render filtered worksheets before transcript rows are grouped for reports.

    Basic mode exports density and depth beside the output prefix. Full mode
    places every available figure in its category and appends it to the PDF.
    """
    if mode == 'none':
        return

    from . import common

    frames = common.plot_frames(dfs)
    if not frames:
        print(f"No variants available for {output_name}")
        return

    import matplotlib as mpl
    import pandas as pd

    from .ideogram import plot_variant_ideogram
    from .quality_control import carrier_calls, carrier_depths, plot_read_depths

    if export is None:
        export = common.save_figure
    all_plots = mode == 'all'
    calls = carrier_calls(frames, probands, detailed=all_plots)
    depths, missing = carrier_depths(calls)
    print(f"Read depth: {len(depths)} alternate-carrying proband calls with DP, "
          f"{missing} without usable DP")
    variants = pd.concat([df[common.VARIANT] for df in frames.values()], ignore_index=True)

    if all_plots:
        root = Path(f'{output_name}_plots')
        stem = Path(output_name).name
        depth_prefix = root / common.QC / stem
        location_prefix = root / common.CHAR / stem
        book = common.figure_book(root, stem)
    else:
        depth_prefix = location_prefix = output_name
        book = nullcontext()

    with mpl.rc_context(common.FIGURE_STYLE), book as pdf:
        result = plot_variant_ideogram(variants, location_prefix, pdf, export=export)
        duplicates = len(variants) - result['plotted'] - result['skipped']
        print(f"Ideogram: {len(variants)} rows, {result['plotted']} unique variants, "
              f"{duplicates} duplicate rows, {result['skipped']} skipped")
        del variants
        if depths:
            plot_read_depths(depths, depth_prefix, pdf, export=export)
        else:
            print("No read depth histogram generated for this report.")

        if all_plots:
            from .cohort import additional_figures

            for folder, name, fig in additional_figures(frames, calls, probands):
                if fig is not None:
                    export(fig, root / folder / name, pdf)
            print(f"Generated {pdf.get_pagecount()} figures in {root}")
