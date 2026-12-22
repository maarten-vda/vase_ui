"""Visualisations of VASE variant and cohort data."""

from __future__ import annotations

from collections.abc import Callable, Collection, Iterable, Mapping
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
    figure_style: str = 'standard',
    plot_params=None,
    extra_figures: Iterable[tuple[str, str, Figure | None, str]] | None = None,
) -> list[Path]:
    """Export selected workbook plots and their combined PDF before report grouping."""
    if mode == 'none':
        return []
    if mode != 'all':
        raise ValueError(f"Unknown plot mode {mode!r}")

    from ..params import CARRIER_PLOTS, DISCOVERY_PLOTS, PLOT_NAMES, VARIANT_PLOTS, load_params
    from . import common

    plot_params = plot_params or load_params()["plots"]

    frames = common.plot_frames(dfs)
    if not frames:
        print(f"No variants available for {output_name}")
        return []

    import matplotlib as mpl
    import pandas as pd

    from .ideogram import plot_variant_ideogram
    from .presentation import Plot, Presentation
    from .quality_control import carrier_calls, carrier_depths, plot_read_depths

    if export is None:
        export = common.save_figure
    selected = set(plot_params.get("include", PLOT_NAMES))
    detailed = bool(selected & CARRIER_PLOTS)
    calls = {}
    if detailed or 'read_depth' in selected:
        calls = carrier_calls(frames, probands, detailed=detailed)
    depths, missing = carrier_depths(calls)
    presentation = Presentation(figure_style, missing)
    written = []

    def save(plot: Plot, prefix: str | Path, pdf) -> None:
        Path(f'{prefix}_legend.txt').write_text(plot.legend + '\n', encoding='utf-8')
        if pdf is not None:
            pdf.legend = plot.legend
        export(plot.figure, prefix, pdf)
        written.append(Path(f'{prefix}_legend.txt'))
        if export is common.save_figure:
            written.extend(Path(f'{prefix}.{ext}') for ext in common.EXPORT_FORMATS)

    def save_prefixed(fig: Figure, prefix: str, pdf) -> None:
        name = 'ideogram' if prefix.endswith('_ideogram') else 'read_depth'
        save(presentation.prepare(fig, name), prefix, pdf)

    root = Path(f'{output_name}_plots')
    stem = Path(output_name).name
    style = dict(common.FIGURE_STYLE)
    if figure_style == 'thesis':
        style['font.size'] = 9
    with mpl.rc_context(style), common.figure_book(root, stem) as pdf:
        if 'ideogram' in selected:
            variants = pd.concat([df[common.VARIANT] for df in frames.values()], ignore_index=True)
            result = plot_variant_ideogram(variants, root / common.CHAR / stem, pdf,
                                           export=save_prefixed, bin_bp=plot_params["ideogram_bin_bp"])
            duplicates = len(variants) - result['plotted'] - result['skipped']
            print(f"Ideogram: {len(variants)} rows, {result['plotted']} unique variants, "
                  f"{duplicates} duplicate rows, {result['skipped']} skipped")
            del variants
        if 'read_depth' in selected:
            print(f"Read depth: {len(depths)} alternate-carrying proband calls with DP, "
                  f"{missing} without usable DP")
            if depths:
                plot_read_depths(depths, root / common.QC / stem, pdf, export=save_prefixed)
            else:
                print("No read depth histogram generated for this report.")

        if detailed or selected & VARIANT_PLOTS:
            from .cohort import additional_figures

            for folder, name, fig in additional_figures(frames, calls, probands, plot_params):
                if name in selected and fig is not None:
                    save(presentation.prepare(fig, name), root / folder / name, pdf)
        if selected & DISCOVERY_PLOTS:
            for folder, name, fig, legend in extra_figures or ():
                if name in selected and fig is not None:
                    (root / folder).mkdir(exist_ok=True)
                    save(presentation.prepare(fig, name, legend), root / folder / name, pdf)
        for name, plot in presentation.combined():
            (root / 'multi_panel').mkdir(exist_ok=True)
            save(plot, root / 'multi_panel' / name, pdf)
        print(f"Generated {pdf.get_pagecount()} figures in {root}")
        if pdf.get_pagecount():
            written.append(root / f'{stem}_visualisations.pdf')
    return written
