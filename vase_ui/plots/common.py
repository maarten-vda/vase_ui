"""Shared plot inputs, publication styling and file exports.

Matplotlib is imported only when a figure or book is requested.
"""

from __future__ import annotations

from collections.abc import Mapping, Sequence
from pathlib import Path
import re
from typing import TYPE_CHECKING

import numpy as np
import pandas as pd

from ..reference_data import normalize_chromosome

if TYPE_CHECKING:
    from matplotlib.axes import Axes
    from matplotlib.backends.backend_pdf import PdfPages
    from matplotlib.figure import Figure


VARIANT = ['chrom', 'pos', 'ref', 'alts']
QC = 'quality_control'
CHAR = 'variant_characteristics'
PRED = 'pathogenicity'
FREQ = 'population_frequency'
COHORT = 'cohort_statistics'
DISCOVERY = 'gene_discovery'
CATEGORIES = (QC, CHAR, PRED, FREQ, COHORT, DISCOVERY)
INK, TEAL = '#203344', '#126b7b'
COLORS = [TEAL, '#ef963c', '#605298', '#69ae91', '#c44e60', '#587bb6', '#957b52']
# Keep equivalent pie-chart classes recognisable when their frequency ranks change.
CLASS_COLORS = {
    'SNV': TEAL, 'Deletion': '#e69f00', 'Insertion': '#cc79a7', 'Other': '#999999',
    'Heterozygous': TEAL, 'Homozygous alternate': '#e69f00', 'Haploid alternate': '#cc79a7',
}


DPI = 600
EXPORT_FORMATS = ('svg', 'pdf', 'png')
FIGURE_STYLE = {
    'font.family': 'DejaVu Sans',
    'font.size': 8,
    'text.color': INK,
    'svg.fonttype': 'none',
    'pdf.fonttype': 42,
}
PANEL_SIZE = (6.6, 3.8)
IDEOGRAM_SIZE = (180 / 25.4, 6.25)
READ_DEPTH_SIZE = (150 / 25.4, 3.65)
DENSITY_COLORS = ['#edf0f3', '#ffcd85', '#f58045', '#c33253', '#77215d', '#271343']
SPINE_COLOR = '#8194a2'
GRID_COLOR = '#e0e7ed'
MEDIAN_COLOR = '#b43716'


def figure_book(root: Path, stem: str) -> PdfPages:
    """Prepare the full collection and return its multipage PDF context manager."""
    from .presentation import FigureBook

    for subdir in CATEGORIES:
        (root / subdir).mkdir(parents=True, exist_ok=True)
    return FigureBook(root / f'{stem}_visualisations.pdf')


def save_figure(fig: Figure, prefix: str | Path, pdf: PdfPages | None = None) -> None:
    """Append a page when requested and write all individual exports."""
    if pdf is not None:
        pdf.savefig(fig, dpi=DPI)
    for extension in EXPORT_FORMATS:
        fig.savefig(f"{prefix}.{extension}", dpi=DPI)


def plot_frames(dfs: Mapping[str, pd.DataFrame]) -> dict[str, pd.DataFrame]:
    """Normalize chromosome identifiers without copying wide annotation tables."""
    frames = {}
    for name, df in dfs.items():
        if not df.empty:
            frames[name] = df.copy(deep=False)
            frames[name]['chrom'] = df['chrom'].map(normalize_chromosome)
    return frames


def labels(value: object) -> set[str]:
    """Split a VASE annotation into its distinct, non-missing labels."""
    if pd.isna(value):
        return set()
    parts = (part.strip() for part in re.split('[&,|]', str(value)))
    return {part for part in parts if part not in ('', '.', '-')}


def panel(
    title: str, note: str, height: float = PANEL_SIZE[1], left: float = .15,
) -> tuple[Figure, Axes]:
    """Create a consistently sized panel with a title, note and plotting axes."""
    from matplotlib.figure import Figure

    fig = Figure(figsize=(PANEL_SIZE[0], height), facecolor='white')
    fig.text(.045, 1 - .32 / height, title, fontsize=12, weight='bold')
    fig.text(.045, 1 - .56 / height, note, fontsize=8)
    ax = fig.add_axes([left, .57 / height, .95 - left, 1 - 1.37 / height])
    ax.spines[['top', 'right']].set_visible(False)
    ax.spines[['left', 'bottom']].set_color(SPINE_COLOR)
    ax.tick_params(colors=INK)
    ax.set_axisbelow(True)
    return fig, ax


def histogram(
    values: Sequence[float] | np.ndarray,
    title: str,
    xlabel: str,
    unit: str = 'Variants',
    log: bool = False,
    note: str | None = None,
    bins: np.ndarray | None = None,
) -> Figure | None:
    """Plot finite values, preserving the zero-only frequency panel."""
    values = np.asarray(values, dtype=float)
    values = values[np.isfinite(values)]
    if not len(values):
        return None

    from matplotlib.ticker import MaxNLocator

    count = '1 observation' if len(values) == 1 else f'{len(values):,} observations'
    fig, ax = panel(title, note or f'{count}   ·   Median {np.median(values):,.4g}')
    if log:
        values = values[values > 0]
        if not len(values):
            ax.set_axis_off()
            ax.text(.5, .5, 'All recorded frequencies are zero', ha='center', transform=ax.transAxes)
            return fig
        edges = np.geomspace(10 ** min(-1, np.floor(np.log10(values.min()))), 1, 36)
        ax.set_xscale('log')
    elif bins is not None:
        edges = bins
    elif np.all(values == np.floor(values)) and np.ptp(values) <= 60:
        edges = np.arange(values.min(), values.max() + 2) - .5
        if np.ptp(values) <= 10:
            ax.set_xticks(edges[:-1] + .5)
    else:
        edges = min(50, max(5, int(np.sqrt(len(values)))))
    ax.hist(values, bins=edges, color=TEAL, edgecolor='white', lw=.35)
    ax.yaxis.set_major_locator(MaxNLocator(integer=True))
    ax.grid(axis='y', color=GRID_COLOR, lw=.6)
    ax.set(xlabel=xlabel, ylabel=unit)
    return fig


def categories(
    counts: Mapping[str, float],
    title: str,
    unit: str = 'Variants',
    pie: bool = False,
    limit: int = 20,
    *,
    wrap_labels: bool = False,
) -> Figure | None:
    """Plot ranked categories as horizontal bars or a pie with a count legend."""
    if not counts:
        return None
    items = sorted(counts.items(), key=lambda item: (-item[1], item[0]))
    note = '1 category' if len(items) == 1 else f'{len(items):,} categories'
    if len(items) > limit:
        note += f'   ·   Showing the top {limit}'
        items = items[:limit]
    names, values = zip(*items)
    names = [str(n).replace('_', ' ') for n in names]
    if pie:
        total = sum(values)
        fig, ax = panel(title, f'{total:,} {unit.lower()}', left=.04)
        ax.set_position([.04, .035, .44, .77])
        colors = [CLASS_COLORS.get(n, COLORS[i % len(COLORS)]) for i, n in enumerate(names)]
        wedges, _ = ax.pie(values, colors=colors, wedgeprops={'edgecolor': 'white', 'linewidth': 1})
        legend = [f'{n}   {v:,} ({v / total:.1%})' for n, v in zip(names, values)]
        ax.legend(wedges, legend, frameon=False, loc='center left', bbox_to_anchor=(1, .5))
    else:
        from textwrap import fill

        from matplotlib.ticker import MaxNLocator

        wrap_labels = wrap_labels or any(len(n) > 33 for n in names)
        if wrap_labels:
            # ClinVar terms can share a long prefix. Keep the distinguishing text visible.
            names = [fill(n, width=31) for n in names]
            lines = np.array([1 + n.count('\n') for n in names])
            positions = lines.cumsum() - lines / 2
            line_count = lines.sum()
        else:
            positions = range(len(names))
            line_count = len(names)
        fig, ax = panel(title, note, height=max(3, 1.65 + .25 * line_count), left=.405)
        ax.barh(positions, values, color=TEAL, height=.7)
        ax.set_yticks(positions, names)
        if wrap_labels:
            ax.set_ylim(0, line_count)
        ax.invert_yaxis()
        ax.xaxis.set_major_locator(MaxNLocator(integer=True, nbins=5))
        ax.grid(axis='x', color=GRID_COLOR, lw=.6)
        ax.set_xlabel(unit)
    return fig
