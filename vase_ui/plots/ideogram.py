"""GRCh38 variant density in configurable windows."""

from __future__ import annotations

from collections import defaultdict
from collections.abc import Callable
from pathlib import Path
from typing import TYPE_CHECKING
import warnings

import numpy as np
import pandas as pd

from ..params import DEFAULTS
from ..reference_data import GRCH38_LENGTHS, load_centromeres, normalize_chromosome
from . import common

if TYPE_CHECKING:
    from matplotlib.backends.backend_pdf import PdfPages
    from matplotlib.figure import Figure


BIN_BP = DEFAULTS["plots"]["ideogram_bin_bp"]


def variant_density(variant_df: pd.DataFrame, bin_bp=BIN_BP) -> tuple[dict[str, np.ndarray], int]:
    """Bin unique report variants using 1-based, inclusive GRCh38 coordinates."""
    bins = {
        chrom: np.zeros((length + bin_bp - 1) // bin_bp, dtype=int)
        for chrom, length in GRCH38_LENGTHS.items()
    }
    seen = set()
    skip_reasons = defaultdict(int)
    columns = variant_df.reindex(columns=common.VARIANT)
    for chrom, pos, ref, alts in columns.itertuples(index=False, name=None):
        if pd.isna(chrom) or not str(chrom).strip():
            skip_reasons['missing chromosome'] += 1
            continue
        chrom = normalize_chromosome(chrom)
        if chrom not in GRCH38_LENGTHS:
            skip_reasons['unsupported chromosome or contig'] += 1
            continue
        try:
            pos = float(pos)
        except (TypeError, ValueError, OverflowError):
            pos = np.nan
        if not pos.is_integer():
            skip_reasons['missing or non-integer position'] += 1
            continue
        if not 1 <= pos <= GRCH38_LENGTHS[chrom]:
            skip_reasons['position outside GRCh38 chromosome bounds'] += 1
            continue
        ref = '' if pd.isna(ref) else str(ref).strip()
        alts = '' if pd.isna(alts) else ','.join(a.strip() for a in str(alts).split(','))
        position = int(pos)
        key = (chrom, position, ref, alts)
        if key not in seen:
            seen.add(key)
            bins[chrom][(position - 1) // bin_bp] += 1
    skipped = sum(skip_reasons.values())
    if skipped:
        reasons = ', '.join(f'{reason}={count}' for reason, count in skip_reasons.items())
        warnings.warn(f"Skipped {skipped} ideogram rows ({reasons})", stacklevel=2)
    return bins, skipped


def draw_ideogram(
    bins: dict[str, np.ndarray],
    centromeres: dict[str, tuple[int, int]],
    bin_bp=BIN_BP,
) -> Figure:
    """Draw nuclear variant densities and include mitochondrial counts in the summary."""
    from matplotlib.cm import ScalarMappable
    from matplotlib.colors import LinearSegmentedColormap, PowerNorm
    from matplotlib.figure import Figure

    nuclear = [chrom for chrom in bins if chrom != 'MT']
    total = sum(values.sum() for values in bins.values())
    peak = max(1, max(bins[chrom].max() for chrom in nuclear))
    # A square-root scale preserves differences among sparse bins even with hotspots.
    norm = PowerNorm(gamma=.5, vmin=0, vmax=peak)
    cmap = LinearSegmentedColormap.from_list('density', common.DENSITY_COLORS)
    fig = Figure(figsize=common.IDEOGRAM_SIZE, facecolor='white')
    fig.text(.035, .95, 'Genome-wide variant density', fontsize=12, weight='bold')
    summary = f'GRCh38   ·   {total:,} unique variant{"s" if total != 1 else ""}'
    if bins['MT'].sum():
        summary += f"   ·   {bins['MT'].sum():,} MT (count only)"
    fig.text(.035, .91, summary, fontsize=8)

    bar_ax = fig.add_axes([.57, .93, .38, .021])
    ticks = np.unique(np.round(np.linspace(0, np.sqrt(peak), 6) ** 2).astype(int))
    bar = fig.colorbar(ScalarMappable(norm=norm, cmap=cmap), cax=bar_ax,
                       orientation='horizontal', ticks=ticks)
    bar.outline.set_visible(False)
    bar.ax.tick_params(length=2, pad=2, colors=common.INK)
    bar.ax.set_title(f'Unique variants per {bin_bp / 1e6:g} Mb window', fontsize=8, loc='left', pad=5)

    ax = fig.add_axes([.095, .079, .815, .752])
    ax.spines[:].set_visible(False)
    ax.tick_params(length=0, pad=5, colors=common.INK)
    ax.set_axisbelow(True)
    ax.grid(axis='x', color='#d9e1e6', linewidth=.5)
    ax.set(xlim=(0, 250), ylim=(len(nuclear) - .5, -.5))
    ax.set_xticks(range(0, 251, 25))
    ax.set_yticks(range(len(nuclear)), nuclear)
    ax.text(-.025, 1.023, 'Chr', transform=ax.transAxes, ha='right', weight='bold')
    ax.text(0, 1.023, 'Position (Mb)', transform=ax.transAxes, weight='bold')
    ax.text(1.065, 1.023, 'Variants', transform=ax.transAxes, ha='right', weight='bold')
    if centromeres:
        ax.text(.49, 1.023, '▼  Centromere', transform=ax.transAxes)
    for y, chrom in enumerate(nuclear):
        counts = bins[chrom]
        edges = np.arange(len(counts) + 1, dtype=float) * (bin_bp / 1e6)
        edges[-1] = GRCH38_LENGTHS[chrom] / 1e6
        ax.pcolormesh(edges, [y - .30, y + .30], counts[None, :], cmap=cmap, norm=norm)
        if chrom in centromeres:
            midpoint = sum(centromeres[chrom]) / 2e6
            ax.plot(midpoint, y - .43, 'v', ms=3.6, mew=0, color=common.INK, clip_on=False)
        n = counts.sum()
        ax.text(1.065, y, f'{n:,}', transform=ax.get_yaxis_transform(),
                ha='right', va='center', color=common.INK if n else '#768592')
    return fig


def plot_variant_ideogram(
    variant_df: pd.DataFrame,
    output_prefix: str | Path,
    pdf: PdfPages | None = None,
    *,
    bin_bp=BIN_BP,
    export: Callable[[Figure, str, PdfPages | None], None] = common.save_figure,
) -> dict[str, int]:
    """Export the density figure when valid sites exist and report plotted and skipped counts."""
    bins, skipped = variant_density(variant_df, bin_bp)
    total = int(sum(values.sum() for values in bins.values()))
    if total:
        import matplotlib as mpl

        with mpl.rc_context(common.FIGURE_STYLE):
            fig = draw_ideogram(bins, load_centromeres(), bin_bp)
            export(fig, f"{output_prefix}_ideogram", pdf)
    return {'plotted': total, 'skipped': skipped}
