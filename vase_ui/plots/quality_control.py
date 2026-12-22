"""Quality-control figures and carrier calls from unformatted VASE worksheets."""

from __future__ import annotations

from collections.abc import Callable, Iterable, Iterator, Mapping, Sequence
from dataclasses import dataclass, field
from pathlib import Path
from typing import TYPE_CHECKING

import numpy as np
import pandas as pd

from ..genotypes import parse_genotype
from ..transcripts import ALT_INDICES, matching_indices
from . import common

if TYPE_CHECKING:
    from matplotlib.backends.backend_pdf import PdfPages
    from matplotlib.figure import Figure


@dataclass
class Carrier:
    """Plot data for a distinct proband–variant pair, including transcript labels."""

    depth: int | None = None
    quality: float | None = None
    balance: float | None = None
    zygosity: str | None = None
    models: set[str] = field(default_factory=set)
    genes: set[str] = field(default_factory=set)


# Worksheet values retain their original types in the (chrom, pos, ref, alts) key.
CarrierCalls = dict[tuple[str, tuple[object, object, object, object]], Carrier]


def carrier_calls(
    dfs: Mapping[str, pd.DataFrame], probands: Iterable[str], detailed: bool = True,
) -> CarrierCalls:
    """Keep one call per proband and variant, using the last usable value of each measure.

    The depth histogram needs only depth. Detailed plots also combine gene and model
    labels across transcripts and retain quality, zygosity and allele balance.
    """
    calls: CarrierCalls = {}
    ids = set(map(str, probands))
    for df in dfs.values():
        samples = [c for c in df if str(c) in ids]
        if not samples or 'FORMAT' not in df or df.empty:
            continue
        gene_column = 'SYMBOL' if 'SYMBOL' in df else 'Gene'
        columns = common.VARIANT + ['FORMAT', gene_column, 'INHERITANCE', ALT_INDICES, *samples]
        rows = df.reindex(columns=columns).itertuples(index=False, name=None)
        for chrom, pos, ref, alts, fmt, symbol, model, annotated, *raw in rows:
            for sample, value in zip(samples, raw):
                genotype = parse_genotype(value, fmt, last_field=True)
                if not matching_indices(genotype.alternate_indices, annotated):
                    continue
                key = (str(sample), (chrom, pos, ref, alts))
                call = calls.get(key)
                if call is None:
                    call = Carrier()
                    calls[key] = call
                if (depth := genotype.depth) is not None:
                    call.depth = depth
                if not detailed:
                    continue
                call.genes.update(common.labels(symbol))
                call.models.update(common.labels(model))
                if (quality := genotype.quality) is not None:
                    call.quality = quality
                if (zygosity := genotype.zygosity) is not None:
                    call.zygosity = zygosity
                if (balance := genotype.allele_balance) is not None:
                    call.balance = balance
    return calls


def carrier_depths(calls: CarrierCalls) -> tuple[list[int], int]:
    """Return usable FORMAT/DP values and the count of carriers without one."""
    depths = [call.depth for call in calls.values() if call.depth is not None]
    return depths, len(calls) - len(depths)


def proband_read_depths(
    dfs: Mapping[str, pd.DataFrame], proband_ids: Iterable[str],
) -> tuple[list[int], int]:
    """Read sample FORMAT/DP before HTML formatting, once per carrier and variant."""
    frames = common.plot_frames(dfs)
    return carrier_depths(carrier_calls(frames, proband_ids, detailed=False))


def plot_read_depths(
    depths: Sequence[int],
    output_prefix: str | Path,
    pdf: PdfPages | None = None,
    *,
    export: Callable[[Figure, str, PdfPages | None], None] = common.save_figure,
) -> None:
    """Plot total read depth for alternate-carrying proband calls."""
    if not depths:
        return

    import matplotlib as mpl
    from matplotlib.figure import Figure
    from matplotlib.ticker import MaxNLocator, StrMethodFormatter

    with mpl.rc_context(common.FIGURE_STYLE):
        fig = Figure(figsize=common.READ_DEPTH_SIZE, facecolor='white')
        fig.text(.055, .91, 'Read depth in probands carrying an alternate allele',
                 weight='bold', fontsize=11)
        median = np.median(depths)
        q1, q3 = np.percentile(depths, [25, 75])
        fig.text(.055, .845, f'{len(depths):,} proband–variant calls     ·     '
                 f'Median {median:,.1f}×     ·     Interquartile range {q1:,.1f}–{q3:,.1f}×')
        ax = fig.add_axes([.145, .165, .815, .605])
        # Integer bin edges keep equal depths together and bound rendering work.
        maximum = max(depths)
        width = maximum // 60 + 1
        edges = np.arange(0, maximum + width + 1, width) - .5
        ax.hist(depths, bins=edges, color=common.TEAL, edgecolor='white', linewidth=.35)
        ax.axvline(median, color=common.MEDIAN_COLOR, lw=1.4, ls='--', label='Median')
        ax.legend(frameon=False, loc='lower right', bbox_to_anchor=(1, 1),
                  borderaxespad=0, borderpad=.25)
        ax.set_xlim(edges[0], edges[-1])
        ax.set_xlabel('Read depth (×)', color=common.INK)
        ax.set_ylabel('Proband–variant calls', color=common.INK)
        ax.set_axisbelow(True)
        ax.grid(axis='y', color='#dce5eb', linewidth=.6)
        ax.spines[['top', 'right']].set_visible(False)
        ax.spines[['bottom', 'left']].set_color(common.SPINE_COLOR)
        ax.tick_params(colors=common.INK)
        for axis in (ax.xaxis, ax.yaxis):
            axis.set_major_locator(MaxNLocator(nbins=6, integer=True))
            axis.set_major_formatter(StrMethodFormatter('{x:,.0f}'))
        export(fig, f'{output_prefix}_read_depth', pdf)


def variant_quality(values: np.ndarray, plot_params=None) -> Figure | None:
    """Bin variant QUAL scores, capping only the plotted values."""
    values = np.asarray(values, dtype=float)
    values = values[np.isfinite(values) & (values >= 0)]
    if not len(values):
        return None

    from matplotlib.ticker import MaxNLocator, StrMethodFormatter

    from ..params import load_params
    settings = plot_params or load_params()["plots"]
    cap = settings["variant_quality_cap"]
    width = settings["variant_quality_bin_width"]
    capped = np.count_nonzero(values > cap)
    count = '1 variant' if len(values) == 1 else f'{len(values):,} variants'
    note = f'{count}   ·   Median {np.median(values):,.4g}   ·   Bins of {width}'
    if capped:
        note += f'   ·   {capped:,} above {cap:,} in final bin'
    fig, ax = common.panel('Variant quality', note)
    counts, edges = np.histogram(np.minimum(values, cap), bins=np.append(np.arange(0, cap, width), cap))
    # A single filled path keeps the 2,000 narrow bins visible in vector exports.
    ax.stairs(counts, edges, fill=True, facecolor=common.TEAL, edgecolor=common.TEAL, lw=.25)
    ax.set(xlim=(0, cap), xlabel='QUAL', ylabel='Variants')
    ax.xaxis.set_major_formatter(StrMethodFormatter('{x:,.0f}'))
    ax.yaxis.set_major_locator(MaxNLocator(integer=True))
    ax.grid(axis='y', color=common.GRID_COLOR, lw=.6)
    return fig


def quality_figures(
    qualities: list[float], balances: list[float], paired: list[tuple[int, float]],
) -> Iterator[tuple[str, str, Figure | None]]:
    """Yield the remaining carrier quality plots in their PDF page order."""
    yield common.QC, 'genotype_quality', common.histogram(
        qualities, 'Genotype quality', 'GQ', 'Carrier calls'
    )
    balance = common.histogram(
        balances, 'Allele balance in REF/ALT heterozygotes',
        'Alternate allele fraction', 'Carrier calls', bins=np.linspace(0, 1, 41),
    )
    if balance is not None:
        ax = balance.axes[0]
        ax.set_xlim(0, 1)
        ax.axvline(.5, color=common.MEDIAN_COLOR, ls='--', lw=1.2, label='Equal balance')
    yield common.QC, 'allele_balance', balance
    if paired:
        fig, ax = common.panel('Read depth and allele balance', f'{len(paired):,} REF/ALT heterozygous calls')
        x, y = zip(*paired)
        mesh = ax.hexbin(x, y, gridsize=38, mincnt=1, bins='log', vmin=1, cmap='viridis',
                         extent=(0, max(1, max(x)) * 1.03, 0, 1))
        ax.set(xlabel='Read depth (×)', ylabel='Alternate allele fraction', ylim=(-.03, 1.03))
        ax.axhline(.5, color=common.MEDIAN_COLOR, ls='--', lw=1.2, label='Equal balance')
        peak = int(mesh.get_array().max())
        if peak > 1:
            ticks = np.unique(np.geomspace(1, peak, 5).round().astype(int))
            bar = fig.colorbar(mesh, ax=ax, label='Calls per hexagon', ticks=ticks, format='{x:,.0f}')
            bar.minorticks_off()
        yield common.QC, 'depth_vs_balance', fig
