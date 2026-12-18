"""Per-variant predictor, quality and population frequency distributions."""

from __future__ import annotations

from collections.abc import Iterator
from typing import TYPE_CHECKING

import numpy as np
import pandas as pd

from ..predictors import SCORES, numbers, score_table
from .common import COLORS, FREQ, GRID_COLOR, INK, PRED, QC, SPINE_COLOR, histogram, panel
from .quality_control import variant_quality

if TYPE_CHECKING:
    from matplotlib.figure import Figure


def correlation(scores: pd.DataFrame) -> Figure | None:
    """Plot Spearman correlations for predictor pairs with at least three shared variants."""
    scores = scores.drop(columns=["QUAL", "gnomAD exomes", "gnomAD genomes"], errors="ignore")
    matrix = scores.corr(method="spearman", min_periods=3)
    matrix = matrix.dropna(how="all").dropna(axis=1, how="all")
    if len(matrix) < 2 or matrix.count().max() < 2:
        return None
    fig, ax = panel(
        "Predictor correlations",
        "Spearman ρ   ·   Pairwise complete variants (minimum 3)   ·   "
        "Blank cells lack data or variation",
        5.8,
        .2,
    )
    ax.set_position([.21, .205, .61, .635])
    image = ax.imshow(matrix, cmap="RdBu_r", vmin=-1, vmax=1)
    ax.set_xticks(range(len(matrix)), matrix.columns, rotation=45, ha="right")
    ax.set_yticks(range(len(matrix)), matrix.columns)
    for (i, j), r in np.ndenumerate(matrix.to_numpy()):
        if np.isfinite(r):
            ax.text(
                j, i, f"{r:.2f}", ha="center", va="center", fontsize=7,
                color="white" if abs(r) > .55 else INK,
            )
    fig.colorbar(image, ax=ax, fraction=.05, pad=.05)
    return fig


def frequency_figure(name: str, values: np.ndarray, missing: int) -> Figure | None:
    """Count missing frequencies as zero alongside recorded zeroes."""
    from matplotlib.ticker import MaxNLocator

    if missing:
        values = np.pad(values, (0, missing))
    zeros = np.count_nonzero(values == 0)
    note = (
        f"{len(values):,} variants   ·   "
        f"{zeros:,} with AF = 0 (including {missing:,} missing)"
    )
    fig = histogram(values, name, "Allele frequency (log scale)", log=True, note=note)
    if fig is None:
        return None
    positive = fig.axes[0]
    p = positive.get_position()
    positive.set_position([.27, p.y0, p.x1 - .27, p.height])
    positive.set_ylabel("")
    positive.tick_params(axis="y", left=False, labelleft=False)
    positive.spines["left"].set_visible(False)
    zero = fig.add_axes([p.x0, p.y0, .09, p.height], sharey=positive)
    zero.bar(0, zeros, width=.7, color=COLORS[1], hatch="//", edgecolor="white")
    zero.set(xlim=(-.6, .6), ylabel="Variants")
    zero.set_xticks([0], ["Zero"])
    zero.yaxis.set_major_locator(MaxNLocator(integer=True))
    zero.spines[["top", "right"]].set_visible(False)
    zero.spines[["left", "bottom"]].set_color(SPINE_COLOR)
    zero.set_axisbelow(True)
    zero.grid(axis="y", color=GRID_COLOR, lw=.6)
    return fig


def score_figures(
    scores: pd.DataFrame, n_variants: int, completeness: dict[str, float], plot_params=None
) -> Iterator[tuple[str, str, Figure | None]]:
    """Yield score distributions and correlations, recording coverage across all variants."""
    for name, series in scores.items():
        values = series.dropna().to_numpy()
        completeness[name] = 100 * len(values) / n_variants
        slug = name.lower().replace(" ", "_").replace("-", "_")
        if name.startswith("gnomAD"):
            yield FREQ, slug, frequency_figure(name, values, n_variants - len(values))
        elif name == "QUAL":
            yield QC, slug, variant_quality(values, plot_params)
        else:
            yield PRED, slug, histogram(values, name, "Score")
    yield PRED, "predictor_correlation", correlation(scores)
