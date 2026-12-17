"""Per-variant predictor, quality and population frequency distributions."""

from __future__ import annotations

from collections.abc import Iterator
import re
from typing import TYPE_CHECKING

import numpy as np
import pandas as pd

from .common import FREQ, INK, PRED, QC, histogram, panel
from .quality_control import variant_quality

if TYPE_CHECKING:
    from matplotlib.figure import Figure


SCORES = {
    "CADD PHRED": ["CADD_PHRED", "CADD_PHRED_score"],
    "AlphaMissense": ["AlphaMissense_score", "AlphaMissense"],
    "REVEL": ["REVEL", "REVEL_score"],
    "SpliceAI": ["SpliceAI_pred_DS_" + k for k in ("AG", "AL", "DG", "DL")],
    "ESM1b": ["ESM1b_score", "ESM1b"],
    "VARITY-R": ["VARITY_R_score", "VARITY_R"],
    "SIFT": ["SIFT", "SIFT_score"],
    "PolyPhen": ["PolyPhen", "PolyPhen_score", "Polyphen2_HVAR_score"],
    "LOEUF": ["LOEUF", "oe_lof_upper"],
    "pLI": ["pLI"],
    "QUAL": ["qual"],
    "gnomAD exomes": ["gnomADe_AF", "gnomAD exomes AF"],
    "gnomAD genomes": ["gnomADg_AF", "gnomAD genomes AF"],
}


def numbers(value: object) -> Iterator[float]:
    """Yield finite scores from delimited values and labels such as deleterious(0.04)."""
    for item in re.split("[&,|]", str(value)):
        if "(" in item:
            item = item.rsplit("(", 1)[1].rstrip(")")
        try:
            number = float(item)
        except ValueError:
            continue
        if np.isfinite(number):
            yield number


def score_table(rows: pd.DataFrame) -> pd.DataFrame:
    """Reduce transcript scores to one value per variant, identified by row index.

    Use the minimum for SIFT, ESM1b and LOEUF and the maximum for other scores.
    Raw SpliceAI records are used only when separate delta score columns are absent.
    """
    columns = {str(c).lower(): c for c in rows}
    result = {}
    for name, aliases in SCORES.items():
        fields = [columns[c.lower()] for c in aliases if c.lower() in columns]
        reducer = min if name in ("SIFT", "ESM1b", "LOEUF") else max
        if fields:
            values = [
                reducer((n for cell in row for n in numbers(cell)), default=np.nan)
                for row in rows[fields].itertuples(index=False, name=None)
            ]
        elif name == "SpliceAI" and "SpliceAI" in rows:
            # Only the four delta scores follow the allele and gene in each record.
            values = [
                max(
                    (
                        n
                        for record in str(cell).split(",")
                        for token in record.split("|")[2:6]
                        for n in numbers(token)
                    ),
                    default=np.nan,
                )
                for cell in rows["SpliceAI"]
            ]
        else:
            continue
        series = pd.Series(values, index=rows.index)
        if name.startswith("gnomAD"):
            series = series.where(series.between(0, 1))
        if series.notna().any():
            grouped = series.groupby(level=0)
            result[name] = grouped.min() if reducer is min else grouped.max()
    return pd.DataFrame(result)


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


def score_figures(
    scores: pd.DataFrame, n_variants: int, completeness: dict[str, float]
) -> Iterator[tuple[str, str, Figure | None]]:
    """Yield score distributions and correlations, recording coverage across all variants."""
    for name, series in scores.items():
        values = series.dropna().to_numpy()
        completeness[name] = 100 * len(values) / n_variants
        slug = name.lower().replace(" ", "_").replace("-", "_")
        if name.startswith("gnomAD"):
            note = (
                f"{len(values):,} annotated variants   ·   "
                f"{np.count_nonzero(values == 0):,} zero frequencies   ·   "
                f"{n_variants - len(values):,} missing"
            )
            yield FREQ, slug, histogram(
                values, name, "Allele frequency (log scale)", log=True, note=note
            )
        elif name == "QUAL":
            yield QC, slug, variant_quality(values)
        else:
            yield PRED, slug, histogram(values, name, "Score")
    yield PRED, "predictor_correlation", correlation(scores)
