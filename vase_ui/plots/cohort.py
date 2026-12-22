"""Cohort summaries and ordered figure generation for full plotting mode."""

from __future__ import annotations

from collections import Counter, defaultdict
from collections.abc import Collection, Iterator, Mapping
from typing import TYPE_CHECKING

import numpy as np
import pandas as pd

from ..params import CARRIER_PLOTS, PLOT_NAMES, VARIANT_PLOTS
from .common import CHAR, COHORT, COLORS, VARIANT, categories, histogram, panel
from .pathogenicity import SCORES, score_figures, score_table
from .quality_control import CarrierCalls, quality_figures
from .variant_characteristics import ANNOTATIONS, variant_figures, zygosity_figure

if TYPE_CHECKING:
    from matplotlib.figure import Figure


def inheritance_stack(by_sample: Mapping[str, Counter[str]]) -> Figure | None:
    """Rank probands by burden, grouping the less common models together."""
    if not any(by_sample.values()):
        return None

    from matplotlib.ticker import MaxNLocator

    models = sum(by_sample.values(), Counter()).most_common(6)
    burdens = {sample: sum(counts.values()) for sample, counts in by_sample.items()}
    samples = sorted(by_sample, key=lambda sample: (-burdens[sample], sample))
    fig, ax = panel('Variants by proband and VASE model',
                    'Probands ranked by variant count   ·   Multiple models per call grouped together', 4.5)
    ax.set_position([.14, .14, .81, .54])
    bottom = np.zeros(len(samples))
    for i, name in enumerate([m for m, _ in models] + ['Other models']):
        if i == len(models):
            heights = [burdens[s] - bottom[j] for j, s in enumerate(samples)]
        else:
            heights = [by_sample[s][name] for s in samples]
        if any(heights):
            ax.bar(np.arange(1, len(samples) + 1), heights, bottom=bottom, width=.92,
                   color=COLORS[i], label=name.replace('_', ' ')[:28], rasterized=len(samples) > 500)
            bottom += heights
    ax.set(xlabel='Proband rank', ylabel='Variants', xlim=(.5, len(samples) + .5))
    if len(samples) <= 10:
        ax.set_xticks(range(1, len(samples) + 1))
    else:
        ax.xaxis.set_major_locator(MaxNLocator(integer=True))
    ax.yaxis.set_major_locator(MaxNLocator(integer=True))
    ax.legend(loc='lower left', bbox_to_anchor=(0, 1), frameon=False, ncol=2, fontsize=7)
    return fig


def carrier_figures(
    dfs: Mapping[str, pd.DataFrame], calls: CarrierCalls, probands: Collection[str],
) -> Iterator[tuple[str, str, Figure | None]]:
    """Summarise carrier calls in one pass, including zero-burden probands in the sheets."""
    present = {str(c) for df in dfs.values() for c in df} & set(map(str, probands))
    by_sample: dict[str, Counter[str]] = {s: Counter() for s in present}
    carriers, zygosity = Counter(), Counter()
    gene_carriers: defaultdict[str, set[str]] = defaultdict(set)
    qualities, balances, paired = [], [], []
    for (sample, variant), call in calls.items():
        carriers[variant] += 1
        for gene in call.genes:
            gene_carriers[gene].add(sample)
        model = 'Multiple models' if len(call.models) > 1 else next(iter(call.models), 'Unannotated')
        by_sample[sample][model] += 1
        if call.zygosity:
            zygosity[call.zygosity] += 1
        if call.quality is not None:
            qualities.append(call.quality)
        if call.balance is not None:
            balances.append(call.balance)
            if call.depth is not None:
                paired.append((call.depth, call.balance))
    yield from quality_figures(qualities, balances, paired)
    yield CHAR, 'zygosity', zygosity_figure(zygosity)
    if calls:
        yield COHORT, 'variants_per_proband', histogram(
            [sum(c.values()) for c in by_sample.values()],
            'Variant burden', 'Variants per proband', 'Probands',
        )
        recurrence = histogram(
            list(carriers.values()), 'Carriers per reported site', 'Carrier probands per site',
            'Sites (log scale)',
        )
        ax = recurrence.axes[0]
        peak = int(max(bar.get_height() for bar in ax.patches))
        ax.set_yscale('log')
        # Leave room below one for singleton bins, with only whole-count labels.
        if peak < 100:
            ax.set_yticks([1, 2, 5, 10, 20, 50, 100])
        ax.set_ylim(.5, peak * 1.25)
        ax.yaxis.set_major_formatter('{x:,.0f}')
        ax.yaxis.set_minor_formatter('')
        yield COHORT, 'recurrence', recurrence
        yield COHORT, 'top_genes', categories(
            {gene: len(samples) for gene, samples in gene_carriers.items()},
            'Genes by number of carrier probands', 'Distinct probands',
        )
        if any(c.models for c in calls.values()):
            yield COHORT, 'inheritance_by_proband', inheritance_stack(by_sample)


def additional_figures(
    dfs: Mapping[str, pd.DataFrame], calls: CarrierCalls, probands: Collection[str], plot_params=None,
) -> Iterator[tuple[str, str, Figure | None]]:
    """Yield one figure at a time in the order used by the combined PDF."""
    selected = set((plot_params or {}).get("include", PLOT_NAMES))
    if selected & CARRIER_PLOTS:
        yield from carrier_figures(dfs, calls, probands)
    if not selected & VARIANT_PLOTS:
        return

    # Avoid concatenating sparse family-specific sample columns.
    wanted = {s.lower() for aliases in SCORES.values() for s in aliases}
    wanted.update(c.lower() for c in [*VARIANT, *ANNOTATIONS, 'SpliceAI'])
    rows = pd.concat(
        [df[[c for c in df if str(c).lower() in wanted]] for df in dfs.values()],
        ignore_index=True,
    )
    if rows.empty:
        return

    # A shared index keeps transcript labels and predictors on the same variant denominator.
    rows.index = rows.groupby(VARIANT, dropna=False, sort=False).ngroup()
    completeness: dict[str, float] = {}
    yield from variant_figures(rows, completeness)
    yield from score_figures(score_table(rows), rows.index.nunique(dropna=False), completeness, plot_params)
    if completeness:
        fig = categories(
            completeness, 'Annotation completeness', 'Variants annotated (%)', limit=len(completeness)
        )
        fig.axes[0].set_xlim(0, 100)
        yield COHORT, 'annotation_completeness', fig
