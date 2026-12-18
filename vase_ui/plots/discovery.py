"""Descriptive gene recurrence and validation of GO similarity and hu.MAP diffusion."""

from collections import defaultdict
from textwrap import fill

from matplotlib.patches import Rectangle
from matplotlib.ticker import MaxNLocator
import numpy as np
import pandas as pd

from ..gene_statistics import gene_carriers
from ..go_validation import mean_go_score, recovery_curve
from ..models import VaseReport
from ..reference_data import load_gene_map
from . import common


def gene_recurrence(carriers):
    """Collapse coinciding points without jittering discrete family and site counts."""
    groups = defaultdict(list)
    for gene, data in carriers.items():
        if data.families:
            groups[len(data.families), len(data.sites)].append(gene)
    if not groups:
        return None
    total = sum(map(len, groups.values()))
    summary = f"{total:,} gene{'s' if total != 1 else ''} with affected carriers"
    if len(groups) < total:
        summary += "   ·   Larger circles represent more genes at the same counts"
    fig, ax = common.panel("Gene recurrence", summary)
    x, y = zip(*groups)
    ax.scatter(x, y, s=[28 + 55 * np.log2(len(g)) for g in groups.values()],
               color=common.TEAL, alpha=.8, edgecolors="white", linewidths=.5)
    xmax, ymax = max(x), max(y)
    ax.set(xlabel="Families with affected carriers", ylabel="Distinct reported sites",
           xlim=(.35, xmax + max(1, xmax * .24)), ylim=(.35, ymax + max(.65, ymax * .12)))
    for axis in (ax.xaxis, ax.yaxis):
        axis.set_major_locator(MaxNLocator(integer=True, nbins=7))
    ax.grid(color=common.GRID_COLOR, lw=.55)
    # Label only separated, unambiguous points among the most recurrent genes.
    labelled = []
    for (nx, ny), names in sorted(groups.items(), reverse=True):
        if len(names) != 1 or any(abs(ny - old) < .1 * ymax for old in labelled):
            continue
        ax.annotate(names[0], (nx, ny), xytext=(6, 0), textcoords="offset points",
                    va="center", fontsize=7.5, style="italic")
        labelled.append(ny)
        if len(labelled) == 4:
            break
    return fig


def filter_stages(report, carriers):
    """Audit the actual selection steps, ending with a descriptive recurrence subset."""
    stages = []
    if report.n_input_genes is not None:
        stages.append(("Genes in VASE input", report.n_input_genes))
        stages.append(("Genes retained by panel", len(carriers)))
    else:
        stages.append(("Genes in VASE input", len(carriers)))
    eligible = [gene.families for gene in carriers.values() if gene.families]
    stages.append(("At least one affected carrier", len(eligible)))
    selected = report.options.undiagnosed_ids
    if selected is not None:
        selected = set(selected)
        eligible = [families & selected for families in eligible if not families.isdisjoint(selected)]
        stages.append(("Carrier in an undiagnosed family", len(eligible)))
    stages.append(("Carriers in at least two families", sum(len(f) >= 2 for f in eligible)))
    return stages


def candidate_filtering(stages):
    fig, ax = common.panel("Candidate gene filtering", "Distinct genes remaining at each step",
                           height=1.26 + .75 * len(stages))
    ax.set_position([.04, .045, .92, .70 if len(stages) < 4 else .76])
    ax.set(xlim=(0, 1), ylim=(len(stages) - .5, -.5))
    ax.set_axis_off()
    for i, (label, count) in enumerate(stages):
        last = i == len(stages) - 1
        bg, ink = (common.TEAL, "white") if last else ("#e7f3f3", common.INK)
        ax.add_patch(Rectangle((.045, i - .31), .91, .62, facecolor=bg))
        ax.text(.08, i, label, va="center", color=ink, fontsize=9)
        ax.text(.92, i, f"{count:,}", ha="right", va="center", color=ink, weight="bold", fontsize=10)
        if i:
            ax.annotate("", (.5, i - .30), (.5, i - .70),
                        arrowprops=dict(arrowstyle="-|>", color=common.TEAL, lw=1.1))
    return fig


def _ranked_bars(items, title, note, xlabel, *, fractional=False):
    """Fit long ontology labels without cutting off their distinguishing words."""
    labels, scores = zip(*items)
    wrapped = [fill(str(name), width=32) for name in labels]
    lines = np.array([name.count("\n") + 1 for name in wrapped])
    fig, ax = common.panel(title, note, height=max(3, 1.55 + .207 * lines.sum()),
                           left=.26 if fractional else .45)
    positions = lines.cumsum() - lines / 2
    bars = ax.barh(positions, scores, height=.68, color=common.TEAL)
    ax.set_yticks(positions, wrapped, fontsize=8, style="italic" if fractional else "normal")
    ax.set(ylim=(lines.sum(), 0), xlabel=xlabel)
    ax.grid(axis="x", color=common.GRID_COLOR, lw=.6)
    if fractional:
        ax.set(xlim=(0, 1.12), xticks=np.linspace(0, 1, 6))
    else:
        ax.set_xlim(0, max(scores) * 1.25)
        ax.xaxis.set_major_locator(MaxNLocator(integer=True, nbins=5))
    ax.bar_label(bars, fmt="%.3f" if fractional else "%.0f", padding=3, fontsize=7)
    return fig


def _ranked_genes(report, genes, scores, *, humap=False):
    if scores is None:
        return []
    mapping = load_gene_map()
    # Resolve standard accession annotations locally, including in plots-only mode.
    lookup = {gene: mapping.get(gene) for gene in genes}
    for frame in report.families.values():
        if "SYMBOL" not in frame:
            continue
        for column in ("SWISSPROT", "TREMBL"):
            if column in frame:
                for gene, key in frame[["SYMBOL", column]].dropna().itertuples(index=False, name=None):
                    if not lookup.get(gene):
                        lookup[gene] = str(key).split(".")[0]
    rows = scores.drop_duplicates("Key").set_index("Key")
    means = []
    for gene, key in lookup.items():
        if key not in rows.index:
            continue
        if humap:
            if rows.at[key, "humap_is_seed"]:
                continue
            mean = rows.at[key, "humap_score_norm"]
        elif "mean_go_enrichment" in rows:
            mean = rows.at[key, "mean_go_enrichment"]
        else:
            mean = mean_go_score(*(rows.at[key, f"{a}_enrichment_norm"] for a in "FPC"))
        if pd.notna(mean):
            means.append((gene, mean))
    return sorted(means, key=lambda pair: (-pair[1], pair[0]))


def held_out_genes(evaluated, limit, label):
    top = evaluated.sort_values(["rank_percent", "Gene"]).head(limit)
    fig, ax = common.panel(f"{label} recovery of held-out genes",
                           f"Best {len(top)} of {len(evaluated)} evaluated   ·   "
                           "Bars span tied ranks   ·   Lower is better",
                           height=max(3, 1.65 + .245 * len(top)), left=.24)
    y = np.arange(len(top))
    ax.hlines(y, 100 * top.rank_min / top.n_candidates, 100 * top.rank_max / top.n_candidates,
              color="#87babc", lw=3)
    ax.scatter(top.rank_percent, y, color=common.TEAL, s=23, zorder=3)
    ax.set_yticks(y, top.Gene, style="italic", fontsize=8)
    ax.set(xlim=(-2, 102), ylim=(len(top) - .4, -.6), xlabel="Rank from the top of the candidate list (%)")
    ax.grid(axis="x", color=common.GRID_COLOR, lw=.6)
    return fig


def validation_curve(evaluated, thresholds, label):
    cutoffs = np.arange(101)
    recovery = recovery_curve(evaluated, cutoffs)
    values = recovery_curve(evaluated, np.asarray(thresholds))
    note = "   ·   ".join(f"Top {k:g}% recovered {v:.1f}%" for k, v in zip(thresholds, values))
    fig, ax = common.panel("Leave-one-gene-out validation", note)
    ax.plot(cutoffs, recovery, color=common.TEAL, lw=2, label=label)
    ax.plot([0, 100], [0, 100], color=common.SPINE_COLOR, ls="--", label="Random ranking")
    ax.set(xlim=(0, 100), ylim=(0, 100), xlabel="Top fraction of candidates reviewed (%)",
           ylabel="Held-out genes recovered (%)")
    ax.grid(color=common.GRID_COLOR, lw=.55)
    ax.legend(frameon=False, loc="lower right")
    return fig


def discovery_figures(report: VaseReport, terms: pd.DataFrame | None, validation: pd.DataFrame | None,
                      humap_validation: pd.DataFrame | None = None):
    """Use VASE input rows, like the other plots, and apply no new rarity threshold."""
    folder = common.DISCOVERY
    carriers = gene_carriers(report.families, report.probands)
    yield folder, "gene_recurrence", gene_recurrence(carriers), (
        "Gene recurrence across families. Each point combines genes with the same numbers of "
        "distinct reported sites and families with affected carriers. Circle area increases "
        "logarithmically with the number of overlapping genes."
    )
    stages = filter_stages(report, carriers)
    yield folder, "candidate_filtering", candidate_filtering(stages), (
        f"Candidate selection from {stages[0][1]:,} input gene{'s' if stages[0][1] != 1 else ''}. "
        "Each step counts distinct gene "
        "symbols retained from the previous step. The final recurrence subset is descriptive "
        "and does not restrict the reports."
    )
    options = report.options
    plots = options.params["plots"]
    top_count = plots["top_genes"]
    humap = _ranked_genes(report, carriers, options.humap_scores, humap=True)
    if humap:
        fig = _ranked_bars(humap[:top_count], "Genes with the highest hu.MAP scores",
                           f"{len(humap):,} scored non-seed gene{'s' if len(humap) != 1 else ''} in the report",
                           "hu.MAP RWR percentile", fractional=True)
        yield folder, "humap_top_genes", fig, (
            "Highest network diffusion percentiles among report genes. Training accessions are excluded."
        )
    means = _ranked_genes(report, carriers, options.go_scores)
    if means:
        group = f"{len(means):,} scored gene{'s' if len(means) != 1 else ''} in the report"
        fig = _ranked_bars(means[:top_count], "Genes with the highest GO similarity",
                           f"{group}   ·   Ranked by mean percentile",
                           "Mean GO enrichment", fractional=True)
        yield folder, "go_top_genes", fig, (
            f"Highest mean GO scores among {group}. "
            "The mean uses the configured weights for molecular function, process and component "
            "percentiles. Training genes may appear in this ranking."
        )
    if terms is not None and not terms.empty:
        top = terms.nlargest(plots["top_go_terms"], "Count")
        labels = [(f"{row.GO_Term if pd.notna(row.GO_Term) else row.GO_ID} ({row.aspect})", row.Count)
                  for row in top.itertuples()]
        fig = _ranked_bars(labels, "Most frequent GO terms in the training genes",
                           "F   Molecular function      P   Biological process      C   Cellular component",
                           "Summed proband counts")
        yield folder, "go_top_terms", fig, (
            "Most frequent terms in the GO scoring input. Each gene contributes its proband "
            "count once per distinct term. A proband may contribute to multiple terms."
        )
    thresholds = options.params["validation"]["recovery_thresholds"]
    for name, label, folds in [("go", "GO similarity", validation),
                               ("humap", "hu.MAP RWR", humap_validation)]:
        if folds is None:
            continue
        evaluated = folds[folds["status"].eq("evaluated")]
        if evaluated.empty:
            continue
        held = held_out_genes(evaluated, plots["top_held_out_genes"], label)
        yield folder, f"{name}_held_out_genes", held, (
            f"{label} ranks across {len(evaluated):,} held-out accessions. Dots show midranks among "
            "non-training accessions. Lines show the first and last tied positions."
        )
        yield folder, f"{name}_validation_curve", validation_curve(evaluated, thresholds, label), (
            f"{label} recovery of {len(evaluated):,} held-out accessions. Each fold contributes equally. "
            "Recovery is averaged over possible orders within ties. "
            "The diagonal gives the expectation under random ranking."
        )
