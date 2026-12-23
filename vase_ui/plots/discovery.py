"""Descriptive gene recurrence and validation of GO similarity and hu.MAP diffusion."""

from collections import defaultdict
from textwrap import fill

from matplotlib.patches import Rectangle
from matplotlib.ticker import MaxNLocator
import numpy as np
import pandas as pd

from ..gene_statistics import gene_carriers
from ..go_validation import ASPECT_NAMES, aspect_folds, mean_go_score, recovery_curve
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
        elif "mean_go_enrichment_norm" in rows:
            mean = rows.at[key, "mean_go_enrichment_norm"]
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
    cutoffs = np.unique(np.r_[np.arange(101), thresholds])
    recovery = recovery_curve(evaluated, cutoffs)
    values = recovery_curve(evaluated, np.asarray(thresholds))
    note = "   ·   ".join(f"Top {k:g}% recovered {v:.1f}%" for k, v in zip(thresholds, values))
    if len(thresholds) > 3:
        note = "Markers show recovery at the configured candidate cutoffs"
    fig, ax = common.panel("Leave-one-gene-out validation", note)
    ax.plot(cutoffs, recovery, color=common.TEAL, lw=2, label=label)
    ax.scatter(thresholds, values, color=common.TEAL, s=12)
    for aspect, folds in aspect_folds(evaluated):
        ax.plot(cutoffs, recovery_curve(folds, cutoffs), lw=1.4, ls="--", label=ASPECT_NAMES[aspect])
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
        label = "MANGO percentile" if "mean_go_enrichment_norm" in options.go_scores else "Mean GO enrichment"
        fig = _ranked_bars(means[:top_count], "Genes with the highest GO similarity",
                           group, label, fractional=True)
        yield folder, "go_top_genes", fig, (
            f"{label} among {group}. The MANGO percentile ranks the weighted mean of molecular "
            "function, biological process and cellular component percentiles over the GO background. "
            "Training genes may appear in this ranking."
        )
    if terms is not None and not terms.empty:
        top = terms.nlargest(plots["top_go_terms"], "Count")
        labels = [(f"{row.GO_Term if pd.notna(row.GO_Term) else row.GO_ID} ({row.aspect})", row.Count)
                  for row in top.itertuples()]
        fig = _ranked_bars(labels, "Most frequent GO terms in the training genes",
                           "F   Molecular function      P   Biological process      C   Cellular component",
                           "Summed training weights")
        yield folder, "go_top_terms", fig, (
            "Most frequent terms in the GO scoring input. Each accession contributes its training "
            "weight once per distinct term."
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


_HPO_LABELS = {
    "jaccard": "Jaccard", "ancestor_jaccard": "Ancestor Jaccard", "simgic": "simGIC",
    "resnik_bma": "Resnik", "lin_bma": "Lin", "jiang_bma": "Jiang–Conrath",
}
_HPO_COLORS = ("#637381", "#009E73", "#0072B2", "#D55E00", "#A34385", "#AC7600")
_CASE, _OTHER = "#bd481d", "#447b9e"


def _hpo_recovery(data):
    from matplotlib.ticker import PercentFormatter

    fig, ax = common.panel("Recovery of causal genes",
                           f"{data[0].profiled:,} profiled diagnoses    ·    Unranked genes count as misses",
                           height=4.3)
    ax.set_position([.13, .16, .82, .51])
    for entry, color, style in zip(data, _HPO_COLORS, ("--", "-.", ":", "-", (0, (5, 2)), (0, (3, 1, 1, 1)))):
        label = f"{_HPO_LABELS[entry.metric]}   {entry.recovery.mean():.3f}"
        ax.step(np.arange(1, 101), entry.recovery, where="post", color=color, lw=1.6,
                linestyle=style, label=label)
    ax.set(xlabel="Genes reviewed per proband (k)", ylabel="Recall at k", xscale="log",
           xlim=(1, 100), ylim=(-.02, 1.03))
    ax.set_xticks([1, 2, 5, 10, 20, 50, 100], labels=["1", "2", "5", "10", "20", "50", "100"])
    ax.yaxis.set_major_formatter(PercentFormatter(1))
    ax.grid(axis="y", color=common.GRID_COLOR)
    ax.legend(ncols=3, fontsize=7.5, loc="lower center", bbox_to_anchor=(.5, 1.02),
              frameon=False, columnspacing=1.3, title="Normalised recovery AUC through rank 100",
              title_fontsize=8)
    return fig


def _rank_violin(ax, ranks, x, color):
    """Smooth on the log-rank scale, retaining single observations and tied groups."""
    values = np.log10(ranks)
    if np.ptp(values) > 0:
        violin = ax.violinplot(values, positions=[x], widths=.36, showextrema=False)
        violin["bodies"][0].set(facecolor=color, edgecolor=color, alpha=.55)
    else:
        ax.scatter(x, values[0], color=color, s=28)
    ax.plot([x - .08, x + .08], [np.median(values)] * 2, lw=2, color=common.INK)


def _hpo_ranks(data):
    from matplotlib.patches import Patch

    fig, ax = common.panel("Gene ranks within diagnosed probands",
                           "Lower ranks are better    ·    Counts below each metric show diagnoses with comparators",
                           height=4.5)
    ax.set_position([.12, .22, .84, .54])
    highest = 1
    labels = []
    for i, entry in enumerate(data):
        name = _HPO_LABELS[entry.metric].replace("Ancestor Jaccard", "Ancestor\nJaccard").replace("–", "–\n")
        labels.append(f"{name}\n{len(entry.causal):,}")
        if entry.causal:
            for offset, values, color in ((-.2, entry.causal, _CASE), (.2, np.concatenate(entry.others), _OTHER)):
                _rank_violin(ax, values, i + offset, color)
                highest = max(highest, np.max(values))
    ticks = [m * 10**i for i in range(1 + int(np.log10(highest))) for m in (1, 2, 5)
             if m * 10**i <= highest]
    ax.set_xticks(range(len(data)), labels, fontsize=8)
    ax.set_yticks(np.log10(ticks), [f"{t:,}" for t in ticks])
    ax.set(xlim=(-.55, len(data) - .45), ylim=(np.log10(highest) + .1, -.1),
           ylabel="Rank (log scale)")
    ax.grid(axis="y", color=common.GRID_COLOR)
    ax.legend(handles=[Patch(color=_CASE, label="Causal gene"), Patch(color=_OTHER, label="Other carried genes")],
              ncols=2, loc="lower center", bbox_to_anchor=(.5, 1.01), frameon=False, fontsize=8)
    return fig


def _hpo_scatter(data):
    from matplotlib.figure import Figure
    from matplotlib.lines import Line2D

    fig = Figure(figsize=(6.6, 5.6))
    fig.text(.045, .94, "Phenotype enrichment by carrier count", fontsize=12, weight="bold")
    axes = fig.subplots(2, 3, sharex=True, sharey=True)
    fig.subplots_adjust(left=.115, right=.965, bottom=.12, top=.79, hspace=.34, wspace=.14)
    for ax, entry in zip(axes.flat, data, strict=True):
        ax.set_title(_HPO_LABELS[entry.metric], fontsize=9, weight="bold")
        ax.set_axisbelow(True)
        ax.spines[["right", "top"]].set_visible(False)
        ax.grid(axis="y", color=common.GRID_COLOR, lw=.6)
        ax.axhline(0, color=common.SPINE_COLOR, linestyle="--", lw=.8)
        ax.xaxis.set_major_locator(MaxNLocator(integer=True, nbins=4))
        for case, color in ((False, _OTHER), (True, _CASE)):
            points = [(n, z) for n, z, known in entry.genes if known == case]
            if points:
                ax.scatter(*zip(*points), color=color, s=16 if case else 8,
                           alpha=.9 if case else .35, linewidths=0, rasterized=len(points) > 3000)
    fig.text(.53, .035, "Phenotyped carrier families per gene", ha="center", fontsize=9)
    fig.text(.025, .46, "Similarity Z-score", rotation=90, va="center", fontsize=9)
    handles = [Line2D([], [], marker="o", ls="", color=color, label=label)
               for color, label in ((_CASE, "Known causal gene"), (_OTHER, "Other carried genes"))]
    fig.legend(handles=handles, loc="upper center", bbox_to_anchor=(.5, .916), frameon=False, ncols=2, fontsize=8)
    return fig


def phenotype_figures(data):
    """Export only comparisons supported by the diagnoses in this workbook."""
    if not data or not data[0].profiled:
        return
    yield common.DISCOVERY, "phenotype_recovery", _hpo_recovery(data), (
        "Causal gene recovery by review budget. Carried genes are ranked by decreasing matched "
        "permutation Z-score with average ranks for ties. AUC is the mean recall at integer cutoffs "
        "1 to 100, equally weighted despite the logarithmic display. Unrankable diagnoses count as misses."
    )
    if any(d.causal for d in data):
        yield common.DISCOVERY, "phenotype_ranks", _hpo_ranks(data), (
            "Within-proband ranks of causal genes and other carried genes with finite Z-scores. "
            "Only probands with both groups contribute. Each proband–gene pair contributes once. "
            "Violin widths show density on the log scale. Bars mark medians and dots mark constant groups. "
            "Other genes are comparators, not confirmed negatives."
        )
    if any(d.genes for d in data):
        yield common.DISCOVERY, "phenotype_enrichment", _hpo_scatter(data), (
            "Each point represents one gene carried by a diagnosed proband. Orange marks genes causal "
            "in at least one such carrier. Z-scores measure the difference between observed and expected "
            "similarity in matched permutation standard deviations. Family counts refer to the full cohort. "
            "Genes without an estimable Z-score are omitted."
        )
