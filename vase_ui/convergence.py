"""Paired outer-fold sensitivity analysis for the hu.MAP RWR solver."""

from time import perf_counter

import numpy as np
import pandas as pd
from scipy.stats import rankdata

from .humap import Humap, ConvergenceError
from .optimise import splits
from .scoring import Seeds, read_genes


def ranking(scores, relevant):
    """Fractional membership for ties at K and threshold-based average precision."""
    k = min(10, len(scores))
    cutoff = np.partition(scores, -k)[-k]
    top = (scores > cutoff).astype(float)
    tied = scores == cutoff
    top[tied] = (k - top.sum()) / tied.sum()
    hits = top[relevant].sum()
    positive = scores[relevant]
    precision = (rankdata(-positive, method="max") /
                 rankdata(-scores, method="max")[relevant])
    return top, rankdata(scores), dict(precision_at_10=hits / k, recall_at_10=hits / len(positive),
                                       average_precision=precision.mean())


def fold_rows(model, weights, held, settings):
    candidates = weights == 0
    relevant = np.isin(np.flatnonzero(candidates), held)
    trials = [("tolerance", t, 1000) for t in (1e-10, 1e-8, 1e-6, 1e-5, 1e-4, 1e-3, 1e-2)]
    trials.extend(("max_iterations", 1e-6, n) for n in (10, 25, 50, 100, 200, 500, 1000))
    reference = None
    model.operator(settings)  # Exclude network construction from solver timings.
    for i, (sweep, tolerance, cap) in enumerate(trials):
        trial = dict(settings, tolerance=tolerance, max_iterations=cap)
        row = dict(sweep=sweep, tolerance=tolerance, max_iterations=cap)
        start = perf_counter()
        try:
            scores = model.score(weights, trial)
        except ConvergenceError:
            scores = None
        row.update(seconds=perf_counter() - start, iterations=model.last_iterations,
                   converged=scores is not None)
        if scores is not None:
            top, ranks, metrics = ranking(scores[candidates], relevant)
            row.update(metrics)
            if i == 0:
                reference = top, ranks
            if reference is not None:
                ref_top, ref_ranks = reference
                row["overlap_at_10"] = np.minimum(top, ref_top).sum() / top.sum()
                if np.ptp(ranks) and np.ptp(ref_ranks):
                    row["spearman"] = np.corrcoef(ranks, ref_ranks)[0, 1]
        yield row


def analyse(path, params, root, offline, plots):
    model = Humap(params["references"]["humap"])
    seeds = Seeds(read_genes(path, offline=offline), model.keys, model.missing_status)
    if len(seeds.indices) < 2:
        raise ValueError("Convergence analysis requires at least two mapped accessions")
    config = params["optimisation"]
    folds = splits(seeds.indices, config["outer_folds"], np.random.default_rng(config["random_seed"]))
    rows = []
    for fold, (train, held) in enumerate(folds, 1):
        for row in fold_rows(model, seeds.training(train), held, params["humap"]):
            rows.append(dict(fold=fold, held=",".join(model.keys[j] for j in held), **row))
    data = pd.DataFrame(rows)
    summary = data.drop(columns=["fold", "held"]).groupby(
        ["sweep", "tolerance", "max_iterations"], as_index=False).mean()
    summary.rename(columns={"converged": "convergence_rate"}, inplace=True)
    root.mkdir(parents=True, exist_ok=True)
    data.to_csv(root / "folds.tsv", sep="\t", index=False)
    summary.to_csv(root / "summary.tsv", sep="\t", index=False)
    if plots:
        plot(summary, root)


def plot(summary, root):
    from matplotlib.figure import Figure

    fig = Figure(figsize=(10, 10), constrained_layout=True)
    axes = fig.subplots(5, 2, sharex="col")
    for column, sweep in enumerate(("tolerance", "max_iterations")):
        frame = summary[summary.sweep == sweep]
        for ax, fields in zip(axes[:, column], [
                ("average_precision", "precision_at_10", "recall_at_10"),
                ("spearman", "overlap_at_10"), ("iterations",), ("seconds",), ("convergence_rate",)]):
            for field in fields:
                if field in frame:
                    ax.semilogx(frame[sweep], frame[field], "o-", label=field.replace("_", " "))
            if ax.lines:
                ax.legend(fontsize=8)
            else:
                ax.set_title("No usable scores")
        axes[-1, column].set_xlabel(sweep.replace("_", " "))
    fig.savefig(root / "convergence.pdf")
