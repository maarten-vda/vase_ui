"""Tune on inner folds, measure retrieval on unseen outer folds, then refit."""

from copy import deepcopy
from itertools import product

import numpy as np
import pandas as pd

from .go_validation import GoModel, recovery_curve
from .humap import ConvergenceError, Humap
from .params import write_params
from .scoring import Seeds, read_genes, retrieval


def partial_auc(folds, limit):
    """Exact normalised area under the piecewise linear tie-aware recovery curve."""
    n = folds["n_candidates"].to_numpy()
    low = (folds["rank_min"].to_numpy() - 1) / n
    high = folds["rank_max"].to_numpy() / n
    width = np.clip(limit - low, 0, high - low)
    area = width ** 2 / (2 * (high - low)) + np.maximum(limit - high, 0)
    return float(area.mean() / limit)


def metrics(folds, params):
    thresholds = params["validation"]["recovery_thresholds"]
    recovery = recovery_curve(folds, np.asarray(thresholds))
    return dict(partial_auc=partial_auc(folds, params["optimisation"]["partial_auc_limit"]),
                median_rank_percent=folds.rank_percent.median(),
                **{f"recovery_top_{cut:g}pct": value for cut, value in zip(thresholds, recovery)})


def splits(indices, count, rng):
    """Reduce the fold count for small panels, always retaining training examples."""
    for held in np.array_split(rng.permutation(indices), min(count, len(indices))):
        yield np.setdiff1d(indices, held), held


def grid(settings):
    # Group trials sharing the expensive operator or GO aspect ranks.
    names = (["minimum_interaction_score", "degree_exponent", "alpha", "tolerance", "max_iterations"]
             if "alpha" in settings else ["frequency_exponent", "annotation_exponent", "aspect_weights"])
    return [dict(zip(names, values)) for values in product(*(settings[k] for k in names))]


def search(model, seeds, indices, trials, params, rng):
    results = [[] for _ in trials]
    failed = set()
    for train, held in splits(indices, params["optimisation"]["inner_folds"], rng):
        weights = seeds.training(train)
        for i, settings in enumerate(trials):
            if i in failed:
                continue
            try:
                scores = model.score(weights, settings)
            except ConvergenceError:
                failed.add(i)
                continue
            results[i].extend(retrieval(scores, weights, held))
    rows = []
    for i, settings in enumerate(trials):
        row = dict(trial=i, **settings, status="nonconvergent" if i in failed else "evaluated")
        if i not in failed:
            row.update(metrics(pd.DataFrame(results[i]), params))
        rows.append(row)
    table = pd.DataFrame(rows)
    if len(failed) == len(trials):
        raise ValueError("No hu.MAP setting converged on every inner fold. Increase the iteration grid.")
    # Stable tie break in declared grid order.
    ranking = table.dropna(subset=["partial_auc"]).sort_values("partial_auc", ascending=False, kind="stable")
    # Check convergence with the full training set, without consulting any held-out ranks.
    for i in ranking.index:
        try:
            scores = model.score(seeds.training(indices), trials[i])
        except ConvergenceError:
            table.loc[i, "status"] = "nonconvergent on refit"
            continue
        table["selected"] = table.index == i
        return i, scores, table
    raise ValueError("No hu.MAP setting converged on refit. Increase the iteration grid.")


def nested_cv(model, seeds, name, params):
    config = params["optimisation"]
    trials = grid(config[name])
    if len(seeds.indices) < 3:
        raise ValueError(f"{name} optimisation requires at least three distinct mapped accessions")
    rng = np.random.default_rng(config["random_seed"])
    rows, searches = [], []
    outer = list(splits(seeds.indices, config["outer_folds"], rng))
    if any(len(train) < 2 for train, _ in outer):
        raise ValueError("Each outer training set needs two accessions. Increase outer_folds.")
    for fold, (train, held) in enumerate(outer, 1):
        print(f"{name} outer fold {fold}/{len(outer)} ({len(trials)} settings)", flush=True)
        winner, scores, table = search(model, seeds, train, trials, params, rng)
        searches.append(table.assign(outer_fold=fold))
        ranks = retrieval(scores, seeds.training(train), held)
        for i, rank in zip(held, ranks):
            rows.append(dict(outer_fold=fold, trial=winner, Key=model.keys[i], Gene=seeds.names[i],
                             n_training=len(train), score=scores[i], **rank))
    # Outer results estimate performance only. Repeat selection on all accessions for deployment.
    winner, _, final = search(model, seeds, seeds.indices, trials, params, rng)
    return trials[winner], pd.DataFrame(rows), pd.concat(searches, ignore_index=True), final


def optimise(inputs, params, directory, offline):
    selected = deepcopy(params)
    summaries = []
    for name, path in inputs.items():
        genes = read_genes(path, offline=offline)
        if name == "go":
            from make_go_enrichments import get_go_terms_optimized, preload_goa
            model = GoModel(get_go_terms_optimized(preload_goa(params["references"]["goa"])))
        else:
            model = Humap(params["references"]["humap"])
        seeds = Seeds(genes, model.keys, model.missing_status)
        settings, outer, inner, final = nested_cv(model, seeds, name, params)
        selected[name] = settings
        root = directory / name
        root.mkdir(exist_ok=True)
        for filename, frame in [("parameter_search", final), ("outer_validation", outer),
                                ("inner_searches", inner),
                                ("unmatched", pd.DataFrame(seeds.missing, columns=["Gene", "Key", "status"]))]:
            frame.to_csv(root / f"{filename}.tsv", sep="\t", index=False)
        summaries.append(dict(model=name, evaluated=len(outer), unmatched=len(seeds.missing),
                              **metrics(outer, params)))
        print(f"{name} selected settings {settings}")
    pd.DataFrame(summaries).to_csv(directory / "optimisation_summary.tsv", sep="\t", index=False)
    write_params(directory / "optimised_params.toml", selected)
    return selected
