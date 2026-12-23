"""Tune on inner folds, measure retrieval on unseen outer folds, then refit."""

from copy import deepcopy
from . import complex_validation as cv
from itertools import combinations, permutations, product
from pathlib import Path

import numpy as np
import pandas as pd

from .go_validation import ASPECT_NAMES, GoModel, aspect_folds, aspect_ratio, recovery_curve
from .humap import ConvergenceError, Humap
from .params import RECOVERY_SCORES, RECOVERY_SECTIONS, RECOVERY_TARGETS, write_params
from .scoring import Seeds, read_genes, retrieval, score_fingerprint


def partial_auc(folds, limit, weights=None):
    """Exact normalised area under the piecewise linear tie-aware recovery curve."""
    n = folds["n_candidates"].to_numpy()
    low = (folds["rank_min"].to_numpy() - 1) / n
    high = folds["rank_max"].to_numpy() / n
    return _rank_auc(low, high, limit, weights)


def _rank_auc(low, high, limit, weights=None):
    width = np.clip(limit - low, 0, high - low)
    area = width ** 2 / (2 * (high - low)) + np.maximum(limit - high, 0)
    return float(np.average(area, weights=weights) / limit)


def metrics(folds, params):
    thresholds = params["validation"]["recovery_thresholds"]
    recovery = recovery_curve(folds, np.asarray(thresholds))
    config = params["optimisation"]
    limit = config["partial_auc_limit"]
    gene = partial_auc(folds, limit)
    result = dict(partial_auc=gene, median_rank_percent=folds.rank_percent.median(),
                  **{f"recovery_top_{cut:g}pct": value for cut, value in zip(thresholds, recovery)})
    if "proband_count" not in folds:
        return result  # Legacy caches do not contain recurrence data.
    counts = folds.proband_count
    proband = partial_auc(folds, limit, counts)
    weighted = recovery_curve(folds, np.asarray(thresholds), counts)
    weight = config.get("proband_recovery_weight", .5)
    result.update(partial_auc=(1 - weight) * gene + weight * proband,
                  gene_partial_auc=gene, proband_partial_auc=proband,
                  **{f"proband_recovery_top_{cut:g}pct": value for cut, value in zip(thresholds, weighted)})
    return result


RECOVERY_LABELS = {"go": "MANGO", "F": "MANGO_F", "P": "MANGO_P", "C": "MANGO_C", "humap": "huMAP"}


def recovery_percentages(folds):
    """First crossing of each target on the pooled, tie-aware outer recovery curve."""
    targets = np.arange(1, 101)
    low, high = np.zeros(len(targets)), np.full(len(targets), 100.)
    for _ in range(48):
        mid = (low + high) / 2
        reached = recovery_curve(folds, mid) >= targets - 1e-12
        high = np.where(reached, mid, high)
        low = np.where(reached, low, mid)
    return dict(zip(RECOVERY_TARGETS, high.round(10).tolist()))


def recovery_table(name, outer, params):
    """Include the three summary points without re-inverting saved curves."""
    rows = []
    for label, folds in [(name, outer), *aspect_folds(outer)]:
        percentages = params.get("recovery", {}).get(RECOVERY_LABELS[label])
        if percentages is None:  # Legacy result folders
            percentages = recovery_percentages(folds)
        cutoffs = {f"top_pct_for_{target}pct_recovery": percentages[target] for target in ("25", "50", "75")}
        rows.append(dict(score=label, evaluated=len(folds), **metrics(folds, params), **cutoffs))
    return pd.DataFrame(rows)


def calibrate_cutoffs(percentiles, percentages):
    """Map top fractions to inclusive full-background percentiles at non-seed boundaries."""
    descending = np.sort(percentiles)[::-1]
    # Round only floating-point noise at integer positions before taking the ceiling.
    positions = np.array(list(percentages.values())) * len(descending) / 100
    indices = np.ceil(positions.round(7)).astype(int).clip(1, len(descending)) - 1
    return dict(zip(percentages, descending[indices].tolist()))


def save_fit(root, params, name, model, seeds, outer, scores):
    """Persist the winning refit before baseline comparisons replace the GO rank cache."""
    root.mkdir(exist_ok=True, parents=True)
    frame = pd.DataFrame({"Key": model.keys})
    is_seed = seeds.weights > 0
    if name == "go":
        frame["mean_go_enrichment"] = scores
        for i, aspect in enumerate(ASPECT_NAMES):
            frame[f"{aspect}_enrichment_norm"] = model.ranks[:, i] / len(scores)
        frame["mango_is_seed"] = is_seed
    else:
        frame["humap_score"] = scores
        frame["humap_is_seed"] = is_seed
    frame[RECOVERY_SCORES[RECOVERY_LABELS[name]]] = pd.Series(scores).rank(method="min", pct=True)
    params.setdefault("recovery_fingerprints", {})[name] = score_fingerprint(name, frame)
    frame.to_csv(root / "scores.tsv", sep="\t", index=False)
    for label, folds in [(name, outer), *aspect_folds(outer)]:
        key = RECOVERY_LABELS[label]
        percentages = recovery_percentages(folds)
        params.setdefault("recovery", {})[key] = percentages
        if not is_seed.all():
            candidates = frame.loc[~is_seed, RECOVERY_SCORES[key]]
            params.setdefault("recovery_cutoffs", {})[key] = calibrate_cutoffs(candidates, percentages)


def splits(indices, count, rng, blocks=None):
    """Reduce the fold count for small panels, always retaining training examples."""
    if blocks is not None:
        yield from cv.grouped_splits(indices, count, rng, blocks)
        return
    for held in np.array_split(rng.permutation(indices), min(count, len(indices))):
        yield np.setdiff1d(indices, held), held


MODEL_FIELDS = {"alpha", "degree_exponent", "minimum_interaction_score", "tolerance", "max_iterations",
                "frequency_exponent", "annotation_exponent", "aspect_weights", "proband_scaling", "proband_exponent"}


def trial_key(settings):
    return tuple(aspect_ratio(tuple(v)) if k == "aspect_weights" else v for k, v in settings.items())


def weight_profiles(weights, step):
    """Move a shrinking share between each ordered pair, keeping the total fixed."""
    yield weights
    for source, dest in permutations(range(3), 2):
        amount = min(step, weights[source])
        if amount:
            profile = weights.copy()
            profile[source] -= amount
            profile[dest] += amount
            yield profile


def grid(settings, baseline, *, refine_weights=False):
    # Keep adjacent trials with a shared GO rank calculation or network operator.
    if "alpha" in settings:
        # Older TOMLs specified solver grids. Use one accuracy and iteration budget.
        settings = dict(settings,
                        tolerance=[min(settings.get("tolerance", [baseline["tolerance"]]))],
                        max_iterations=[max(settings.get("max_iterations", [baseline["max_iterations"]]))])
        names = ("minimum_interaction_score", "degree_exponent", "proband_scaling",
                 "alpha", "tolerance", "max_iterations")
    else:
        names = ("frequency_exponent", "annotation_exponent", "proband_scaling", "aspect_weights")
    if "proband_scaling" not in settings:
        names = tuple("proband_exponent" if k == "proband_scaling" else k for k in names)
    trials = {}
    for values in product(*(settings[k] for k in names)):
        trial = dict(zip(names, values))
        if refine_weights and "aspect_weights" in trial:
            weights = trial["aspect_weights"]
            total = sum(weights)
            trial["aspect_weights"] = [w / total for w in weights]
        trials[trial_key(trial)] = trial
    return list(trials.values())


def neighbours(trials, centres, *, weight_step=None):
    """Bisect adjacent intervals on each continuous axis, including joint moves."""
    names = (("minimum_interaction_score", "degree_exponent", "alpha") if "alpha" in trials[0]
             else ("frequency_exponent", "annotation_exponent"))
    if "proband_exponent" in trials[0]:
        names += ("proband_exponent",)
    axes = {k: sorted({t[k] for t in trials}) for k in names}
    seen = {trial_key(t) for t in trials}
    for centre in centres:
        choices = []
        for k, axis in axes.items():
            x = centre[k]
            i = axis.index(x)
            values = [x]
            if i:
                values.append(axis[i - 1] + (x - axis[i - 1]) / 2)
            if i + 1 < len(axis):
                values.append(x + (axis[i + 1] - x) / 2)
            choices.append(values)
        fields = list(names)
        if weight_step is not None and "aspect_weights" in centre:
            fields.append("aspect_weights")
            choices.append(weight_profiles(centre["aspect_weights"], weight_step))
        for values in product(*choices):
            trial = dict(centre, **dict(zip(fields, values)))
            key = trial_key(trial)
            if key not in seen:
                seen.add(key)
                yield trial


def evaluate(model, seeds, folds, trials, params):
    results = [[] for _ in trials]
    iterations = [[] for _ in trials]
    failed = set()
    for train, held in folds:
        weights = seeds.training(train)
        for i, settings in enumerate(trials):
            if i in failed:
                continue
            try:
                scores = model.score(weights, settings)
            except ConvergenceError:
                failed.add(i)
                continue
            if isinstance(model, Humap):
                iterations[i].append(model.last_iterations)
            results[i].extend(dict(rank, proband_count=seeds.weights[j])
                              for j, rank in zip(held, retrieval(scores, weights, held), strict=True))
    rows = []
    for i, settings in enumerate(trials):
        row = dict(**settings, status="nonconvergent" if i in failed else "evaluated")
        if iterations[i]:
            row["mean_iterations"] = np.mean(iterations[i])
        if i not in failed:
            row.update(metrics(pd.DataFrame(results[i]), params))
        rows.append(row)
    return rows


def _rank_differences(model, seeds, folds, settings, limit):
    """Only keep comparisons whose order can depend on the F/P/C mix."""
    counts, ahead, tied, differences, owners = [], [], [], [], []
    for train, held in folds:
        training = seeds.training(train)
        model.aspects(training, settings)
        ranks = model.ranks.astype(np.int64)
        background = ranks[training == 0]
        for i in held:
            delta = background - ranks[i]
            lo, hi = delta.min(axis=1), delta.max(axis=1)
            ahead.append(np.count_nonzero(lo > 0))
            tied.append(np.count_nonzero((lo == 0) & (hi == 0)))
            counts.append(len(background))
            # A held-out accession outside the partial AUC window for every
            # mixture contributes zero, regardless of its exact rank.
            if ahead[-1] / len(background) >= limit:
                continue
            variable = delta[(lo <= 0) & (hi >= 0) & (lo != hi)]
            if len(variable):
                differences.append(variable)
                owners.append(np.full(len(variable), len(counts) - 1, dtype=np.intp))
    return (np.array(counts), np.array(ahead), np.array(tied),
            np.concatenate(differences) if differences else np.empty((0, 3), dtype=np.int64),
            np.concatenate(owners) if owners else np.empty(0, dtype=np.intp))


def best_weight_mix(model, seeds, folds, settings, limit, units, incumbent, weight=.5):
    """Find a strict improvement or rule one out on the full integer simplex.

    For each held-out protein, the number of competitors strictly ahead and
    the number ahead or tied determine its recovery curve. Minimising both
    counts independently over a region gives an upper bound on partial AUC.
    """
    counts, ahead, tied, delta, owners = _rank_differences(model, seeds, folds, settings, limit)
    recurrence = np.concatenate([seeds.weights[held] for _, held in folds])
    objective_weights = (1 - weight) + weight * recurrence / recurrence.mean()
    winner = None
    regions = 0

    def visit(f0, f1, p0, p1, strict, inclusive, owner, df, dp, offset):
        nonlocal incumbent, winner, regions
        if f0 + p0 > units:
            return
        regions += 1
        f1, p1 = min(f1, units - p0), min(p1, units - f0)
        # C = units - F - P. The rectangle contains every feasible point
        # in this branch, so its extrema are conservative even at F + P = units.
        lower = offset + df * np.where(df < 0, f1, f0) + dp * np.where(dp < 0, p1, p0)
        fixed_ahead = strict + np.bincount(owner[lower > 0], minlength=len(counts))
        fixed_equal_or_ahead = inclusive + np.bincount(owner[lower >= 0], minlength=len(counts))
        bound = _rank_auc(fixed_ahead / counts, fixed_equal_or_ahead / counts, limit, objective_weights)
        if bound <= incumbent:
            return
        # A guaranteed tie-or-win can still become a strict win. Carry
        # ambiguous comparisons into children without counting them twice.
        upper = offset + df * np.where(df < 0, f0, f1) + dp * np.where(dp < 0, p0, p1)
        active = (lower <= 0) & (upper >= 0) & (lower != upper)
        # Once enough competitors are guaranteed ahead, this held-out
        # accession contributes zero everywhere in this region.
        active &= (fixed_ahead / counts < limit)[owner]
        if not active.any():
            incumbent = bound
            winner = [f0 / units, p0 / units, (units - f0 - p0) / units]
            return
        fixed_inclusive = fixed_equal_or_ahead - np.bincount(owner[active & (lower == 0)], minlength=len(counts))
        child = (fixed_ahead, fixed_inclusive, owner[active], df[active], dp[active], offset[active])
        del lower, upper, active
        if f1 - f0 >= p1 - p0:
            mid = (f0 + f1) // 2
            visit(f0, mid, p0, p1, *child)
            visit(mid + 1, f1, p0, p1, *child)
        else:
            mid = (p0 + p1) // 2
            visit(f0, f1, p0, mid, *child)
            visit(f0, f1, mid + 1, p1, *child)

    f, p, c = delta.T
    visit(0, units, 0, units, ahead, ahead + tied, owners, f - c, p - c, c * units)
    return winner, regions


def search(model, seeds, indices, initial, params, rng, blocks=None, comparison_scores=None):
    config = params["optimisation"]
    folds = list(splits(indices, config["inner_folds"], rng, blocks))
    trials, rows = [], []
    batch = initial
    reference = -np.inf
    stale = 0
    for step in range(config["refinement_rounds"] + 1):
        for row in evaluate(model, seeds, folds, batch, params):
            rows.append(dict(row, trial=len(rows), refinement_round=step))
        trials.extend(batch)
        # Earlier trials win exact ties, including ties between rounds.
        ranking = sorted((i for i, row in enumerate(rows) if row["status"] == "evaluated"),
                         key=lambda i: -rows[i]["partial_auc"])
        if not ranking:
            raise ValueError("No hu.MAP setting converged on every inner fold. Increase max_iterations.")
        best = rows[ranking[0]]["partial_auc"]
        if best > reference + config["refinement_min_gain"]:
            reference = best
            stale = 0
        else:
            stale += 1
        if stale >= 2 or step == config["refinement_rounds"]:
            break
        centres = [trials[i] for i in ranking[:config["refinement_centres"]]]
        weight_step = .25 * .5 ** step if config["refine_aspect_weights"] else None
        batch = list(neighbours(trials, centres, weight_step=weight_step))
        if not batch:
            break

    if config["refine_aspect_weights"] and config["refinement_rounds"] and isinstance(model, GoModel):
        # Check distinct exponent/scaling choices even if the local rounds stalled.
        checked = set()
        for i in ranking.copy():
            settings = trials[i]
            key = (settings["frequency_exponent"], settings["annotation_exponent"],
                   settings.get("proband_exponent", settings.get("proband_scaling")))
            if key in checked:
                continue
            checked.add(key)
            mix, regions = best_weight_mix(model, seeds, folds, settings, config["partial_auc_limit"],
                                           config["aspect_weight_units"], best, config.get("proband_recovery_weight", .5))
            rows[i]["weight_grid_regions"] = regions
            if mix is not None:
                trial = dict(settings, aspect_weights=mix)
                result, = evaluate(model, seeds, folds, [trial], params)
                if result["partial_auc"] > best:
                    best = result["partial_auc"]
                    ranking.insert(0, len(trials))
                    rows.append(dict(result, trial=len(trials), refinement_round=step + 1, weight_grid_parent=i))
                    trials.append(trial)
            if len(checked) >= config["refinement_centres"]:
                break

    table = pd.DataFrame(rows)
    # Refit the configured winner last so the GO cache matches its scores.
    training = seeds.training(indices)
    last_refit = None
    for objective, metric in (("gene", "gene_partial_auc"), ("proband", "proband_partial_auc"),
                              ("combined", "partial_auc")):
        eligible = table[table.status == "evaluated"].sort_values(metric, ascending=False, kind="stable")
        for i in eligible.index:
            try:
                if i != last_refit:
                    scores = model.score(training, trials[i])
                    last_refit = i
            except ConvergenceError:
                last_refit = None
                table.loc[i, "status"] = "nonconvergent on refit"
                continue
            column = "selected" if objective == "combined" else f"{objective}_selected"
            table[column] = table.index == i
            if objective != "combined" and comparison_scores is not None:
                comparison_scores[objective] = (i, scores.copy())
            break
        else:
            raise ValueError("No hu.MAP setting converged on refit. Increase max_iterations.")
    return trials[i], scores, table


def nested_cv(model, seeds, name, params, blocks=None, *, on_refit=None):
    config = params["optimisation"]
    trials = grid(config[name], params[name], refine_weights=config["refine_aspect_weights"])
    design = "CORUM-grouped" if blocks is not None else "individual"
    if len(seeds.indices) < 3:
        raise ValueError(f"{name} optimisation requires at least three distinct mapped accessions")
    rng = np.random.default_rng(config["random_seed"])
    rows, searches = [], []
    outer = list(splits(seeds.indices, config["outer_folds"], rng, blocks))
    if any(len(train) < 2 for train, _ in outer):
        raise ValueError("Each outer training set needs two accessions. Increase outer_folds.")
    for fold, (train, held) in enumerate(outer, 1):
        print(f"{name} {design} outer fold {fold}/{len(outer)} ({len(trials)} initial settings)", flush=True)
        alternatives = {}
        settings, scores, table = search(model, seeds, train, trials, params, rng, blocks, alternatives)
        winner = table.index[table.selected][0]
        searches.append(table.assign(outer_fold=fold))
        training = seeds.training(train)
        ranks = list(retrieval(scores, training, held))
        for objective, (trial, alternative) in alternatives.items():
            for rank, other in zip(ranks, retrieval(alternative, training, held), strict=True):
                rank[f"{objective}_trial"] = trial
                rank.update({f"{objective}_{k}": v for k, v in other.items() if k.startswith("rank")})
        components = (model.aspect_retrieval(training, held, settings) if name == "go"
                      else ({} for _ in held))
        for i, rank, extra in zip(held, ranks, components, strict=True):
            rows.append(dict(outer_fold=fold, trial=winner, Key=model.keys[i], Gene=seeds.names[i],
                             n_training=len(train), proband_count=seeds.weights[i], score=scores[i], **rank, **extra))
    # Outer results estimate performance only. Repeat selection on all accessions for deployment.
    print(f"{name} {design} full-panel search", flush=True)
    winner, scores, final = search(model, seeds, seeds.indices, trials, params, rng, blocks)
    outer = pd.DataFrame(rows)
    if on_refit is not None:
        on_refit(outer, scores)
    return winner, outer, pd.concat(searches, ignore_index=True), final


def gene_coverage(directory, panels, terms, network, membership):
    """Count distinct resolved symbols across input lists before model exclusions."""
    aspects = ("GO_MF", "GO_BP", "GO_CC")
    resources = (*aspects, "huMAP", "CORUM")
    rows = []
    for (gene, key), sources in sorted(panels.items()):
        row = dict(Gene=gene, Key=key, training_lists=",".join(sorted(sources)))
        counts = terms.get(key, (0, 0, 0)) if terms is not None and key else (None,) * 3
        for aspect, n in zip(aspects, counts):
            row[aspect] = None if n is None else n > 0
            row[aspect + "_terms"] = n
        row["huMAP"] = key in network if network is not None and key else None
        row["CORUM"] = key in membership if key else None
        row["corum_complex_ids"] = ";".join(sorted(membership.get(key, ())))
        rows.append(row)
    table = pd.DataFrame(rows)
    for aspect in aspects:
        table[aspect + "_terms"] = table[aspect + "_terms"].astype("Int64")
    table.to_csv(directory / "gene_membership.tsv", sep="\t", index=False, na_rep="Unknown")
    summary = []
    for resource in resources:
        values = table[resource]
        present = int(values.eq(True).sum())
        known = int(values.count())
        summary.append(dict(resource=resource, total=len(table), present=present, absent=known-present,
                            unknown=len(table)-known,
                            percent_of_total=round(100 * present / len(table), 2) if known else None))
    pd.DataFrame(summary).to_csv(directory / "gene_coverage.tsv", sep="\t", index=False, na_rep="NA")


def optimise(inputs, params, directory, offline, *, plots=True, complexes=None):
    membership = cv.memberships(complexes)
    panels = {}
    terms = network = None
    refs = params["references"]
    if "go" not in inputs and Path(refs["goa"]).is_file():
        from make_go_enrichments import get_go_terms_optimized, preload_goa
        records = get_go_terms_optimized(preload_goa(refs["goa"]))
        terms = {key: tuple(len(set(entry[a])) for a in ("F", "P", "C")) for key, entry in records.items()}
        del records
    if "humap" not in inputs and Path(refs["humap"]).is_file():
        network = set(Humap(refs["humap"]).keys)
    grouped = {}
    group_comparisons, group_summary = [], []
    status = []
    # A new fit must not inherit cutoffs from another panel or validation design.
    selected = {k: deepcopy(v) for k, v in params.items() if k not in RECOVERY_SECTIONS}
    grouped_params = deepcopy(selected)
    summaries, comparisons = [], []
    for name, path in inputs.items():
        aliases = {}
        genes = read_genes(path, offline=offline, aliases=aliases)
        for key, symbols in aliases.items():
            for symbol in symbols:
                panels.setdefault((symbol, key), set()).add(name)
        if name == "go":
            from make_go_enrichments import get_go_terms_optimized, preload_goa
            model = GoModel(get_go_terms_optimized(preload_goa(params["references"]["goa"])))
            terms = dict(zip(model.keys, zip(*(matrix[3] for matrix in model.matrices))))
        else:
            model = Humap(params["references"]["humap"])
            network = set(model.keys)
        seeds = Seeds(genes, model.keys, model.missing_status)
        blocks = cv.panel_blocks((model.keys[i] for i in seeds.indices), membership)
        root = directory / name
        settings, outer, inner, final = nested_cv(
            model, seeds, name, params,
            on_refit=lambda outer, scores: save_fit(root, selected, name, model, seeds, outer, scores))
        cv.annotate(outer, membership, blocks)
        changes, paired = compare_ranks(model, seeds, outer, params[name], params)
        changes["Gene"] = changes.Key.map(lambda key: sorted(aliases[key]))
        genes_table = pd.concat([changes.explode("Gene"), pd.DataFrame(seeds.missing)], ignore_index=True)
        selected[name] = settings
        for filename, frame in [("rank_changes", genes_table), ("paired_performance", paired),
                                ("parameter_search", final), ("outer_validation", outer),
                                ("inner_searches", inner),
                                ("unmatched", pd.DataFrame(seeds.missing, columns=["Gene", "Key", "status"]))]:
            frame.to_csv(root / f"{filename}.tsv", sep="\t", index=False)
        comparisons.extend(report_results(root, name, final, inner, outer, changes, paired, selected, plots))
        summaries.append(dict(model=name, evaluated=len(outer), unmatched=len(seeds.missing),
                              **metrics(outer, params)))
        print(f"{name} selected settings {settings}")
        record = dict(model=name, eligible=len(blocks), blocks=len(set(blocks.values())),
                      excluded=len(outer)-len(blocks), status="evaluated")
        status.append(record)
        labels = {i: blocks[model.keys[i]] for i in seeds.indices if model.keys[i] in blocks}
        indices = np.array(list(labels), dtype=int)
        count = params["optimisation"]["outer_folds"]
        if record["blocks"] < 3 or any(len({labels[i] for i in train}) < 2 for train, _ in
                splits(indices, count, np.random.default_rng(params["optimisation"]["random_seed"]), labels)):
            record["status"] = "insufficient independent blocks for nested validation"
            print(name, record["status"])
            continue
        grouped_seeds = deepcopy(seeds)
        grouped_seeds.indices = indices
        grouped_seeds.weights = seeds.training(indices)
        root = directory / "grouped" / name
        settings, outer, inner, final = nested_cv(
            model, grouped_seeds, name, params, labels,
            on_refit=lambda outer, scores: save_fit(root, grouped_params, name, model, grouped_seeds, outer, scores))
        cv.annotate(outer, membership, blocks)
        outer["grouped"] = True
        changes, paired = compare_ranks(model, grouped_seeds, outer, params[name], params)
        changes["Gene"] = changes.Key.map(lambda key: sorted(aliases[key]))
        grouped[name] = settings
        print(f"{name} CORUM-grouped selected settings {settings}")
        for filename, frame in [("rank_changes", changes.explode("Gene")), ("paired_performance", paired),
                                ("parameter_search", final), ("outer_validation", outer), ("inner_searches", inner)]:
            frame.to_csv(root / f"{filename}.tsv", sep="\t", index=False)
        group_comparisons.extend(report_results(root, name, final, inner, outer, changes, paired, grouped_params, plots))
        group_summary.append(dict(model=name, evaluated=len(outer), **metrics(outer, params)))
    gene_coverage(directory, panels, terms, network, membership)
    pd.DataFrame(status).to_csv(directory / "grouped_status.tsv", sep="\t", index=False)
    if grouped:
        folder = directory / "grouped"
        pd.DataFrame(group_summary).to_csv(folder / "optimisation_summary.tsv", sep="\t", index=False)
        pd.DataFrame(group_comparisons).to_csv(folder / "default_vs_optimised.tsv", sep="\t", index=False)
        write_params(folder / "optimised_params.toml", dict(grouped_params, **grouped))
    pd.DataFrame(summaries).to_csv(directory / "optimisation_summary.tsv", sep="\t", index=False)
    pd.DataFrame(comparisons).to_csv(directory / "default_vs_optimised.tsv", sep="\t", index=False)
    write_params(directory / "optimised_params.toml", selected)
    return selected


def plot_optimisation(root, name, final, inner, outer, limit, seed):
    from matplotlib.figure import Figure

    title = "GO similarity" if name == "go" else "hu.MAP random walk with restart"
    fig = Figure(figsize=(9, 4.3), layout="constrained")
    search_ax, recovery_ax = fig.subplots(1, 2)
    cutoff = 100 * limit
    fig.suptitle(f"{title}   |   {len(outer)} mapped accessions", weight="bold")
    blue, orange = "#16587A", "#BC501D"
    valid = final[final.status == "evaluated"]
    winner = final[final.selected]
    # Refined trial IDs are local to a search.
    winners = inner[inner.selected]
    fields = [k for k in winners if k in MODEL_FIELDS]
    distinct = len({trial_key(t) for t in winners[fields].to_dict("records")})
    search_ax.scatter(valid.trial, valid.partial_auc, color=blue, s=18, alpha=.7,
                      label="Full-panel cross-validation")
    search_ax.scatter(winner.trial, winner.partial_auc, color=orange, marker="*",
                      s=145, label=f"Selected trial {winner.trial.iloc[0]}", zorder=4)
    search_ax.set(title="A   Parameter search", xlabel="Trial ID in parameter_search.tsv",
                  ylabel=f"Selection partial AUC (top {cutoff:g}%)", ylim=(-.03, 1.05))
    search_ax.locator_params(axis="x", integer=True)
    search_ax.legend(loc="upper center", bbox_to_anchor=(.5, -.19), fontsize=8, frameon=False,
                     title=f"{len(valid)} of {len(final)} settings eligible", title_fontsize=9)

    x = np.linspace(0, cutoff, 501)
    for fold, group in outer.groupby("outer_fold"):
        recovery_ax.plot(x, recovery_curve(group, x), color=blue, alpha=.25,
                         label="Individual folds" if fold == 1 else None)
    confidence_band(recovery_ax, outer, x, seed, blue)
    recovery_ax.plot(x, recovery_curve(outer, x), color=blue, lw=2.5,
                     label=f"Pooled (gene partial AUC {partial_auc(outer, limit):.3f})")
    for aspect, folds in aspect_folds(outer):
        recovery_ax.plot(x, recovery_curve(folds, x), lw=1.4, ls="--", label=ASPECT_NAMES[aspect])
    recovery_ax.plot(x, x, "--", color=orange, label="Random ranking")
    recovery_ax.set(title="B   Held-out recovery", xlabel="Top fraction of candidates (%)",
                    ylabel="Accessions recovered (%)", xlim=(0, cutoff), ylim=(0, 102))
    recovery_ax.legend(loc="upper center", bbox_to_anchor=(.5, -.19), fontsize=8, frameon=False,
                       title=f"{distinct} distinct winners across {len(winners)} outer folds",
                       title_fontsize=9)
    for ax in (search_ax, recovery_ax):
        ax.spines[["top", "right"]].set_visible(False)
        ax.grid(axis="y", alpha=.2)
        ax.set_axisbelow(True)
    for extension in ("pdf", "png"):
        fig.savefig(root / f"optimisation.{extension}", dpi=300)


def plot_sensitivity(root, name, final, limit):
    """Marginal means over eligible trials in the full-panel search."""
    from matplotlib.figure import Figure

    table = final[final.refinement_round == 0].copy() if "refinement_round" in final else final.copy()
    if name == "go":
        title = "GO similarity"
        weights = "Aspect weights (MF / BP / CC)"
        table[weights] = table.aspect_weights.map(lambda row: "/".join(f"{v:g}" for v in row))
        fields = ["frequency_exponent", "annotation_exponent", weights]
    else:
        title = "hu.MAP RWR"
        fields = ["alpha", "minimum_interaction_score", "degree_exponent"]
        fields.extend(k for k in ("tolerance", "max_iterations") if table[k].nunique() > 1)
    if "proband_exponent" in table and table.proband_exponent.nunique() > 1:
        fields.append("proband_exponent")
    if "proband_scaling" in table and table.proband_scaling.nunique() > 1:
        fields.append("proband_scaling")
        table["proband_scaling"] = table.proband_scaling.map({True: "On", False: "Off"})
    table.loc[table.status != "evaluated", "partial_auc"] = np.nan
    pairs = list(combinations(fields, 2))
    columns = 3 if len(pairs) % 3 == 0 else 2
    rows = len(pairs) // columns
    fig = Figure(figsize=(4.5 * columns, 3.4 * rows + 1.3), layout="constrained")
    axes = fig.subplots(rows, columns).flatten()
    fig.suptitle(f"{title}   |   Parameter sensitivity\n"
                 f"Mean normalised partial AUC (top {limit * 100:g}%) across eligible initial settings",
                 weight="bold")
    matrices = [table.groupby([y, x]).partial_auc.mean().unstack(x) for x, y in pairs]
    low = min(m.min().min() for m in matrices)
    high = max(m.max().max() for m in matrices)
    if low == high:
        low, high = 0, 1
    for ax, matrix in zip(axes, matrices):
        im = ax.imshow(matrix.values, vmin=low, vmax=high, cmap="viridis", aspect="auto")
        ax.set_facecolor("#eeeeee")
        ax.set_xticks(range(len(matrix.columns)), labels=matrix.columns)
        ax.set_yticks(range(len(matrix)), labels=matrix.index)
        ax.set_xlabel(matrix.columns.name.replace("_", " "))
        ax.set_ylabel(matrix.index.name.replace("_", " "))
        for (i, j), value in np.ndenumerate(matrix.values):
            label = "—" if np.isnan(value) else f"{value:.3f}"
            ax.text(j, i, label, ha="center", va="center", fontsize=8,
                    color="white" if im.norm(value) < .48 else "black")
    fig.colorbar(im, ax=list(axes), orientation="horizontal", shrink=.65, aspect=45)
    for extension in ("pdf", "png"):
        fig.savefig(root / f"parameter_sensitivity.{extension}", dpi=300)


def compare_ranks(model, seeds, outer, baseline, params):
    lookup = {key: i for i, key in enumerate(model.keys)}
    rows, folds = [], []
    for fold, group in outer.groupby("outer_fold"):
        held = group.Key.map(lookup).to_numpy()
        weights = seeds.training(np.setdiff1d(seeds.indices, held))
        summary = dict(outer_fold=fold, n_held=len(group), trial=group.trial.iloc[0])
        for key, value in metrics(group, params).items():
            summary["optimised_" + key] = value
        try:
            scores = model.score(weights, baseline)
            initial = pd.DataFrame(retrieval(scores, weights, held), index=group.index)
            initial["proband_count"] = group.proband_count
            for key, value in metrics(initial, params).items():
                summary["default_" + key] = value
            status = "evaluated"
        except ConvergenceError:
            initial = pd.DataFrame(np.nan, index=group.index,
                                   columns=["rank_min", "rank_max", "rank_percent"])
            summary["default_partial_auc"] = np.nan
            status = "default nonconvergent"
        folds.append(dict(summary, status=status))
        ranks = ["rank_min", "rank_max", "rank_percent"]
        frame = group[["outer_fold", "Key", "Gene", "trial", "n_candidates"]].copy()
        for prefix, data in [("default", initial), ("optimised", group)]:
            frame[prefix + "_rank"] = (data.rank_min + data.rank_max) / 2
            frame = frame.join(data[ranks].add_prefix(prefix + "_"))
        frame["rank_gain"] = frame.default_rank - frame.optimised_rank
        frame["gain_pp"] = frame.default_rank_percent - frame.optimised_rank_percent
        rows.append(frame.assign(status=status))
    changes = pd.concat(rows)
    q1, q3 = changes.gain_pp.quantile([.25, .75])
    margin = 1.5 * (q3 - q1)
    changes["outlier"] = (changes.gain_pp < q1 - margin) | (changes.gain_pp > q3 + margin)
    return changes, pd.DataFrame(folds)


def plot_comparison(root, name, changes, paired, limit, seed):
    from matplotlib.figure import Figure

    title = "GO similarity" if name == "go" else "hu.MAP RWR"
    valid = changes.dropna(subset=["gain_pp"])
    fig = Figure(figsize=(9, 4), layout="constrained")
    left, right = fig.subplots(1, 2)
    fig.suptitle(f"{title}   |   Paired outer validation ({len(valid)}/{len(changes)} accessions)")
    x = np.linspace(0, limit * 100, 501)
    left.plot(x, x, "--", color="0.45", label="Random expectation")
    for prefix, colour in [("default", "#BC501D"), ("optimised", "#16587A")]:
        if len(valid):
            data = valid.filter(regex=f"^{prefix}_rank").rename(columns=lambda k: k[len(prefix)+1:])
            data["n_candidates"] = valid.n_candidates
            if "block" in valid:
                data["block"] = valid.block
                data["grouped"] = True
            confidence_band(left, data, x, seed, colour)
            left.plot(x, recovery_curve(data, x), color=colour, label=prefix.title())
    left.set(xlabel="Top fraction of candidates (%)", ylabel="Held-out recovery (%)", xlim=(0, x[-1]))
    left.legend()
    for row in paired.dropna(subset=["default_partial_auc"]).itertuples():
        right.plot([0, 1], [row.default_partial_auc, row.optimised_partial_auc], "o-",
                   label=f"Fold {row.outer_fold} (n={row.n_held})")
    right.set_xticks([0, 1], ["Default", "Optimised"])
    right.set(xlim=(-.2, 1.2), ylabel=f"Selection partial AUC (top {limit * 100:g}%)")
    if len(valid):
        right.legend(fontsize=8, loc="upper left", bbox_to_anchor=(1, 1))
    else:
        right.text(.5, .5, "No converged baseline folds", ha="center")
    ranks = Figure(figsize=(8, 5), layout="constrained")
    ax = ranks.subplots()
    ordered = valid.sort_values("gain_pp").reset_index(drop=True)
    ax.axhline(0, color="0.55", lw=1)
    ax.scatter(ordered.index, ordered.gain_pp, color="#16587A", s=14)
    extreme = ordered[ordered.outlier]
    ax.scatter(extreme.index, extreme.gain_pp, color="#BC501D", label="Outside 1.5 × IQR fences")
    ax.set(title=f"{title}   |   Held-out rank changes (n={len(valid)})",
           xlabel="Accessions ordered by rank gain", ylabel="Rank gain (percentage points)")
    ax.legend(loc="upper left")
    if extreme.empty:
        ax.text(.5, .85, "No outliers" if len(valid) else "No paired ranks",
                transform=ax.transAxes, ha="center")
    for sign in (-1, 1):
        subset = extreme[sign * extreme.gain_pp > 0]
        for j, (i, row) in enumerate(subset.loc[subset.gain_pp.abs().nlargest(5).index].iterrows()):
            ax.annotate(", ".join(row.Gene), (i, row.gain_pp),
                        xytext=(.65 if sign > 0 else .35, (.94 - .065*j) if sign > 0 else (.06 + .065*j)),
                        textcoords="axes fraction", ha="center", fontsize=8,
                        arrowprops=dict(arrowstyle="-", color=".45", lw=.7))
    for stem, figure in [("paired_performance", fig), ("rank_changes", ranks)]:
        for ext in ("pdf", "png"):
            figure.savefig(root / f"{stem}.{ext}", dpi=300)


def confidence_band(ax, data, x, seed, colour):
    # Convert each accession's tie interval to its contribution at every cutoff.
    low = data.rank_min.to_numpy() - 1
    width = data.rank_max.to_numpy() - low
    contributions = 100 * np.clip((data.n_candidates.to_numpy()[:, None] * x / 100
                                   - low[:, None]) / width[:, None], 0, 1)
    rng = np.random.default_rng(seed)
    if "grouped" in data:
        labels = pd.factorize(data.block)[0]
        sizes = np.bincount(labels)
        totals = np.zeros((len(sizes), len(x)))
        np.add.at(totals, labels, contributions)
        contributions = totals
    else:
        sizes = np.ones(len(data))
    n = len(sizes)
    probabilities = np.full(n, 1 / n)
    samples = np.empty((1000, len(x)))
    for batch in np.array_split(samples, 10):
        draws = rng.multinomial(n, probabilities, size=len(batch))
        batch[:] = (draws @ contributions) / (draws @ sizes)[:, None]
    lower, upper = np.percentile(samples, [2.5, 97.5], axis=0)
    ax.fill_between(x, lower, upper, color=colour, alpha=.16,
                    label="Pointwise 95% CI" if not ax.collections else None)


def stability_table(final, inner):
    winners = inner[inner.selected].sort_values("outer_fold")
    fields = [key for key in final.columns if key in MODEL_FIELDS]
    table = winners.set_index("outer_fold")[fields].T
    table.columns = [f"Fold {i}" for i in table.columns]
    table["Final"] = final[final.selected].iloc[0][fields]
    if "proband_scaling" in table.index:
        table.loc["proband_scaling"] = table.loc["proband_scaling"].map({True: "On", False: "Off"})
    table = table.apply(lambda column: column.map(
        lambda v: "/".join(f"{a:g}" for a in v) if isinstance(v, list) else str(v) if isinstance(v, str) else f"{v:g}"))
    table["Match final"] = table.iloc[:, :-1].eq(table.Final, axis=0).sum(axis=1)
    return table.rename_axis("parameter")


def plot_stability(root, name, table):
    from matplotlib.figure import Figure

    title = "GO similarity" if name == "go" else "hu.MAP RWR"
    values = table.drop(columns="Match final")
    fig = Figure(figsize=(max(8, len(values.columns) * 1.1), 1.8 + .55 * len(table)), layout="constrained")
    ax = fig.subplots()
    matches = values.eq(values.Final, axis=0)
    ax.imshow(matches.to_numpy(dtype=float), cmap="Blues", vmin=-.15, vmax=1.3, aspect="auto")
    ax.set_xticks(range(len(values.columns)), values.columns)
    ax.set_yticks(range(len(values)), [key.replace("_", " ") for key in values.index])
    for (i, j), value in np.ndenumerate(values.to_numpy()):
        ax.text(j, i, value, ha="center", va="center", color="white" if matches.iloc[i, j] else "black")
    ax.axvline(len(values.columns) - 1.5, color="white", lw=3)
    ax.set_title(f"{title}   |   Parameter selection stability")
    ax.set_xlabel("Dark cells match the full-panel selection. Each fold uses its inner search winner.")
    for ext in ("pdf", "png"):
        fig.savefig(root / f"parameter_stability.{ext}", dpi=300)


def recovery_diagnostics(root, name, final, outer, params, plots):
    """Compare selection rules on outer folds and show full-panel tuning trade-offs."""
    valid = final[final.status == "evaluated"]
    points = valid.sort_values(["gene_partial_auc", "proband_partial_auc"], ascending=False)
    frontier = points[points.proband_partial_auc > points.proband_partial_auc.cummax().shift(fill_value=-1)]
    frontier.to_csv(root / "pareto_frontier.tsv", sep="\t", index=False)
    optima, strata = [], []
    groups = pd.cut(outer.proband_count, [0, 1, 3, 9, np.inf], labels=["1", "2-3", "4-9", "10+"])
    for objective in ("combined", "gene", "proband"):
        column = "selected" if objective == "combined" else f"{objective}_selected"
        winner = valid[valid[column]].iloc[0]
        ranks = outer.copy()
        if objective != "combined":
            for field in ("rank_min", "rank_max", "rank_percent"):
                ranks[field] = outer[f"{objective}_{field}"]
        optima.append(dict(objective=objective, **winner.to_dict(),
                           **{"outer_" + k: v for k, v in metrics(ranks, params).items()}))
        for label, group in ranks.groupby(groups, observed=True):
            strata.append(dict(objective=objective, recurrence=label, genes=len(group),
                               probands=int(group.proband_count.sum()), **metrics(group, params)))
    pd.DataFrame(optima).to_csv(root / "objective_optima.tsv", sep="\t", index=False)
    pd.DataFrame(strata).to_csv(root / "recurrence_recovery.tsv", sep="\t", index=False)
    if not plots:
        return
    from matplotlib.figure import Figure
    fig = Figure(figsize=(15, 4.6), constrained_layout=True)
    trade, pooled, stratified = fig.subplots(1, 3)
    exponent = valid["proband_exponent"] if "proband_exponent" in valid else valid.proband_scaling.astype(float)
    dots = trade.scatter(valid.gene_partial_auc, valid.proband_partial_auc, c=exponent,
                         vmin=0, vmax=1, s=22, alpha=.8)
    fig.colorbar(dots, ax=trade, label="Training exponent")
    trade.plot(frontier.gene_partial_auc, frontier.proband_partial_auc, color="#b54223", label="Pareto frontier")
    for row, marker, size in zip(optima, ("*", "o", "s"), (160, 100, 60)):
        trade.scatter(row["gene_partial_auc"], row["proband_partial_auc"], marker=marker,
                      s=size, facecolors="none", edgecolors="black", label=row["objective"], zorder=4)
    trade.set(title="Full-panel cross-validation", xlabel="Gene partial AUC", ylabel="Proband partial AUC")
    x = np.linspace(0, 100 * params["optimisation"]["partial_auc_limit"], 501)
    pooled.plot(x, recovery_curve(outer, x), label="Genes")
    pooled.plot(x, recovery_curve(outer, x, outer.proband_count), ls="--", label="Probands")
    for label, group in outer.groupby(groups, observed=True):
        unit = "proband" if label == "1" else "probands"
        stratified.plot(x, recovery_curve(group, x), label=f"{label} {unit} (n={len(group)})")
    peak = max(line.get_ydata().max() for ax in (pooled, stratified) for line in ax.lines)
    ymax = min(101, 1.12 * max(x[-1], peak))
    for ax, title in ((pooled, "Held-out recovery"), (stratified, "Gene recovery by recurrence")):
        ax.plot(x, x, ":", color="grey", label="Random")
        ax.set(title=title, xlabel="Top candidates (%)", ylabel="Recovered (%)", xlim=(0, x[-1]), ylim=(0, ymax))
    for ax in (trade, pooled, stratified):
        ax.legend(fontsize=8, frameon=False)
        ax.grid(alpha=.18)
    model_label = "MANGO" if name == "go" else "hu.MAP RWR"
    fig.suptitle(f"{model_label} | Gene and proband recovery")
    for ext in ("pdf", "png"):
        fig.savefig(root / f"recovery_tradeoff.{ext}", dpi=180)


def report_results(root, name, final, inner, outer, changes, paired, params, plots):
    config = params["optimisation"]
    limit, seed = config["partial_auc_limit"], config["random_seed"]
    if "proband_count" in outer:
        recovery_diagnostics(root, name, final, outer, params, plots)
    recovery_table(name, outer, params).to_csv(root / "recovery.tsv", sep="\t", index=False)
    if "partner_status" in outer:
        cv.stratify(root, outer, params, plots, "grouped" in outer)
    table = stability_table(final, inner)
    table.to_csv(root / "parameter_stability.tsv", sep="\t")
    if plots:
        plot_stability(root, name, table)
        plot_optimisation(root, name, final, inner, outer, limit, seed)
        plot_sensitivity(root, name, final, limit)
        if "grouped" in outer:
            changes = changes.assign(block=changes.Key.map(outer.set_index("Key").block))
        plot_comparison(root, name, changes, paired, limit, seed)
    valid = changes.dropna(subset=["gain_pp"])
    scores = {}
    for prefix in ("default", "optimised"):
        ranks = valid.filter(regex=f"^{prefix}_rank").rename(columns=lambda k: k[len(prefix)+1:])
        ranks["n_candidates"] = valid.n_candidates
        if "proband_count" in outer:
            ranks["proband_count"] = valid.Key.map(outer.set_index("Key").proband_count)
        scores[prefix] = metrics(ranks, params) if len(valid) else dict.fromkeys(metrics(outer, params), np.nan)
    return [dict(model=name, n_paired=len(valid), n_evaluated=len(outer), metric=k,
                 default=v, optimised=scores["optimised"][k], optimised_minus_default=scores["optimised"][k]-v)
            for k, v in scores["default"].items()]


def regenerate(source, destination):
    from ast import literal_eval
    from .params import load_params

    params = load_params(source / "optimised_params.toml")
    models = pd.read_csv(source / "optimisation_summary.tsv", sep="\t").model
    comparisons = []
    for name in models:
        if name not in ("go", "humap"):
            raise ValueError(f"Unknown model {name}")
        def read(stem):
            return pd.read_csv(source / name / f"{stem}.tsv", sep="\t", keep_default_na=False,
                               na_values=[""], float_precision="round_trip")
        final, inner = read("parameter_search"), read("inner_searches")
        if name == "go":
            for frame in (final, inner):
                frame["aspect_weights"] = frame.aspect_weights.map(literal_eval)
        genes = read("rank_changes").dropna(subset=["outer_fold"])
        changes = genes.drop_duplicates("Key").copy()
        changes["outlier"] = changes.outlier.astype(bool)
        changes["Gene"] = changes.Key.map(genes.groupby("Key").Gene.agg(list))
        root = destination / name
        root.mkdir(parents=True, exist_ok=True)
        comparisons.extend(report_results(root, name, final, inner, read("outer_validation"),
                                          changes, read("paired_performance"), params, True))
    pd.DataFrame(comparisons).to_csv(destination / "default_vs_optimised.tsv", sep="\t", index=False)
    status = source / "grouped_status.tsv"
    if status.exists() and pd.read_csv(status, sep="\t").status.eq("evaluated").any():
        regenerate(source / "grouped", destination / "grouped")
