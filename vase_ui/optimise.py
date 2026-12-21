"""Tune on inner folds, measure retrieval on unseen outer folds, then refit."""

from copy import deepcopy
from . import complex_validation as cv
from itertools import combinations, product
from pathlib import Path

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


def splits(indices, count, rng, blocks=None):
    """Reduce the fold count for small panels, always retaining training examples."""
    if blocks is not None:
        yield from cv.grouped_splits(indices, count, rng, blocks)
        return
    for held in np.array_split(rng.permutation(indices), min(count, len(indices))):
        yield np.setdiff1d(indices, held), held


def grid(settings):
    # Group trials sharing the expensive operator or GO aspect ranks.
    names = (["minimum_interaction_score", "degree_exponent", "alpha", "tolerance", "max_iterations"]
             if "alpha" in settings else ["frequency_exponent", "annotation_exponent", "aspect_weights"])
    names.insert(2, "proband_scaling")
    return [dict(zip(names, values)) for values in product(*(settings[k] for k in names))]


def search(model, seeds, indices, trials, params, rng, blocks=None):
    results = [[] for _ in trials]
    iterations = [[] for _ in trials]
    failed = set()
    for train, held in splits(indices, params["optimisation"]["inner_folds"], rng, blocks):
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
            results[i].extend(retrieval(scores, weights, held))
    rows = []
    for i, settings in enumerate(trials):
        row = dict(trial=i, **settings, status="nonconvergent" if i in failed else "evaluated")
        if iterations[i]:
            row["mean_iterations"] = np.mean(iterations[i])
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


def nested_cv(model, seeds, name, params, blocks=None):
    config = params["optimisation"]
    trials = grid(config[name])
    if len(seeds.indices) < 3:
        raise ValueError(f"{name} optimisation requires at least three distinct mapped accessions")
    rng = np.random.default_rng(config["random_seed"])
    rows, searches = [], []
    outer = list(splits(seeds.indices, config["outer_folds"], rng, blocks))
    if any(len(train) < 2 for train, _ in outer):
        raise ValueError("Each outer training set needs two accessions. Increase outer_folds.")
    for fold, (train, held) in enumerate(outer, 1):
        print(f"{name} outer fold {fold}/{len(outer)} ({len(trials)} settings)", flush=True)
        winner, scores, table = search(model, seeds, train, trials, params, rng, blocks)
        searches.append(table.assign(outer_fold=fold))
        ranks = retrieval(scores, seeds.training(train), held)
        for i, rank in zip(held, ranks):
            rows.append(dict(outer_fold=fold, trial=winner, Key=model.keys[i], Gene=seeds.names[i],
                             n_training=len(train), score=scores[i], **rank))
    # Outer results estimate performance only. Repeat selection on all accessions for deployment.
    winner, _, final = search(model, seeds, seeds.indices, trials, params, rng, blocks)
    return trials[winner], pd.DataFrame(rows), pd.concat(searches, ignore_index=True), final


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
    selected = deepcopy(params)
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
        settings, outer, inner, final = nested_cv(model, seeds, name, params)
        cv.annotate(outer, membership, blocks)
        changes, paired = compare_ranks(model, seeds, outer, params[name], params)
        changes["Gene"] = changes.Key.map(lambda key: sorted(aliases[key]))
        genes_table = pd.concat([changes.explode("Gene"), pd.DataFrame(seeds.missing)], ignore_index=True)
        selected[name] = settings
        root = directory / name
        root.mkdir(exist_ok=True)
        for filename, frame in [("rank_changes", genes_table), ("paired_performance", paired),
                                ("parameter_search", final), ("outer_validation", outer),
                                ("inner_searches", inner),
                                ("unmatched", pd.DataFrame(seeds.missing, columns=["Gene", "Key", "status"]))]:
            frame.to_csv(root / f"{filename}.tsv", sep="\t", index=False)
        comparisons.extend(report_results(root, name, final, inner, outer, changes, paired, params, plots))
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
        settings, outer, inner, final = nested_cv(model, grouped_seeds, name, params, labels)
        cv.annotate(outer, membership, blocks)
        outer["grouped"] = True
        changes, paired = compare_ranks(model, grouped_seeds, outer, params[name], params)
        changes["Gene"] = changes.Key.map(lambda key: sorted(aliases[key]))
        grouped[name] = settings
        root = directory / "grouped" / name
        root.mkdir(parents=True, exist_ok=True)
        for filename, frame in [("rank_changes", changes.explode("Gene")), ("paired_performance", paired),
                                ("parameter_search", final), ("outer_validation", outer), ("inner_searches", inner)]:
            frame.to_csv(root / f"{filename}.tsv", sep="\t", index=False)
        group_comparisons.extend(report_results(root, name, final, inner, outer, changes, paired, params, plots))
        group_summary.append(dict(model=name, evaluated=len(outer), **metrics(outer, params)))
    gene_coverage(directory, panels, terms, network, membership)
    pd.DataFrame(status).to_csv(directory / "grouped_status.tsv", sep="\t", index=False)
    if grouped:
        folder = directory / "grouped"
        pd.DataFrame(group_summary).to_csv(folder / "optimisation_summary.tsv", sep="\t", index=False)
        pd.DataFrame(group_comparisons).to_csv(folder / "default_vs_optimised.tsv", sep="\t", index=False)
        write_params(folder / "optimised_params.toml", dict(params, **grouped))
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
    wins = inner[inner.selected].trial.value_counts()
    search_ax.scatter(valid.trial, valid.partial_auc, color=blue, s=18, alpha=.7,
                      label="Full-panel cross-validation")
    search_ax.scatter(winner.trial, winner.partial_auc, color=orange, marker="*",
                      s=145, label=f"Selected trial {winner.trial.iloc[0]}", zorder=4)
    search_ax.set(title="A   Parameter search", xlabel="Trial ID in parameter_search.tsv",
                  ylabel=f"Normalised partial AUC (top {cutoff:g}%)", ylim=(-.03, 1.05))
    search_ax.locator_params(axis="x", integer=True)
    search_ax.legend(loc="upper center", bbox_to_anchor=(.5, -.19), fontsize=8, frameon=False,
                     title=f"{len(valid)} of {len(final)} settings eligible", title_fontsize=9)

    x = np.linspace(0, cutoff, 501)
    for fold, group in outer.groupby("outer_fold"):
        recovery_ax.plot(x, recovery_curve(group, x), color=blue, alpha=.25,
                         label="Individual folds" if fold == 1 else None)
    confidence_band(recovery_ax, outer, x, seed, blue)
    recovery_ax.plot(x, recovery_curve(outer, x), color=blue, lw=2.5,
                     label=f"Pooled (partial AUC {partial_auc(outer, limit):.3f})")
    recovery_ax.plot(x, x, "--", color=orange, label="Random ranking")
    recovery_ax.set(title="B   Held-out recovery", xlabel="Top fraction of candidates (%)",
                    ylabel="Accessions recovered (%)", xlim=(0, cutoff), ylim=(0, 102))
    recovery_ax.legend(loc="upper center", bbox_to_anchor=(.5, -.19), fontsize=8, frameon=False,
                       title=f"{len(wins)} distinct winners across {wins.sum()} outer folds",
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

    table = final.copy()
    if name == "go":
        title = "GO similarity"
        weights = "Aspect weights (MF / BP / CC)"
        table[weights] = table.aspect_weights.map(lambda row: "/".join(f"{v:g}" for v in row))
        fields = ["frequency_exponent", "annotation_exponent", weights]
    else:
        title = "hu.MAP RWR"
        fields = ["alpha", "minimum_interaction_score", "degree_exponent",
                  "tolerance", "max_iterations"]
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
                 f"Mean normalised partial AUC (top {limit * 100:g}%) across eligible settings",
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
    right.set(xlim=(-.2, 1.2), ylabel=f"Normalised partial AUC (top {limit * 100:g}%)")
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
    fields = [key for key in final.columns if key in
              {"alpha", "degree_exponent", "minimum_interaction_score", "tolerance", "max_iterations",
               "frequency_exponent", "annotation_exponent", "aspect_weights", "proband_scaling"}]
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


def report_results(root, name, final, inner, outer, changes, paired, params, plots):
    config = params["optimisation"]
    limit, seed = config["partial_auc_limit"], config["random_seed"]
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
