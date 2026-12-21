"""Evaluate cohort HPO scores against known proband–gene diagnoses."""

from __future__ import annotations

from collections import defaultdict
from collections.abc import Callable, Iterable, Mapping
import csv
from dataclasses import dataclass, field
from functools import cache
from math import fsum, isfinite
from pathlib import Path
from statistics import median
from time import perf_counter
from typing import TYPE_CHECKING

import numpy as np

from .hpo_similarity import METRICS, Scorer, intrinsic_ic, load_hierarchy, make_scorer
from .reference_data import DATA_DIR

if TYPE_CHECKING:
    from .phenotypes import PhenotypeAnalysis


def load_diagnoses(path: str | Path) -> dict[str, set[str]]:
    """Read unique diagnoses, retaining textual IDs and multiple diagnoses per person."""
    diagnoses = defaultdict(set)
    with open(path, encoding="utf-8-sig", newline="") as source:
        rows = csv.reader(source, delimiter="\t")
        first = True
        for row in rows:
            fields = [field.strip() for field in row]
            if not fields or fields == [""]:
                continue
            if len(fields) != 2 or not all(fields):
                raise ValueError(
                    f"{path} line {rows.line_num} requires two tab-separated values "
                    "(proband_id and causative_gene)"
                )
            person, gene = fields
            if first:
                first = False
                if (person.lower(), gene.lower()) == ("proband_id", "causative_gene"):
                    continue
            diagnoses[person].add(gene)
    if not diagnoses:
        raise ValueError(f"{path} contains no diagnoses")
    return dict(diagnoses)


@dataclass
class MetricPlot:
    """Retain only plot coordinates when comparing the six analyses."""
    metric: str
    recovery: np.ndarray
    profiled: int
    causal: list[float] = field(default_factory=list)
    others: list[np.ndarray] = field(default_factory=list)
    genes: list[tuple[int, float, bool]] = field(default_factory=list)


def recovery_curve(ranks, profiled):
    """Recall at each integer review budget from 1 to 100, including unranked misses."""
    if not profiled:
        return np.full(100, np.nan)
    return np.searchsorted(np.sort(ranks), np.arange(1, 101), side="right") / profiled


def _plot_data(metric, curve, profiled, diagnoses, analysis, candidates):
    from scipy.stats import rankdata

    plot = MetricPlot(metric, curve, profiled)
    causal = set()
    for person, scores in candidates.items():
        known = diagnoses[person].intersection(scores)
        causal.update(known)
        if not known or len(known) == len(scores):
            continue
        # Restrict both distributions to probands with a rankable case and comparator.
        ranks = rankdata(-np.fromiter(scores.values(), dtype=float))
        mask = np.fromiter((gene in known for gene in scores), dtype=bool)
        plot.causal.extend(ranks[mask])
        plot.others.append(ranks[~mask])
    for gene, people in analysis.carriers.items():
        z = analysis.z_scores.get(gene)
        if z is not None and any(p in diagnoses for p in people):
            plot.genes.append((analysis.summaries[gene]["n_phenotyped_families"], z, gene in causal))
    return plot


def _thresholds(writer, metric, diagnoses, analysis, profiled):
    """Compare pre-specified BH cutoffs without fitting a rule to the diagnoses."""
    tested = {g: row["HPO_FDR"] for g, row in analysis.summaries.items()
              if row.get("HPO_FDR") is not None}
    for limit in (0.01, 0.05, 0.10):
        hits = {g for g, q in tested.items() if q <= limit}
        recovered = sum(p in analysis.carriers[g] for p, genes in diagnoses.items()
                        for g in hits.intersection(genes))
        writer.writerow([metric, limit, len(tested), len(hits), profiled, recovered,
                         recovered / profiled if profiled else None])


def _candidates(diagnoses, analysis):
    candidates = defaultdict(dict)
    for gene, people in analysis.carriers.items():
        score = analysis.z_scores.get(gene)
        if score is None or not isfinite(score):
            continue
        for person in people:
            if person in diagnoses:
                candidates[person][gene] = score

    return candidates


def _ranks(diagnoses, analysis, candidates):
    """Rank within each proband's carried genes. A tie receives its average rank."""
    for person, genes in sorted(diagnoses.items()):
        scores = candidates[person]
        for gene in sorted(genes):
            rank = None
            if person not in analysis.profiles:
                status = "unprofiled_or_outside_cohort"
            elif gene not in analysis.carriers:
                status = "gene_absent"
            elif person not in analysis.carriers[gene]:
                status = "not_carried"
            elif gene not in scores:
                status = "no_z_score"
            else:
                status = "ranked"
                z = scores[gene]
                higher = sum(value > z for value in scores.values())
                tied = sum(value == z for value in scores.values())
                rank = higher + (tied + 1) / 2
            yield person, gene, status, len(scores), rank, scores.get(gene)


def write_comparison(
    prefix: str | Path, diagnoses: Mapping[str, set[str]],
    results: Iterable[tuple[str, PhenotypeAnalysis, float]], plot_data: list[MetricPlot] | None = None,
) -> None:
    """Report each unique diagnosis once per metric.

    Recall and MRR include misses for every profiled diagnosis without a rank.
    Median rank and Z-score describe only the rankable subset.
    """
    with (
        open(f"{prefix}_phenotype_metrics.tsv", "w", encoding="utf-8", newline="") as summary,
        open(f"{prefix}_phenotype_ranks.tsv", "w", encoding="utf-8", newline="") as details,
        open(f"{prefix}_phenotype_thresholds.tsv", "w", encoding="utf-8", newline="") as thresholds,
    ):
        limits = csv.writer(thresholds, delimiter="\t", lineterminator="\n")
        limits.writerow(["metric", "max_HPO_FDR", "n_tested_genes", "n_passing_genes",
                         "n_profiled", "n_recovered", "recall"])
        metrics = csv.writer(summary, delimiter="\t", lineterminator="\n")
        rows = csv.writer(details, delimiter="\t", lineterminator="\n")
        metrics.writerow([
            "metric", "ic_method", "n_diagnoses", "n_profiled", "n_ranked",
            "median_causal_gene_rank", "recall_at_1", "recall_at_5", "recall_at_10",
            "mean_reciprocal_rank", "median_causal_gene_z_score", "runtime_seconds",
            "recovery_auc_10", "recovery_auc_100",
        ])
        rows.writerow([
            "metric", "ic_method", "proband_id", "causative_gene", "status", "n_candidates",
            "rank", "z_score",
        ])
        for metric, analysis, runtime in results:
            ic_method = "" if metric in ("jaccard", "ancestor_jaccard") else "intrinsic"
            ranks, z_scores = [], []
            count = profiled = 0
            candidates = _candidates(diagnoses, analysis)
            for person, gene, status, size, rank, z in _ranks(diagnoses, analysis, candidates):
                rows.writerow([metric, ic_method, person, gene, status, size, rank, z])
                count += 1
                profiled += person in analysis.profiles
                if rank is not None:
                    ranks.append(rank)
                    z_scores.append(z)
            curve = recovery_curve(ranks, profiled)
            _thresholds(limits, metric, diagnoses, analysis, profiled)
            if plot_data is not None:
                plot_data.append(_plot_data(metric, curve, profiled, diagnoses, analysis, candidates))
            del candidates
            metrics.writerow([
                metric, ic_method, count, profiled, len(ranks), median(ranks) if ranks else None,
                *(curve[k - 1] if profiled else None for k in (1, 5, 10)),
                fsum(1 / r for r in ranks) / profiled if profiled else None,
                median(z_scores) if z_scores else None, runtime,
                *(curve[:k].mean() if profiled else None for k in (10, 100)),
            ])
            # Release this metric's caches before the generator computes the next.
            del analysis


@cache
def _hierarchy():
    return load_hierarchy(DATA_DIR / "hpo_hierarchy.json")


@cache
def _information_content():
    return intrinsic_ic(_hierarchy())


def evaluate_metrics(
    analyse: Callable[[Scorer], PhenotypeAnalysis], metric: str,
    diagnoses: Mapping[str, set[str]] | None, prefix: str | Path | None,
    plot_data: list[MetricPlot] | None = None,
) -> PhenotypeAnalysis:
    """Reuse the selected analysis for the workbook and stream the other metrics."""
    comparing = diagnoses is not None
    hierarchy = _hierarchy() if comparing or metric != "jaccard" else None
    ic = _information_content() if comparing or metric not in ("jaccard", "ancestor_jaccard") else None
    if not comparing:
        return analyse(make_scorer(metric, hierarchy, ic))
    if prefix is None:
        raise ValueError("A report prefix is required to compare HPO metrics")

    selected = None

    def results():
        nonlocal selected
        for name in METRICS:
            print(f"Evaluating HPO similarity using {name}...")
            start = perf_counter()
            analysis = analyse(make_scorer(name, hierarchy, ic))
            elapsed = perf_counter() - start
            if name == metric:
                selected = analysis
            yield name, analysis, elapsed
            del analysis

    write_comparison(prefix, diagnoses, results(), plot_data)
    if selected is None:
        raise ValueError(f"Unknown phenotype metric {metric!r}")
    return selected
