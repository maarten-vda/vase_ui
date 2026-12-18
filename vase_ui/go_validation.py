"""Leave one causative gene out of GO term weighting and measure its recovery."""

from collections.abc import Mapping
from pathlib import Path

import numpy as np
import pandas as pd


ASPECTS = ("F", "P", "C")
VALIDATION_COLUMNS = [
    "Gene", "Key", "status", "n_training", "n_candidates", "rank_min", "rank_max",
    "rank_percent", "mean_go_enrichment", "n_terms",
]


def mean_go_score(function, process, component) -> float | None:
    """Require all three aspect percentiles, retaining genuine numeric zeros."""
    values = (function, process, component)
    if any(pd.isna(value) or value in ("", "N/A") for value in values):
        return None
    return sum(map(float, values)) / 3


def companion_paths(scores_path: str | Path) -> tuple[Path, Path]:
    path = Path(scores_path)
    return (path.with_name(f"{path.stem}_terms.tsv"), path.with_name(f"{path.stem}_validation.tsv"))


def term_counts(counts: tuple[pd.DataFrame, ...]) -> pd.DataFrame:
    """Keep the training weights and aspect for each real term."""
    frames = [table.assign(aspect=aspect) for aspect, table in zip(ASPECTS, counts, strict=True)]
    terms = pd.concat(frames, ignore_index=True)
    return terms[terms["GO_ID"].ne("") & terms["GO_ID"].notna()].sort_values(
        ["Count", "GO_ID"], ascending=[False, True]
    )


def _incidence(records: Mapping[str, Mapping], aspect: str):
    """Store only the accession and term indices of distinct annotations."""
    terms = {}
    rows, columns = [], []
    for i, entry in enumerate(records.values()):
        for term in dict.fromkeys(entry[aspect]):
            rows.append(i)
            columns.append(terms.setdefault(term, len(terms)))
    rows = np.asarray(rows, dtype=np.intp)
    columns = np.asarray(columns, dtype=np.intp)
    frequencies = np.bincount(columns) / len(records)
    return rows, columns, frequencies, np.bincount(rows, minlength=len(records))


def validate_genes(genes: pd.DataFrame, records: Mapping[str, Mapping]) -> pd.DataFrame:
    """Evaluate one fold per mapped accession, excluding every alias and duplicate.

    Each fold recomputes all term weights, raw scores and minimum percentile
    ranks. The fixed annotation background is shared with the main scorer.
    Only the final retrieval ranking excludes the remaining training genes.
    """
    lookup = {key: i for i, key in enumerate(records)}
    weights = np.zeros(len(records))
    symbols = {}
    rows = []
    for symbol, count, key in genes[[0, 1, 2]].itertuples(index=False, name=None):
        if key not in lookup:
            rows.append({"Gene": symbol, "Key": key, "status": "no GO annotations"})
            continue
        idx = lookup[key]
        weights[idx] += count
        symbols.setdefault(idx, set()).add(str(symbol))

    matrices = [_incidence(records, aspect) for aspect in ASPECTS] if symbols else []
    keys = list(records)
    for idx, aliases in symbols.items():
        row = {"Gene": ", ".join(sorted(aliases)), "Key": keys[idx],
               "n_training": len(symbols) - 1, "n_terms": sum(m[3][idx] for m in matrices)}
        rows.append(row)
        if len(symbols) < 2:
            row["status"] = "no other training genes"
            continue
        training = weights.copy()
        training[idx] = 0
        ranks = np.zeros(len(records))
        for accessions, terms, frequencies, lengths in matrices:
            # Recompute using the remaining seed genes. Subtracting a seed's
            # own score would leave its influence on the other candidates.
            term_weights = np.bincount(terms, weights=training[accessions]) / frequencies
            totals = np.bincount(accessions, weights=term_weights[terms], minlength=len(records))
            raw = totals / np.maximum(lengths, 1)
            ranks += pd.Series(raw).rank(method="min").to_numpy()
        candidates = ranks[training == 0]
        best = int(np.count_nonzero(candidates > ranks[idx])) + 1
        worst = int(np.count_nonzero(candidates >= ranks[idx]))
        row.update(status="evaluated", n_candidates=len(candidates), rank_min=best, rank_max=worst,
                   rank_percent=100 * (best + worst) / (2 * len(candidates)),
                   mean_go_enrichment=ranks[idx] / (3 * len(records)))
    return pd.DataFrame(rows, columns=VALIDATION_COLUMNS)


def recovery_curve(evaluated: pd.DataFrame, percentages: np.ndarray) -> np.ndarray:
    """Expected fraction recovered at each cutoff with ties broken uniformly.

    Interpolate within rank intervals, so an entirely tied ranking follows
    the random baseline even for small candidate sets.
    """
    low = evaluated["rank_min"].to_numpy() - 1
    high = evaluated["rank_max"].to_numpy()
    cutoffs = percentages[:, None] * evaluated["n_candidates"].to_numpy() / 100
    fractions = np.clip((cutoffs - low) / (high - low), 0, 1)
    return 100 * fractions.mean(axis=1)
