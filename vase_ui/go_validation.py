"""Leave one causative gene out of GO term weighting and measure its recovery."""

from collections.abc import Mapping
from fractions import Fraction
from functools import lru_cache
from math import isclose, lcm
from pathlib import Path

import numpy as np
import pandas as pd

from .params import load_params
from .scoring import Seeds, leave_one_out, retrieval, training_weights


ASPECTS = ("F", "P", "C")
ASPECT_NAMES = {"F": "Molecular function", "P": "Biological process", "C": "Cellular component"}
RANK_FIELDS = ("rank_min", "rank_max", "rank_percent")
VALIDATION_COLUMNS = [
    "Gene", "Key", "status", "n_training", "n_candidates", "rank_min", "rank_max",
    "rank_percent", "mean_go_enrichment", "n_terms",
    *(f"{a}_{key}" for a in ASPECTS for key in RANK_FIELDS),
]


def add_mango_percentile(scores: pd.DataFrame) -> None:
    """Rank the weighted mean once over the score table, before cohort filtering."""
    if "mean_go_enrichment" not in scores:
        fields = [f"{a}_enrichment_norm" for a in ASPECTS]
        scores["mean_go_enrichment"] = scores[fields].mean(axis=1, skipna=False)
    if "mean_go_enrichment_norm" not in scores:
        scores["mean_go_enrichment_norm"] = scores["mean_go_enrichment"].rank(method="min", pct=True)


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


@lru_cache(maxsize=512)
def aspect_ratio(weights):
    """Use small integer ratios to preserve tied rank sums, e.g. three rounded thirds."""
    parts = [Fraction(w).limit_denominator(1_000_000) for w in weights]
    scale = lcm(*(part.denominator for part in parts))
    if scale > 1_000_000 or any(not isclose(float(p), w, rel_tol=1e-14) for p, w in zip(parts, weights)):
        return weights
    return tuple(int(p * scale) for p in parts)


class GoModel:
    """Use one incidence representation for production, validation and grid search."""

    missing_status = "no GO annotations"

    def __init__(self, records):
        self.keys = list(records)
        self.matrices = [_incidence(records, aspect) for aspect in ASPECTS]
        self._last = None

    def validate(self, seeds, settings):
        folds = leave_one_out(self, seeds, settings, "mean_go_enrichment", self.aspect_retrieval)
        return folds.reindex(columns=VALIDATION_COLUMNS)

    def aspect_retrieval(self, training, held, settings):
        """Rank each aspect against the same candidates, even for zero-weight aspects."""
        self.aspects(training, settings)
        streams = [retrieval(column, training, held) for column in self.ranks.T]
        for ranks in zip(*streams, strict=True):
            yield {f"{a}_{k}": rank[k] for a, rank in zip(ASPECTS, ranks) for k in RANK_FIELDS}

    def details(self, i, settings):
        return {"n_terms": sum(m[3][i] for m in self.matrices)}

    def aspects(self, training, settings):
        # Consecutive aspect-weight trials share the same three percentile vectors.
        beta, gamma = settings["frequency_exponent"], settings["annotation_exponent"]
        training = training_weights(training, settings)
        signature = beta, gamma, training.tobytes()
        if signature != self._last:
            raw = {}
            for aspect, (rows, terms, frequencies, lengths) in zip(ASPECTS, self.matrices):
                counts = np.bincount(terms, weights=training[rows])
                try:
                    with np.errstate(divide="raise", over="raise", invalid="raise"):
                        term_weights = counts / frequencies ** beta
                        totals = np.bincount(rows, weights=term_weights[terms], minlength=len(training))
                        raw[aspect] = totals / np.maximum(lengths, 1.) ** gamma
                except FloatingPointError as error:
                    raise ValueError("GO exponents exceed the numerical range of this dataset") from error
            self.raw = pd.DataFrame(raw)
            self.ranks = self.raw.rank(method="min").to_numpy()
            self._last = signature
        return self.raw

    def score(self, training, settings):
        self.aspects(training, settings)
        weights = aspect_ratio(tuple(settings["aspect_weights"]))
        return np.average(self.ranks, weights=weights, axis=1) / len(self.keys)


def validate_genes(genes: pd.DataFrame, records: Mapping[str, Mapping], settings=None) -> pd.DataFrame:
    model = GoModel(records)
    seeds = Seeds(genes, model.keys, model.missing_status)
    return model.validate(seeds, settings or load_params()["go"])


def aspect_folds(folds):
    """Older validation files have only the combined ranks."""
    for aspect in ASPECTS:
        fields = {f"{aspect}_{k}": k for k in RANK_FIELDS}
        if fields.keys() <= set(folds.columns):
            yield aspect, folds.filter(items=["n_candidates", "proband_count", *fields]).rename(columns=fields)


def recovery_curve(evaluated: pd.DataFrame, percentages: np.ndarray, weights=None) -> np.ndarray:
    """Expected fraction recovered at each cutoff with ties broken uniformly.

    Interpolate within rank intervals, so an entirely tied ranking follows
    the random baseline even for small candidate sets.
    """
    low = evaluated["rank_min"].to_numpy() - 1
    high = evaluated["rank_max"].to_numpy()
    cutoffs = percentages[:, None] * evaluated["n_candidates"].to_numpy() / 100
    fractions = np.clip((cutoffs - low) / (high - low), 0, 1)
    return 100 * np.average(fractions, axis=1, weights=weights)
