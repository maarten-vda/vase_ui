"""Shared gene input, accession-level folds and retrieval statistics."""

from collections import defaultdict
import csv
from hashlib import sha256
from pathlib import Path

import numpy as np
import pandas as pd

from vase_ui import aliases as identifiers
from . import reference_data


def score_fingerprint(name, frame):
    """Bind cutoffs to the scored accessions, ranks and seed status, independent of row order."""
    columns = (["Key", "mango_is_seed", "mean_go_enrichment_norm",
                "F_enrichment_norm", "P_enrichment_norm", "C_enrichment_norm"] if name == "go"
               else ["Key", "humap_is_seed", "humap_score_norm"])
    if not set(columns) <= set(frame):
        raise ValueError(f"Missing seed status or percentiles in {name} scores for recovery rules")
    data = frame[columns].sort_values("Key").to_csv(index=False, sep="\t", lineterminator="\n", float_format="%.15g")
    return sha256(data.encode("utf-8")).hexdigest()


def read_genes(path, *, offline=False, gene_map=None, aliases=None):
    """Return symbol, training weight and accession. Uniform inputs vote once per accession."""
    with Path(path).open(encoding="utf-8-sig", newline="") as stream:
        rows = [row for row in csv.reader(stream, delimiter="\t") if row and row != [""]]
    if not rows or len(rows[0]) not in (1, 2) or any(len(row) != len(rows[0]) for row in rows):
        raise ValueError("Expected a headerless list of gene symbols or a two-column gene/count TSV")
    uniform = len(rows[0]) == 1
    mapping = dict(reference_data.load_gene_map() if gene_map is None else gene_map)
    records = []
    seen = set()
    for row in rows:
        symbol = row[0].strip()
        count = "1" if uniform else row[1].strip()
        if not symbol or not count.isdecimal() or int(count) <= 0:
            raise ValueError("Expected a gene symbol and optional positive integer count, without a header")
        resolver = identifiers.current.get()
        symbol, key = resolver.seed(symbol, mapping)
        if key is None:
            if symbol not in mapping:
                mapping[symbol] = "" if offline else reference_data.uniprot_from_gene_name(symbol)
            key = resolver.protein(mapping[symbol])
        if aliases is not None:
            aliases.setdefault(key, set()).add(symbol)
        if uniform and key and key in seen:
            continue
        seen.add(key)
        records.append((symbol, int(count), key))
    return pd.DataFrame(records)


def training_weights(training, settings):
    """Apply weighting after aggregating aliases and masking held-out accessions."""
    exponent = float(settings.get("proband_scaling", settings.get("proband_exponent", 1)))
    return np.power(training, exponent, where=training > 0, out=np.zeros_like(training, dtype=float))


class Seeds:
    """Aggregate aliases before splitting so no held-out accession contributes to training."""

    def __init__(self, genes, keys, missing_status):
        lookup = {key: i for i, key in enumerate(keys)}
        self.weights = np.zeros(len(keys))
        self.missing = []
        aliases = defaultdict(set)
        for symbol, count, key in genes[[0, 1, 2]].itertuples(index=False, name=None):
            if key not in lookup:
                self.missing.append(dict(Gene=symbol, Key=key, status=missing_status))
                continue
            i = lookup[key]
            self.weights[i] += count
            aliases[i].add(symbol)
        self.names = {i: ", ".join(sorted(names)) for i, names in aliases.items()}
        self.indices = np.flatnonzero(self.weights)

    def training(self, indices):
        weights = np.zeros_like(self.weights)
        weights[indices] = self.weights[indices]
        return weights


def retrieval(scores, training, held):
    """Yield exact rank intervals within the fixed background minus training accessions."""
    candidates = scores[training == 0]
    for i in held:
        best = int(np.count_nonzero(candidates > scores[i])) + 1
        worst = int(np.count_nonzero(candidates >= scores[i]))
        yield dict(n_candidates=len(candidates), rank_min=best, rank_max=worst,
                   rank_percent=100 * (best + worst) / (2 * len(candidates)))


def leave_one_out(model, seeds, settings, score_name, extra_ranks=None):
    rows = list(seeds.missing)
    for i, symbol in seeds.names.items():
        row = dict(Gene=symbol, Key=model.keys[i], n_training=len(seeds.names) - 1,
                   **model.details(i, settings))
        rows.append(row)
        if not row["n_training"]:
            row["status"] = "no other training genes"
            continue
        training = seeds.weights.copy()
        training[i] = 0
        scores = model.score(training, settings)
        row.update(next(retrieval(scores, training, [i])))
        if extra_ranks is not None:
            row.update(next(extra_ranks(training, [i], settings)))
        row.update(status="evaluated", **{score_name: scores[i]})
    return pd.DataFrame(rows)
