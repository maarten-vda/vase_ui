"""Sparse hu.MAP 3 protein diffusion and accession-level validation."""

import csv
from pathlib import Path

import networkx as nx
import numpy as np
import pandas as pd
from scipy.sparse import diags

from . import reference_data
from .scoring import Seeds, leave_one_out, training_weights


class ConvergenceError(ValueError):
    """A finite iteration budget failed to reach the requested tolerance."""


class Humap:
    missing_status = "absent from hu.MAP"

    def __init__(self, path):
        graph = nx.Graph()
        with Path(path).open(encoding="utf-8-sig") as stream:
            for line, fields in enumerate(csv.reader(stream, delimiter="\t"), 1):
                if not fields:
                    continue
                if line == 1 and fields[:2] == ["uniprot1", "uniprot2"]:
                    continue
                if len(fields) != 3 or not fields[0] or not fields[1]:
                    raise ValueError(f"Expected two accessions and a probability at {path} line {line}")
                a, b, probability = fields
                weight = float(probability)
                if not 0 <= weight <= 1 or a == b or graph.has_edge(a, b):
                    raise ValueError(f"Invalid or repeated hu.MAP pair at {path} line {line}")
                graph.add_edge(a, b, weight=weight)
        if not graph:
            raise ValueError("Empty hu.MAP network")
        self.keys = sorted(graph)
        self.adjacency = nx.to_scipy_sparse_array(graph, nodelist=self.keys, format="csr")
        self._current = None

    def operator(self, settings):
        threshold = settings["minimum_interaction_score"]
        exponent = settings["degree_exponent"]
        if self._current != (threshold, exponent):
            # Threshold edges, keeping the original nodes (including any isolates).
            adjacency = self.adjacency.copy()
            adjacency.data[adjacency.data < threshold] = 0
            adjacency.eliminate_zeros()
            self.degree = np.asarray(adjacency.sum(axis=1)).ravel()
            d = np.where(self.degree > 0, self.degree, 1.)
            # Similar to A D^-1 on non-isolates for every exponent. At 1/2
            # this reproduces symmetric D^(-1/2) A D^(-1/2).
            self.matrix = (diags(d ** -exponent) @ adjacency @ diags(d ** (exponent - 1))).tocsr()
            self._current = threshold, exponent
        return self.matrix

    def details(self, i, settings):
        self.operator(settings)
        return {"weighted_degree": self.degree[i]}

    def score(self, training, settings):
        if not training.any():
            raise ValueError("No training genes matched the hu.MAP network")
        matrix = self.operator(settings)
        alpha = settings["alpha"]
        training = training_weights(training, settings)
        initial = training / training.sum()
        restart = alpha * initial
        scores = initial
        for iteration in range(1, settings["max_iterations"] + 1):
            self.last_iterations = iteration
            updated = (1 - alpha) * (matrix @ scores) + restart
            if np.abs(updated - scores).sum() < settings["tolerance"]:
                return updated
            scores = updated
        raise ConvergenceError(f"hu.MAP did not converge in {settings['max_iterations']} iterations "
                               f"(tolerance {settings['tolerance']}). Increase max_iterations.")


def generate_scores(genes, path, params):
    model = Humap(params["references"]["humap"])
    settings = params["humap"]
    seeds = Seeds(genes, model.keys, model.missing_status)
    weights = training_weights(seeds.weights, settings)
    raw = model.score(seeds.weights, settings)
    folds = leave_one_out(model, seeds, settings, "humap_score")
    proteins = reference_data.load_uniprot_db()
    scores = pd.DataFrame({
        "Key": model.keys,
        "Gene": [proteins.get(key, {}).get("gene_symbol") or seeds.names.get(i, "")
                 for i, key in enumerate(model.keys)],
        "humap_score": raw,
        "humap_score_norm": pd.Series(raw).rank(method="min", pct=True),
        "humap_is_seed": seeds.weights > 0,
        "seed_weight": weights / weights.sum(),
        "weighted_degree": model.degree,
    })
    scores.sort_values("humap_score", ascending=False, kind="stable").to_csv(path, sep="\t", index=False)
    folds.to_csv(path.with_name(f"{path.stem}_validation.tsv"), sep="\t", index=False)
    print(f"Saved hu.MAP scores to {path} ({len(seeds.names)} seeds, {len(seeds.missing)} unmatched)")
