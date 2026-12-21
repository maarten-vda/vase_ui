"""HPO profile similarity with a local multiple-inheritance ontology."""

from collections import Counter
from collections.abc import Callable, Mapping
from functools import lru_cache
from graphlib import CycleError, TopologicalSorter
import json
from math import fsum, log
from pathlib import Path

METRICS = ("jaccard", "ancestor_jaccard", "simgic", "resnik_bma", "lin_bma", "jiang_bma")
ROOT = "HP:0000001"
Hierarchy = Mapping[str, list[str]]
Profile = frozenset[str]
Scorer = Callable[[Profile, Profile], float]


def load_hierarchy(path: str | Path) -> dict[str, list[str]]:
    """Require an acyclic, rooted graph with all parents present."""
    with Path(path).open(encoding="utf-8") as source:
        hierarchy = json.load(source)
    if not isinstance(hierarchy, dict) or hierarchy.get(ROOT) != []:
        raise ValueError(f"{path} requires HPO root {ROOT} with no parents")
    for term, parents in hierarchy.items():
        if (not isinstance(parents, list) or (term != ROOT and not parents)
                or any(not isinstance(p, str) or p not in hierarchy for p in parents)):
            raise ValueError(f"{path} has invalid HPO parents for {term}")
    try:
        TopologicalSorter(hierarchy).prepare()
    except CycleError as error:
        raise ValueError(f"{path} contains a cycle in the HPO hierarchy") from error
    return hierarchy


def _ancestor_lookup(hierarchy: Hierarchy) -> Callable[[str], Profile]:
    # Profiles usually cover only a small part of HPO. Expand reachable terms once.
    @lru_cache(maxsize=None)
    def ancestors(term: str) -> Profile:
        return frozenset((term,)).union(*(ancestors(p) for p in hierarchy.get(term, ())))

    return ancestors


def ancestor_sets(hierarchy: Hierarchy) -> dict[str, Profile]:
    """All ancestors including the term itself, once even for multiple paths."""
    ancestors = _ancestor_lookup(hierarchy)
    return {term: ancestors(term) for term in hierarchy}


def intrinsic_ic(hierarchy: Hierarchy) -> dict[str, float]:
    """Seco IC using unique descendant counts including the term itself."""
    if len(hierarchy) < 2:
        return dict.fromkeys(hierarchy, 0.0)
    descendants = Counter()
    for lineage in ancestor_sets(hierarchy).values():
        descendants.update(lineage)
    scale = log(len(hierarchy))
    return {term: 1 - log(count) / scale for term, count in descendants.items()}


def jaccard(a: Profile, b: Profile) -> float:
    shared = len(a & b)
    total = len(a) + len(b) - shared
    return shared / total if total else 0.0


def make_scorer(
    metric: str, hierarchy: Hierarchy | None = None, ic: Mapping[str, float] | None = None,
) -> Scorer:
    """Build a profile scorer with caches scoped to one metric and reference.

    Unknown IDs are isolated terms with unit information content. Empty profiles
    and undefined zero-denominator similarities provide no evidence of overlap.
    """
    if metric not in METRICS:
        raise ValueError(f"Unknown phenotype metric {metric!r}")
    if metric == "jaccard":
        return jaccard
    if not hierarchy:
        raise ValueError(f"{metric} requires an HPO hierarchy")
    ancestors = _ancestor_lookup(hierarchy)

    @lru_cache(maxsize=16384)
    def expand(profile: Profile) -> Profile:
        return frozenset().union(*(ancestors(t) for t in profile)) - {ROOT}

    if metric == "ancestor_jaccard":
        return lambda a, b: jaccard(expand(a), expand(b))
    if ic is None:
        raise ValueError(f"{metric} requires HPO information content")

    def weight(term: str) -> float:
        return ic.get(term, 1.0)

    if metric == "simgic":
        @lru_cache(maxsize=16384)
        def total(profile: Profile) -> float:
            return fsum(map(weight, expand(profile)))

        def simgic(a: Profile, b: Profile) -> float:
            shared = fsum(map(weight, expand(a) & expand(b)))
            union = total(a) + total(b) - shared
            return shared / union if union else 0.0

        return simgic

    @lru_cache(maxsize=131072)
    def term_score(x: str, y: str) -> float:
        common = ancestors(x) & ancestors(y)
        if not common:
            return 0.0
        mica = max(map(weight, common))
        if metric == "resnik_bma":
            return mica
        combined = weight(x) + weight(y)
        if metric == "lin_bma":
            return 2 * mica / combined if combined else 0.0
        # Jiang–Conrath distance converted to similarity.
        return 1 / (1 + (combined - 2 * mica))

    def best_match_average(a: Profile, b: Profile) -> float:
        if not a or not b:
            return 0.0
        # Find both directional maxima in one pass without storing a score matrix.
        columns = tuple(b)
        best_a = []
        best_b = [0.0] * len(columns)
        for x in a:
            best = 0.0
            for i, y in enumerate(columns):
                value = term_score(x, y) if x <= y else term_score(y, x)
                if value > best:
                    best = value
                if value > best_b[i]:
                    best_b[i] = value
            best_a.append(best)
        return (fsum(best_a) / len(a) + fsum(best_b) / len(b)) / 2

    return best_match_average
