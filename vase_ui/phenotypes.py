"""Offline HPO comparisons and matched permutation tests for affected carriers."""

from collections import Counter, defaultdict
from collections.abc import Callable, Collection, Iterator, Mapping
import csv
from dataclasses import dataclass, field
from functools import lru_cache
from itertools import combinations, groupby
from math import fsum
from pathlib import Path
import re

import numpy as np
import pandas as pd

from .hpo_similarity import Scorer, jaccard
from .params import DEFAULTS


PhenotypeProfiles = dict[str, frozenset[str]]
EXCEL_MAX_ROWS = 1_048_576
# The bins record floor(log2(number of HPO IDs)) for each profiled proband.
FamilyBins = tuple[int, ...]
# One (all probands' bins, carriers' bins) entry per phenotyped carrier family.
Layout = tuple[tuple[FamilyBins, FamilyBins], ...]
SimilarityLookup = Callable[[np.ndarray, np.ndarray], np.ndarray]


@dataclass
class PhenotypeAnalysis:
    """Keep the cohort and observed carriers for writing rows without storing all pairs."""

    profiles: PhenotypeProfiles
    families: dict[str, str]
    carriers: dict[str, tuple[str, ...]]
    summaries: dict[str, dict[str, int | float | None]]
    z_scores: dict[str, float | None] = field(default_factory=dict)
    scorer: Scorer = jaccard


def load_phenotypes(path: str | Path) -> PhenotypeProfiles:
    """Read one participant and HPO term per TSV row, preserving textual IDs."""
    terms = defaultdict(set)
    with open(path, encoding="utf-8-sig", newline="") as source:
        rows = csv.reader(source, delimiter="\t")
        columns = None
        hpo_id = re.compile(r"HP:[0-9]{7}")
        for row in rows:
            fields = [value.strip() for value in row]
            if columns is None:
                names = [value.lower() for value in fields]
                if "hpo_id" in names and ("proband_id" in names or "participant_id" in names):
                    person = "proband_id" if "proband_id" in names else "participant_id"
                    columns = names.index(person), names.index("hpo_id")
                    continue
                if len(fields) < 2 or not all(fields[:2]):
                    continue
                if len(fields) != 2 or not any(hpo_id.fullmatch(value) for value in fields):
                    raise ValueError(
                        f"{path} line {rows.line_num} requires two tab-separated IDs "
                        "(one in the form HP:0000001) or participant_id and hpo_id headers"
                    )
                columns = (1, 0) if hpo_id.fullmatch(fields[0]) else (0, 1)

            person_col, term_col = columns
            if len(fields) <= max(columns):
                continue
            participant, term = fields[person_col], fields[term_col]
            if not participant or not term:
                continue
            if not hpo_id.fullmatch(term):
                raise ValueError(f"{path} line {rows.line_num} requires an HPO ID in the form HP:0000001")
            terms[participant].add(term)
    return {participant: frozenset(profile) for participant, profile in terms.items()}


def _profiled_families(
    profiles: PhenotypeProfiles, dfs: Mapping[str, pd.DataFrame], proband_ids: Collection[str],
    pedigree: pd.DataFrame | None,
) -> dict[str, str]:
    """Restrict the background to profiled probands on the current cohort's family sheets."""
    available = {p for p in map(str, proband_ids) if profiles.get(p)}
    declared = {}
    if pedigree is not None:
        for person, family in pedigree[["individual_id", "family_id"]].itertuples(index=False, name=None):
            if str(person) in available:
                declared[str(person)] = str(family)

    families = {}
    for family, sheet in dfs.items():
        for person in available.intersection(map(str, sheet.columns)):
            if pedigree is not None and declared.get(person) != str(family):
                continue
            if person in families and families[person] != str(family):
                raise ValueError(f"Ambiguous family for participant {person!r} in HPO comparisons")
            families[person] = str(family)
    return families


def phenotype_pairs(
    profiles: PhenotypeProfiles, families: Mapping[str, str], participants: Collection[str],
    scorer: Scorer = jaccard,
) -> Iterator[tuple[str, str, float]]:
    """Compare HPO profiles once per unordered pair from different families."""
    for first, second in combinations(participants, 2):
        if families[first] != families[second]:
            yield first, second, scorer(profiles[first], profiles[second])


def _sample_indices(rng: np.random.Generator, size: int, count: int, draws: int) -> np.ndarray:
    """Draw independent ordered samples without replacement, one sample per row."""
    if count == size == 1:
        return np.zeros((draws, 1), dtype=int)
    if count == 1:
        return rng.integers(size, size=(draws, 1))
    if count * 4 >= size:
        rows = np.broadcast_to(np.arange(size), (draws, size))
        return rng.permuted(rows, axis=1)[:, :count]
    # For sparse draws avoid expanding the whole population for every permutation.
    # Each pick removes one slot, replacing it by the last remaining slot. Undo
    # those swaps in reverse to recover the original indices of subsequent picks.
    picks = rng.integers(size - np.arange(count), size=(draws, count))
    for j in range(count - 2, -1, -1):
        tail = picks[:, j + 1:]
        tail[tail == picks[:, j, None]] = size - 1 - j
    return picks


def _can_permute(layout: Layout, pools: Mapping[FamilyBins, np.ndarray]) -> bool:
    """A mere reordering of the same set of carriers supplies no comparison group."""
    for bins, entries in groupby(layout, key=lambda entry: entry[0]):
        carrier_bins = [subset for _, subset in entries]
        if len(carrier_bins) < len(pools[bins]) or len(set(carrier_bins)) > 1:
            return True
        # Some, but not all, members of a family in one bin carry variants.
        if any(0 < carrier_bins[0].count(b) < bins.count(b) for b in set(bins)):
            return True
    return False


def _draw_carriers(
    layout: Layout, pools: Mapping[FamilyBins, np.ndarray], draws: int, rng: np.random.Generator,
) -> Iterator[np.ndarray]:
    """Exchange whole families within strata, then members within the same HPO count bin."""
    for bins, entries in groupby(layout, key=lambda entry: entry[0]):
        subsets = [subset for _, subset in entries]
        pool = pools[bins]
        families = _sample_indices(rng, len(pool), len(subsets), draws)
        for family, subset in zip(families.T, subsets):
            if subset == bins:
                yield pool[family]
                continue
            members = []
            for b, count in Counter(subset).items():
                slots = _sample_indices(rng, bins.count(b), count, draws) + bins.index(b)
                members.append(pool[family[:, None], slots])
            yield np.column_stack(members)


def _similarities(profiles: list[frozenset[str]], scorer: Scorer = jaccard) -> SimilarityLookup:
    """Use a small dense lookup for common cohorts and bound memory for larger cohorts."""
    if scorer is jaccard and len(profiles) <= 2048:
        # Accumulate shared-term counts using an inverted index. At most 32 MiB.
        by_term = defaultdict(list)
        for index, terms in enumerate(profiles):
            for term in terms:
                by_term[term].append(index)
        scores = np.zeros((len(profiles), len(profiles)))
        for members in by_term.values():
            scores[np.ix_(members, members)] += 1
        sizes = np.array(list(map(len, profiles)))
        for i, row in enumerate(scores):
            row /= sizes[i] + sizes - row
        return lambda first, second: scores[first, second]

    if len(profiles) <= 2048:
        # Populate only pairs actually sampled. Repeated draws then use NumPy indexing.
        size = len(profiles)
        scores = np.full(size * size, np.nan)

        def matrix_lookup(first, second):
            indices = np.minimum(first, second) * size + np.maximum(first, second)
            missing = np.isnan(scores[indices])
            if missing.any():
                for index in np.unique(indices[missing]):
                    i, j = divmod(index, size)
                    scores[index] = scorer(profiles[i], profiles[j])
            return scores[indices]

        return matrix_lookup

    @lru_cache(maxsize=131072)
    def similarity(i, j):
        return scorer(profiles[i], profiles[j])

    def lookup(first, second):
        # Cache each unordered pair once, even when families swap positions.
        low, high = np.minimum(first, second), np.maximum(first, second)
        return np.fromiter((similarity(i, j) for i, j in zip(low, high)), float, len(first))
    return lookup


def _pair_count(layout: Layout) -> int:
    """Remove within-family pairs from all possible carrier pairs."""
    sizes = [len(subset) for _, subset in layout]
    return (sum(sizes) ** 2 - sum(size ** 2 for size in sizes)) // 2


def _null_means(
    layout: Layout, pools: Mapping[FamilyBins, np.ndarray], similarity: SimilarityLookup,
    permutations: int, rng: np.random.Generator,
) -> np.ndarray:
    """Compute means over the same cross-family pair structure as the observed group."""
    means = np.zeros(permutations)
    batch_size = max(1, 250_000 // sum(len(subset) for _, subset in layout))
    for start in range(0, permutations, batch_size):
        total = means[start:start + batch_size]
        previous = []
        for family in _draw_carriers(layout, pools, len(total), rng):
            for person in family.T:
                for other in previous:
                    total += similarity(person, other)
            previous.extend(family.T)
    return means / _pair_count(layout)


def _adjust_fdr(summaries: dict[str, dict[str, int | float | None]]) -> None:
    """Benjamini–Hochberg adjustment within the current cohort's testable genes."""
    tested = [s for s in summaries.values() if s["HPO_empirical_p"] is not None]
    tested.sort(key=lambda s: s["HPO_empirical_p"])
    adjusted = 1.0
    for rank in range(len(tested), 0, -1):
        row = tested[rank - 1]
        adjusted = min(adjusted, row["HPO_empirical_p"] * len(tested) / rank)
        row["HPO_FDR"] = adjusted


def analyse_phenotypes(
    phenotypes: PhenotypeProfiles, carriers: Mapping[str, Collection[str]],
    dfs: Mapping[str, pd.DataFrame], proband_ids: Collection[str], pedigree: pd.DataFrame | None,
    *, permutations: int = DEFAULTS["phenotypes"]["permutations"],
    seed: int = DEFAULTS["phenotypes"]["random_seed"], scorer: Scorer = jaccard,
) -> PhenotypeAnalysis:
    """Compare carrier HPO overlap with matched groups of profiled affected participants."""
    if permutations < 1 or seed < 0:
        raise ValueError("Phenotype permutations must be positive and the seed nonnegative")
    families = _profiled_families(phenotypes, dfs, proband_ids, pedigree)
    profiles = {p: phenotypes[p] for p in sorted(families)}
    bins = {p: len(terms).bit_length() - 1 for p, terms in profiles.items()}

    by_family = defaultdict(list)
    for index, person in enumerate(profiles):
        by_family[families[person]].append((bins[person], index))
    members = defaultdict(list)
    strata = {}
    for family, entries in sorted(by_family.items()):
        signature, indices = zip(*sorted(entries))
        strata[family] = signature
        members[signature].append(indices)
    pools = {sig: np.asarray(rows) for sig, rows in members.items()}

    groups = defaultdict(list)
    summaries, profiled = {}, {}
    for gene, people in carriers.items():
        participants = tuple(sorted(profiles.keys() & set(people)))
        profiled[gene] = participants
        family_bins = defaultdict(list)
        for person in participants:
            family_bins[families[person]].append(bins[person])
        layout = tuple(sorted((strata[f], tuple(sorted(b))) for f, b in family_bins.items()))
        n_pairs = _pair_count(layout)
        mean = None
        if n_pairs:
            pairs = phenotype_pairs(profiles, families, participants, scorer)
            mean = fsum(score for _, _, score in pairs) / n_pairs
            if _can_permute(layout, pools):
                groups[layout].append(gene)
        summaries[gene] = {
            "n_phenotyped_families": len(layout), "n_phenotype_pairs": n_pairs,
            "mean_phenotype_similarity": mean, "expected_HPO_overlap": None,
            "HPO_overlap_difference": None, "HPO_empirical_p": None, "HPO_FDR": None,
        }

    z_scores = dict.fromkeys(summaries)
    # Share the null distribution across genes with identical matching requirements.
    if groups:
        rng = np.random.default_rng(seed)
        similarity = _similarities(list(profiles.values()), scorer)
        for layout, genes in sorted(groups.items()):
            null = _null_means(layout, pools, similarity, permutations, rng)
            expected = float(null.mean())
            sd = float(null.std())
            null.sort()
            for gene in genes:
                summary = summaries[gene]
                observed = summary["mean_phenotype_similarity"]
                if sd > 1e-12:
                    z_scores[gene] = (observed - expected) / sd
                # Include ties even if the addition order differs between matching groups.
                exceedances = permutations - int(null.searchsorted(observed * (1 - 1e-12)))
                summary["expected_HPO_overlap"] = expected
                summary["HPO_overlap_difference"] = observed - expected
                summary["HPO_empirical_p"] = (1 + exceedances) / (1 + permutations)
        _adjust_fdr(summaries)
    return PhenotypeAnalysis(profiles, families, profiled, summaries, z_scores, scorer)


def _term_families(analysis: PhenotypeAnalysis, people: Collection[str]) -> dict[str, set[str]]:
    counts = defaultdict(set)
    for person in people:
        for term in analysis.profiles[person]:
            counts[term].add(analysis.families[person])
    return counts


def _shared_terms(analysis: PhenotypeAnalysis):
    background = _term_families(analysis, analysis.profiles)
    cohort_size = len(set(analysis.families.values()))
    for gene, people in sorted(analysis.carriers.items()):
        n_families = analysis.summaries[gene]["n_phenotyped_families"]
        if n_families < 2:
            continue
        for term, families in sorted(_term_families(analysis, people).items()):
            n = len(families)
            if n >= 2:
                cohort_n = len(background[term])
                yield [
                    gene, term, n, n_families, n / n_families, cohort_n, cohort_size,
                    cohort_n / cohort_size,
                ]


def _write_rows(book, name, columns, rows):
    """Stream large results across numbered sheets with one header on each."""
    from openpyxl.cell import WriteOnlyCell
    from openpyxl.styles import Font
    from openpyxl.utils import get_column_letter

    def new_sheet(number):
        sheet = book.create_sheet(name if number == 1 else f"{name}_{number}")
        sheet.freeze_panes = "B2"
        header = [WriteOnlyCell(sheet, value=column) for column in columns]
        for i, cell in enumerate(header, 1):
            sheet.column_dimensions[get_column_letter(i)].width = max(15, len(cell.value) + 4)
            cell.font = Font(bold=True)
        sheet.append(header)
        return sheet

    number, count = 1, 1
    sheet = new_sheet(number)
    last_column = get_column_letter(len(columns))
    for row in rows:
        if count == EXCEL_MAX_ROWS:
            sheet.auto_filter.ref = f"A1:{last_column}{count}"
            number += 1
            sheet = new_sheet(number)
            count = 1
        sheet.append(row)
        count += 1
    sheet.auto_filter.ref = f"A1:{last_column}{count}"


def write_phenotype_sheets(book, analysis: PhenotypeAnalysis) -> None:
    """Write observed cross-family pairs and family prevalence of shared HPO IDs."""
    rows = (
        [gene, first, second, score]
        for gene, people in sorted(analysis.carriers.items())
        for first, second, score in phenotype_pairs(analysis.profiles, analysis.families, people, analysis.scorer)
    )
    _write_rows(book, "Phenotype_pairs", [
        "Gene", "participant_id_1", "participant_id_2", "phenotype_similarity",
    ], rows)
    _write_rows(book, "shared_phenotypes", [
        "Gene", "hpo_id", "n_carrier_families_with_term", "n_phenotyped_carrier_families",
        "carrier_prevalence", "n_cohort_families_with_term", "n_phenotyped_cohort_families",
        "cohort_prevalence",
    ], _shared_terms(analysis))
