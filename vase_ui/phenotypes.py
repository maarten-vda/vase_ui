"""Offline HPO profile comparisons for affected carriers of variants in a gene."""

from collections import defaultdict
from collections.abc import Iterator, Mapping
import csv
from itertools import combinations
from pathlib import Path
import re

PhenotypeProfiles = dict[str, frozenset[str]]
EXCEL_MAX_ROWS = 1_048_576


def load_phenotypes(path: str | Path) -> PhenotypeProfiles:
    """Read one participant and HPO term per TSV row, preserving textual IDs."""
    terms = defaultdict(set)
    with open(path, encoding="utf-8-sig", newline="") as source:
        rows = csv.DictReader(source, delimiter="\t")
        if not {"participant_id", "hpo_id"} <= set(rows.fieldnames or ()):
            raise ValueError(f"{path} must have tab-separated participant_id and hpo_id headers")
        for row in rows:
            participant = (row["participant_id"] or "").strip()
            term = (row["hpo_id"] or "").strip()
            if not participant or not re.fullmatch(r"HP:[0-9]{7}", term):
                raise ValueError(
                    f"{path} line {rows.line_num} requires a participant_id and an HPO ID "
                    "in the form HP:0000001"
                )
            terms[participant].add(term)
    return {participant: frozenset(profile) for participant, profile in terms.items()}


def phenotype_pairs(profiles: PhenotypeProfiles) -> Iterator[tuple[str, str, float]]:
    """Jaccard similarity over exact HPO IDs, once per unordered pair with data."""
    available = sorted(person for person, terms in profiles.items() if terms)
    for first, second in combinations(available, 2):
        a, b = profiles[first], profiles[second]
        shared = len(a & b)
        yield first, second, shared / (len(a) + len(b) - shared)


def phenotype_summary(profiles: PhenotypeProfiles) -> tuple[int, float | None]:
    """Distinguish a genuine zero mean from no comparable pair."""
    total = 0.0
    count = 0
    for _, _, score in phenotype_pairs(profiles):
        total += score
        count += 1
    return count, total / count if count else None


def write_phenotype_pairs(book, by_gene: Mapping[str, PhenotypeProfiles]) -> None:
    """Stream pair rows into additional worksheets, reserving one header row on each."""
    def new_sheet(number: int):
        sheet = book.create_sheet("Phenotype_pairs" if number == 1 else f"Phenotype_pairs_{number}")
        sheet.append(["Gene", "participant_id_1", "participant_id_2", "phenotype_similarity"])
        return sheet

    number, count = 1, 1
    sheet = new_sheet(number)
    for gene in sorted(by_gene):
        for first, second, score in phenotype_pairs(by_gene[gene]):
            if count == EXCEL_MAX_ROWS:
                number += 1
                sheet = new_sheet(number)
                count = 1
            sheet.append([gene, first, second, score])
            count += 1
