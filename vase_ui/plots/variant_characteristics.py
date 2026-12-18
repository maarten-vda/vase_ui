"""Variant, alternate allele and transcript annotation figures."""

from __future__ import annotations

from collections import Counter
from collections.abc import Iterator
import re
from typing import TYPE_CHECKING

import pandas as pd

from ..annotations import clinvar_labels
from .common import CHAR, categories, histogram, labels

if TYPE_CHECKING:
    from matplotlib.figure import Figure


ANNOTATIONS = {
    "Consequence": "Molecular consequence",
    "IMPACT": "VEP impact",
    "INHERITANCE": "VASE inheritance model",
    "CLIN_SIG": "ClinVar clinical significance",
}


def variant_types(
    variants: pd.DataFrame,
) -> tuple[Counter[str], Counter[str], list[int]]:
    """Count each alternate allele and record signed indel lengths in base pairs."""
    types, substitutions, lengths = Counter(), Counter(), []
    for ref, alts in variants[["ref", "alts"]].itertuples(index=False, name=None):
        ref = str(ref).upper()
        for alt in str(alts).upper().split(","):
            alt = alt.strip()
            if not re.fullmatch("[ACGT]+", ref) or not re.fullmatch("[ACGT]+", alt):
                types["Other"] += 1
            elif len(ref) != len(alt):
                lengths.append(len(alt) - len(ref))
                types["Insertion" if len(alt) > len(ref) else "Deletion"] += 1
            elif len(ref) == 1 and ref != alt:
                types["SNV"] += 1
                transition = ref + alt in ("AG", "GA", "CT", "TC")
                substitutions["Transition" if transition else "Transversion"] += 1
            else:
                types["Other"] += 1
    return types, substitutions, lengths


def zygosity_figure(counts: Counter[str]) -> Figure | None:
    """Plot zygosity counts across alternate-carrying proband calls."""
    return categories(counts, "Zygosity of alternate calls", "Carrier calls", pie=True)


def variant_figures(
    rows: pd.DataFrame, completeness: dict[str, float]
) -> Iterator[tuple[str, str, Figure | None]]:
    """Count alleles once per variant and collect labels across all its transcripts."""
    unique_variants = rows.loc[~rows.index.duplicated(), ["ref", "alts"]]
    types, substitutions, lengths = variant_types(unique_variants)
    yield CHAR, "variant_type", categories(types, "Variant types", "Alternate alleles", pie=True)
    figure = categories(substitutions, "Single-nucleotide substitutions", "SNV alleles")
    if figure is not None:
        ti, tv = substitutions["Transition"], substitutions["Transversion"]
        ratio = f"{ti / tv:.2f}" if tv else "undefined"
        transitions = "1 transition" if ti == 1 else f"{ti:,} transitions"
        transversions = "1 transversion" if tv == 1 else f"{tv:,} transversions"
        figure.texts[1].set_text(f"Ti/Tv = {ratio}   ·   {transitions}   ·   {transversions}")
    yield CHAR, "substitutions", figure
    yield CHAR, "indel_length", histogram(
        lengths, "Indel length", "Length change (bp)", "Alternate alleles"
    )
    for col, title in ANNOTATIONS.items():
        if col not in rows:
            continue
        # A variant can contribute to several labels, but only once per label.
        parse_labels = clinvar_labels if col == "CLIN_SIG" else labels
        pairs = {(idx, label) for idx, value in rows[col].items() for label in parse_labels(value)}
        counts = Counter(label for _, label in pairs)
        completeness[title] = 100 * len({idx for idx, _ in pairs}) / len(unique_variants)
        yield CHAR, col.lower(), categories(
            counts, title, "Distinct variants per label", wrap_labels=col == "CLIN_SIG"
        )
