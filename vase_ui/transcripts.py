"""Match VASE and expanded VEP annotation rows to ALT alleles in affected samples."""

from collections.abc import Collection

import pandas as pd

from .genotypes import parse_genotype


ALT_INDICES = "Annotated ALT indices"
_MISSING = {"", ".", "NAN", "NONE", "<NA>"}


def _vep_alleles(ref: str, alt: str) -> set[str]:
    """Recognise literal and trimmed VEP sequence alleles, including '-' for deletions."""
    forms = {alt}
    if not (ref.isalpha() and alt.isalpha()):
        return forms
    if ref[:1] == alt[:1] and len(ref) != len(alt):
        forms.add(alt[1:] or "-")
    while ref and alt and ref[0] == alt[0]:
        ref, alt = ref[1:], alt[1:]
    while ref and alt and ref[-1] == alt[-1]:
        ref, alt = ref[:-1], alt[:-1]
    forms.add(alt or "-")
    return forms


def _row_indices(ref: str, alts: list[str], labels: tuple) -> set[int] | None:
    """Use one-based VASE ALLELE and VEP ALLELE_NUM, or the VEP Allele string."""
    indices = None
    for value in labels:
        token = str(value).strip().upper()
        if token in _MISSING:
            continue
        if token.removesuffix(".0").isdecimal():
            number = int(token.removesuffix(".0"))
            matches = {number} if 1 <= number <= len(alts) else set()
        elif set(token) <= set("ACGTN-*"):
            matches = {i for i, alt in enumerate(alts, 1) if token in _vep_alleles(ref, alt)}
            # Symbolic variants can have a non-sequence VEP representation.
            if not matches and any(alt.startswith("<") for alt in alts):
                continue
        else:
            continue
        indices = matches if indices is None else indices & matches
    return indices


def matching_transcripts(df: pd.DataFrame, probands: Collection[str]) -> pd.DataFrame:
    """Discard demonstrably mismatched consequences before plotting and summarising.

    Leave rows without usable allele annotations or informative genotypes alone.
    Preserve the original ALT order so that GT and AD indices remain valid.
    """
    fields = [field for field in ("ALLELE", "ALLELE_NUM", "Allele") if field in df]
    if df.empty or not fields or not {"ref", "alts"}.issubset(df):
        return df
    samples = [name for name in df if name in probands]
    columns = ["ref", "alts", "FORMAT", *fields, *samples]
    rows = df.reindex(columns=columns)
    if "FORMAT" not in df:
        rows["FORMAT"] = "GT"
    keep, annotations = [], []
    for ref, alts, fmt, *values in rows.itertuples(index=False, name=None):
        alleles = [alt.strip().upper() for alt in str(alts).split(",")]
        indices = _row_indices(str(ref).upper(), alleles, values[:len(fields)])
        if indices is not None:
            carried = {index for cell in values[len(fields):]
                       for index in parse_genotype(cell, fmt).alternate_indices}
            if carried:
                indices &= carried
        keep.append(indices is None or bool(indices))
        annotations.append(",".join(map(str, sorted(indices))) if indices and len(alleles) > 1 else "")
    result = df.loc[keep].copy() if not all(keep) else df
    if any(annotations):
        result = result.copy(deep=False)
        result[ALT_INDICES] = [value for value, retain in zip(annotations, keep) if retain]
    return result


def matching_indices(indices: tuple[int, ...], annotation: object) -> tuple[int, ...]:
    """Restrict a carrier's alternate indices to those annotated for the current gene."""
    if not isinstance(annotation, str) or not annotation:
        return indices
    allowed = annotation.split(",")
    return tuple(index for index in indices if str(index) in allowed)


def carried_alleles(site: tuple, indices: tuple[int, ...], annotation: object) -> set[tuple]:
    """Resolve a complete GT against the original ALT order before comparing families."""
    alts = [alt.strip() for alt in site[3].split(",")]
    if any(i > len(alts) or alts[i - 1] in {"", "."} for i in indices):
        return set()
    return {(*site[:3], alts[i - 1]) for i in matching_indices(indices, annotation)}
