"""Convert biological annotations to the text used by both report templates."""

from collections.abc import Mapping, Sequence

import pandas as pd

from ..annotations import parse_sample_fields, spliceai_scores
from ..genotypes import Genotype


# Calls with fewer than three AD values use literal labels, so 1/0 has no heading.
_GENOTYPE_LABELS = {
    "0/0": "Wildtype",
    "./.": "No Call",
    "None/None": "No Call",
    "0/1": "Heterozygous",
    "1/1": "Homozygous",
}
_ZYGOSITY_LABELS = {
    "Reference": "Wildtype",
    "Homozygous alternate": "Homozygous",
    "Heterozygous": "Heterozygous",
}


def which_strand(strand: object) -> str | None:
    """Label forward and reverse strands, leaving other values blank."""
    if strand == 1:
        return "1 (F)"
    if strand == -1:
        return "-1 (R)"
    return None


def _spliceai_text(value: object) -> object:
    if pd.isna(value) or value == "":
        return value
    scores = spliceai_scores(value)
    return "".join(f"{event}:{score}<br>" for event, score in scores) or "No significant score"


def format_spliceai(row: pd.Series) -> pd.Series:
    """Replace the SpliceAI prediction with its display text in a single row."""
    if "SpliceAI" in row:
        row["SpliceAI"] = _spliceai_text(row["SpliceAI"])
    return row


def _sample_text(value: object) -> object:
    """Leave unrecognised cells alone, including phased calls in mixed columns."""
    if not isinstance(value, Genotype):
        return value
    depths = value.depth_fields
    if len(depths) < 3:
        ref, alt = depths if len(depths) == 2 else (".", ".")
        label = _GENOTYPE_LABELS.get(value.gt)
    else:
        # Multiallelic rows use zygosity labels and sum depths across all ALTs.
        ref, alt = depths[0], sum(int(depth) for depth in depths[1:])
        label = _ZYGOSITY_LABELS.get(value.zygosity)
        if value.gt in {"./.", "None/None"}:
            label = "No Call"
    heading = f"{label}<br>" if label else ""
    return f"{heading}{ref} WT reads, {alt} MUT reads<br>Genotype Quality: {value.gq}<br>"


def format_proband_fields(
    row: pd.Series, proband_columns: Sequence[str] | None = None
) -> pd.Series:
    """Format recognised calls in place and keep the original values in %raw fields."""
    columns = row.index if proband_columns is None else proband_columns
    parse_sample_fields(row, columns)
    for column in columns:
        value = row[column]
        if isinstance(value, Genotype):
            row[column] = _sample_text(value)
    return row


def merged_sample_text(samples: Mapping[str, object]) -> str:
    """Preserve the merged text also used for matching undiagnosed variants."""
    display = {f"<b>{name}</b>": _sample_text(value) for name, value in samples.items()}
    return str(display).replace("{", "").replace("}", "").replace(",", "").replace("'", "")


def format_annotations(df: pd.DataFrame) -> pd.DataFrame:
    """Replace display columns on a shallow copy, sharing unchanged annotation data."""
    display = df.copy(deep=False)
    if "STRAND" in df:
        display["STRAND"] = df["STRAND"].map(which_strand).fillna("")
    if "SpliceAI" in df:
        display["SpliceAI"] = df["SpliceAI"].map(_spliceai_text)
    if "Consequence" in df:
        display["Consequence"] = df["Consequence"].str.replace("&", "<br>", regex=False)
    for column in df:
        if str(column).endswith("%raw") and column[:-4] in df:
            sample = column[:-4]
            display[sample] = df[sample].map(_sample_text)
    return display
