"""Prepare VASE annotations and variant identifiers independently of HTML rendering."""

from collections.abc import Collection, Sequence
import re
from urllib.parse import unquote

import numpy as np
import pandas as pd

from .genotypes import Genotype, PROBAND_FIELD_PATTERN, parse_genotype


_COLUMN_NAMES = {
    "CLIN_SIG": "Clinical Significance",
    "Gene": "Gencode Gene ID",
    "SYMBOL": "Gene",
    "SWISSPROT": "UniProt",
    "Protein_Position": "Protein Position",
    "Feature": "Gencode Transcript ID",
    "MANE_SELECT": "MANE ID",
}
# Exclusions apply to the renamed columns, as in the original reports.
_EXCLUDED_COLUMNS = {
    "AF", "id", "Protein_position", "Amino_acids", "gnomADg", "gnomADg_AF_ami",
    "gnomADg_AF_oth", "gnomADg_AF_afr", "gnomADg_AF_sas", "gnomADg_AF_raw",
    "gnomADg_AF_asj", "gnomADg_AF_fin", "gnomADg_AF_amr", "gnomADg_AF_nfe",
    "gnomADg_AF_eas", "ALLELE_NUM", "AFR_AF", "AMR_AF", "ASJ_AF", "EAS_AF", "FIN_AF",
    "NFE_AF", "OTH_AF", "SAS_AF", "MAX_AF", "EUR_AF", "EVE_CLASS", "SOMATIC", "PHENO",
    "MANE", "SYMBOL_SOURCE", "GENE_PHENO", "IMPACT", "ALLELE", "GeneRIFs", "GO",
    "REACTOME", "Summary", "GO_BP", "GO_CC", "GO_MF", "MIM_MORBID", "AlphaMissense_pred",
    "VARITY_R_pred", "ESM1b_pred", "DOMAINS", "SpliceAI_pred_SYMBOL",
}
_SPLICE_EVENTS = ("Acceptor Gain", "Acceptor Loss", "Donor Gain", "Donor Loss")


def clinvar_labels(value: object) -> set[str]:
    """Normalise CLIN_SIG labels for counting, preserving combined slash categories."""
    if pd.isna(value):
        return set()
    labels = set()
    for part in re.split(r"[&,|;]", str(value)):
        label = " ".join(unquote(part).casefold().replace("_", " ").split())
        label = re.sub(r"\s*/\s*", "/", label)
        if label not in {"", ".", "-"}:
            labels.add(label)
    return labels


def _column_name(name: str) -> str:
    if name.startswith("gnomADg_"):
        return name.replace("gnomADg_", "gnomAD genomes ")
    if name.startswith("gnomADe_"):
        return name.replace("gnomADe_", "gnomAD exomes ")
    return _COLUMN_NAMES.get(name, name)


def any_score_above_threshold(score_str: object, threshold: float, direction: str) -> bool:
    """Test non-empty numeric values, omitting dot placeholders."""
    if pd.isna(score_str):
        return False
    scores = [float(s) for s in str(score_str).split("&") if s.strip() not in {"", "."}]
    return _passes_threshold(scores, threshold, direction)


def _passes_threshold(scores: Sequence[float], threshold: float, direction: str) -> bool:
    if direction == "above":
        return any(score > threshold for score in scores)
    if direction == "below":
        return any(score < threshold for score in scores)
    return False


def is_missing_or_empty(value: object) -> bool:
    """Recognise nulls and whitespace-only values in a single annotation cell."""
    return pd.isna(value) or not str(value).strip()


def any_score_above_threshold_or_missing(
    score_str: object, threshold: float, direction: str = "below"
) -> bool:
    """Treat missing and unparseable gnomAD frequencies as absent."""
    if is_missing_or_empty(score_str):
        return True
    try:
        scores = [float(s) for s in str(score_str).split("&") if s.strip()]
        return not scores or _passes_threshold(scores, threshold, direction)
    except (ValueError, TypeError):
        return True


def spliceai_scores(value: str) -> list[tuple[str, str]]:
    """Extract positive deltas from the first prediction, retaining their precision."""
    if "|" not in str(value):
        return []
    _, _, ag, al, dg, dl, _ = value.split("|", 6)
    return [
        (event, score)
        for event, score in zip(_SPLICE_EVENTS, (ag, al, dg, dl))
        if score != "." and float(score) > 0
    ]


def _gnomad_id(
    row: pd.Series, proband_ids: Collection[str], columns: Sequence[str]
) -> str:
    """Use probands' valid ALT indices in site order, falling back to all ALTs."""
    alts = str(row["alts"]).split(",")
    indices = set()
    for column in columns:
        sample = str(column).removesuffix("%raw")
        if sample not in proband_ids:
            continue
        call = row[column]
        if not isinstance(call, Genotype):
            call = parse_genotype(call, row.get("FORMAT", ""))
        indices.update(call.alternate_indices)
    selected = [alt for i, alt in enumerate(alts, start=1) if i in indices]
    return f"{row['chrom']}-{row['pos']}-{row['ref']}-{','.join(selected or alts)}"


def _coding_change(row: pd.Series) -> str:
    if pd.notna(row["Codons"]):
        codons = row["Codons"].split("/")
        before, after = codons[0], codons[1]
    else:
        before, after = row["ref"], row["alts"]
    reference = "".join(c for c in before if c.isupper())
    alternate = "".join(c for c in after if c.isupper())
    cds = row["CDS_position"]
    position = str(cds).replace("-", "_").replace(".0", "") if pd.notna(cds) else "?"
    if reference and alternate:
        return f"c.{position}{reference}>{alternate}"
    if alternate:
        return f"c.{position}ins{alternate}"
    if reference:
        return f"c.{position}del{reference}"
    raise ValueError("Cannot derive a coding change without reference or alternate bases")


def _protein_change(row: pd.Series) -> str:
    amino_acids = row["Amino_acids"]
    position = str(row["Protein_position"])
    if not isinstance(amino_acids, str):
        return position if "?" in position else "."
    parts = amino_acids.split("/")
    change = parts[1] if len(parts) == 2 else "="
    return f"p.{parts[0]}{position.split('.')[0]}{change}"


def make_hgvs_id(
    row: pd.Series, proband_ids: Collection[str], proband_columns: Sequence[str] | None = None
) -> pd.Series:
    """Prefer supplied HGVS annotations, with the existing codon-based fallback."""
    columns = row.index if proband_columns is None else proband_columns
    gnomad_id = _gnomad_id(row, proband_ids, columns)
    if pd.notna(row["HGVSc"]) and row["HGVSc"] != "":
        coding = row["HGVSc"].split(":")[1]
        protein = row["HGVSp"]
        protein = protein.split(":")[1] if pd.notna(protein) and protein != "" else "."
    else:
        coding = _coding_change(row)
        protein = _protein_change(row)
    row["HGVS coding"] = coding
    row["HGVS protein"] = protein
    row["gnomAD_ID"] = gnomad_id
    return row


def parse_sample_fields(row: pd.Series, columns: Sequence[str] | None = None) -> pd.Series:
    """Pair each recognised report call with its original value for statistics.

    Mixed columns can contain both parsed calls and unrecognised raw strings.
    Changing the legacy discovery rule would change which calls reach the TSV.
    """
    for column in row.index if columns is None else columns:
        value = row[column]
        if PROBAND_FIELD_PATTERN.match(str(value)):
            row[f"{column}%raw"] = value
            row[column] = parse_genotype(value, row.get("FORMAT", ""))
    return row


def prepare_annotations(df: pd.DataFrame, proband_ids: Collection[str]) -> pd.DataFrame:
    """Normalise a grouped worksheet, retaining calls and annotations without markup."""
    df = df.copy(deep=False)
    if "SWISSPROT" in df:
        try:
            df["SWISSPROT"] = df["SWISSPROT"].str.split(".").str[0]
        except AttributeError:
            pass  # A numeric-only column has no version suffix.

    if "qual" in df:
        # Historically QUAL is converted sheet by sheet before filling blanks.
        # NaN is a numeric value here, while an empty string prevents conversion.
        try:
            df["qual"] = df["qual"].astype(float).round(2).map("{:.2f}".format)
        except (TypeError, ValueError):
            pass

    if "SpliceAI" in df:
        # Only an empty string triggers recovery. A null gene remains excluded.
        missing = df["Gene"].eq("") & df["SpliceAI"].ne("")
        if missing.any():
            genes = df.loc[missing, "SpliceAI"].map(
                lambda value: value.split("|")[1] if pd.notna(value) and "|" in str(value) else ""
            )
            df["Gene"] = df["Gene"].mask(missing, genes)

    df = df.replace("None/None", "./.", regex=True)
    samples = [
        col for col in df if df[col].astype(str).str.match(PROBAND_FIELD_PATTERN).any()
    ]
    # Look up probands on the original columns. The new %raw copies refer
    # to the very same calls and need not be parsed a second time.
    proband_columns = [col for col in df if str(col).removesuffix("%raw") in proband_ids]
    if samples:
        df = df.apply(parse_sample_fields, axis=1, args=(samples,))
    df = df.apply(make_hgvs_id, axis=1, args=(proband_ids, proband_columns))
    df = df.loc[df["Gene"].notna() & df["Gene"].ne("")]
    df = df.rename(columns=_column_name, copy=False)
    # A literal space is a non-empty SpliceAI prediction in the original display.
    # Keep the source text separate from the general blank-cell normalisation.
    spliceai = df["SpliceAI"].fillna("") if "SpliceAI" in df else None
    # Keep the existing numeric inference explicit when a column contains blanks.
    with pd.option_context("future.no_silent_downcasting", True):
        df.replace([None, "", " "], np.nan, inplace=True)
        df = df.infer_objects(copy=False)
        df.replace(np.nan, "", inplace=True)
    if spliceai is not None:
        df["SpliceAI"] = spliceai
    return df.drop(columns=_EXCLUDED_COLUMNS, errors="ignore")
