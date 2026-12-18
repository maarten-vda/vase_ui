"""Numeric predictor scores shared by workbook selection and cohort plots."""

from collections.abc import Iterable, Iterator
import re

import numpy as np
import pandas as pd


SCORES = {
    "CADD PHRED": ["CADD_PHRED", "CADD_PHRED_score"],
    "AlphaMissense": ["AlphaMissense_score", "AlphaMissense"],
    "REVEL": ["REVEL", "REVEL_score"],
    "SpliceAI": ["SpliceAI_pred_DS_" + k for k in ("AG", "AL", "DG", "DL")],
    "ESM1b": ["ESM1b_score", "ESM1b"],
    "VARITY-R": ["VARITY_R_score", "VARITY_R"],
    "SIFT": ["SIFT", "SIFT_score"],
    "PolyPhen": ["PolyPhen", "PolyPhen_score", "Polyphen2_HVAR_score"],
    "LOEUF": ["LOEUF", "oe_lof_upper"],
    "pLI": ["pLI"],
    "QUAL": ["qual"],
    "gnomAD exomes": ["gnomADe_AF", "gnomAD exomes AF"],
    "gnomAD genomes": ["gnomADg_AF", "gnomAD genomes AF"],
}


def numbers(value: object) -> Iterator[float]:
    """Yield finite scores from delimited values and labels such as deleterious(0.04)."""
    for item in re.split("[&,|]", str(value)):
        if "(" in item:
            item = item.rsplit("(", 1)[1].rstrip(")")
        try:
            number = float(item)
        except ValueError:
            continue
        if np.isfinite(number):
            yield number


def score_table(rows: pd.DataFrame) -> pd.DataFrame:
    """Reduce transcript scores to one value per variant, identified by row index.

    Use the minimum for SIFT, ESM1b and LOEUF and the maximum for other scores.
    Raw SpliceAI records are used only when separate delta score columns are absent.
    """
    columns = {str(c).lower(): c for c in rows}
    result = {}
    for name, aliases in SCORES.items():
        fields = [columns[c.lower()] for c in aliases if c.lower() in columns]
        reducer = min if name in ("SIFT", "ESM1b", "LOEUF") else max
        if fields:
            values = [
                reducer((n for cell in row for n in numbers(cell)), default=np.nan)
                for row in rows[fields].itertuples(index=False, name=None)
            ]
        elif name == "SpliceAI" and "SpliceAI" in rows:
            # Only the four delta scores follow the allele and gene in each record.
            values = [
                max(
                    (
                        n
                        for record in str(cell).split(",")
                        for token in record.split("|")[2:6]
                        for n in numbers(token)
                    ),
                    default=np.nan,
                )
                for cell in rows["SpliceAI"]
            ]
        else:
            continue
        series = pd.Series(values, index=rows.index)
        if name.startswith("gnomAD"):
            series = series.where(series.between(0, 1))
        # Keep present but entirely missing frequency fields for the zero bar.
        if name.startswith("gnomAD") or series.notna().any():
            grouped = series.groupby(level=list(range(rows.index.nlevels)))
            result[name] = grouped.min() if reducer is min else grouped.max()
    return pd.DataFrame(result)


def candidate_predictor_means(sheets: Iterable[pd.DataFrame]) -> pd.DataFrame:
    """Average one finite value per gene and site across all family sheets."""
    names = ["AlphaMissense", "ESM1b"]
    aliases = {field.lower() for name in names for field in SCORES[name]}
    site = ["chrom", "pos", "ref", "alts"]
    frames = []
    for sheet in sheets:
        symbol = "SYMBOL" if "SYMBOL" in sheet else "Gene"
        fields = [column for column in sheet if str(column).lower() in aliases]
        if not fields or sheet.empty or not {symbol, *site}.issubset(sheet):
            continue
        part = sheet[[symbol, *site, *fields]].rename(columns={symbol: "Gene"})
        # Workbooks may vary the case of the predictor headers between sheets.
        frames.append(part.rename(columns={field: field.lower() for field in fields}))
    if not frames:
        return pd.DataFrame(columns=names, dtype=float)

    rows = pd.concat(frames, ignore_index=True).set_index(["Gene", *site])
    sites = score_table(rows)
    if sites.empty:
        return pd.DataFrame(columns=names, dtype=float)
    return sites.groupby(level="Gene").mean().reindex(columns=names)
