"""Load a local GenCC submissions release once and annotate workbook gene symbols."""

from pathlib import Path

import pandas as pd

from .reference_data import DATA_DIR


DEFAULT_GENCC = DATA_DIR / "gencc.tsv"
_REQUIRED = {"gene_symbol", "classification_title", "moi_title", "disease_title"}
_DETAILS = [
    "gene_symbol", "gene_curie", "disease_title", "disease_curie", "moi_title",
    "classification_title", "submitter_title", "sgc_id", "version_number", "submitted_run_date",
]
_MODERATE_OR_HIGHER = {"definitive", "strong", "moderate"}
_POSITIVE = _MODERATE_OR_HIGHER | {"limited", "supportive"}
GENCC_FLAGS = ("known_disease_gene", "known_disease_gene_moderate_or_higher")
GENCC_LABELS = ("GenCC_diseases", "GenCC_inheritance", "GenCC_classification")


def load_gencc(path: str | Path | None = None) -> pd.DataFrame | None:
    """An absent optional reference is different from a gene absent in a loaded reference."""
    source = DEFAULT_GENCC if path is None else Path(path)
    if path is None and not source.exists():
        return None
    rows = pd.read_csv(
        source, sep="\t", dtype=str, keep_default_na=False, encoding="utf-8-sig",
        usecols=lambda field: field in _DETAILS,
    )
    missing = _REQUIRED.difference(rows)
    if missing:
        raise ValueError(f"{source} lacks GenCC columns {', '.join(sorted(missing))}")
    for field in _REQUIRED:
        rows[field] = rows[field].str.strip()
    rows = rows.loc[rows.gene_symbol.ne(""), [name for name in _DETAILS if name in rows]]
    if rows.empty:
        raise ValueError(f"{source} contains no GenCC gene submissions")
    return rows


def _labels(values: pd.Series) -> str:
    return "; ".join(sorted(set(values) - {"", "."}))


def annotate_gencc(genes: pd.DataFrame, submissions: pd.DataFrame) -> pd.DataFrame:
    """Keep all submissions for a reported gene, including dissenting classifications."""
    symbols = genes["Gene"].astype("string").str.strip().str.upper()
    keys = submissions.gene_symbol.str.upper()
    matched = submissions.loc[keys.isin(symbols)]
    groups = matched.groupby(keys.loc[matched.index], sort=False)
    evidence = submissions.classification_title.str.casefold()
    genes["known_disease_gene"] = symbols.isin(keys[evidence.isin(_POSITIVE)])
    genes["known_disease_gene_moderate_or_higher"] = symbols.isin(keys[evidence.isin(_MODERATE_OR_HIGHER)])
    genes["GenCC_diseases"] = symbols.map(groups.disease_title.agg(_labels))
    genes["GenCC_inheritance"] = symbols.map(groups.moi_title.agg(_labels))
    genes["GenCC_classification"] = symbols.map(groups.classification_title.agg(_labels))
    return matched.sort_values(["gene_symbol", "disease_title", "moi_title", "classification_title"])
