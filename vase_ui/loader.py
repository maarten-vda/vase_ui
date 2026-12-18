"""Read VASE workbooks, pedigrees and optional identifier lists."""

from collections.abc import Collection
from pathlib import Path
import subprocess
import sys

import pandas as pd

from .models import ReportOptions, VaseReport
from .transcripts import ALT_INDICES, matching_transcripts


DEFAULT_GENE_PANEL = (
    "AIMP2", "ANKLE2", "ANKRD11", "AP2S1", "ARCN1", "ASPM", "ASXL3", "ATR", "ATRIP",
    "ATRX", "BLM", "BUB1", "CASC5", "CASK", "CDC45", "CDC6", "CDK5RAP2", "CDKL5",
    "CDKN1C", "CDT1", "CDK4", "CENPE", "CENPF", "CENPH", "CENPJ", "CEP135", "CEP152",
    "CEP192", "CEP63", "CIT", "CREBBP", "COG4", "CRNKL1", "CTNNB1", "DBF4", "DCHS1",
    "DDX11", "DNA2", "DNMT3A", "DONSON", "DPP6", "DYRK1A", "EED", "EP300", "ERCC5",
    "ERCC6L", "ERCC6", "ERCC8", "ESCO2", "EZH2", "FANCD2", "FOXG1", "GMNN", "IGF1",
    "IGF1R", "HMGA2", "HUWE1", "INCENP", "KAT6B", "KIF11", "KMT2A", "KMT2D", "KNTC1",
    "KNL1", "LARP7", "LIG4", "LMNB1", "LMNB2", "MCM4", "MCM5", "MCM3", "MCM7",
    "MCPH1", "MED12", "METTL5", "MRE11A", "MYCN", "NARS", "NBN", "NCAPD2", "NCAPD3",
    "NCAPH", "NDE1", "NCAPG2", "NDC80", "NDE1", "NIPBL", "NSD1", "NSUN2", "ORC1",
    "ORC4", "ORC6", "PAK3", "PCNT", "PHC1", "PHGDH", "PIK3R1", "PAPSS2", "PLK4",
    "PNKP", "POC1A", "POLA1", "POLE", "PRIM1", "PRPS1", "RAD50", "RAD51", "RBBP8",
    "RAC1", "RBM10", "RECQL4", "RNU4ATAC", "RTTN", "SETD2", "SMARCA4", "SMARCAL1", "SRCAP",
    "STIL", "SMC5", "SMPD4", "SOX5", "TELO2", "TMEM137", "TCF4", "TONSL", "TOP3A",
    "TRAIP", "TRIO", "TSEN54", "TUBG1", "TUBGCP6", "VPS13B", "WDR4", "WDR62", "WHSC1",
    "XRCC1", "XRCC4", "ZNF335", "TEDC1", "KMD6A", "PTPN11",
)


def load_and_process_vase_report(file_path: str | Path) -> dict[str, pd.DataFrame] | None:
    """Read every family worksheet in workbook order, reporting failures to the CLI."""
    try:
        families = pd.read_excel(file_path, sheet_name=None)
        for frame in families.values():
            # Excel can store sample column headers as numbers. Match the PED
            # using text without altering zero-padded headers stored as strings.
            frame.columns = frame.columns.map(str)
    except Exception as error:
        print(f"Error loading file: {error}")
        return None
    print(f"Loaded {len(families)} families from {file_path}")
    return families


def load_pedigree(path: str | Path) -> pd.DataFrame:
    """Read PED identifiers literally, including leading zeroes and IDs such as NA."""
    identifiers = ["family_id", "individual_id", "father_id", "mother_id"]
    return pd.read_csv(
        path,
        sep="\t",
        header=None,
        dtype=dict.fromkeys(identifiers, str),
        keep_default_na=False,
        names=[*identifiers, "sex", "affected"],
    )


def read_ids(path: str | Path) -> frozenset[str]:
    """Read one gene symbol or family ID per nonempty line."""
    with open(path, encoding="utf-8") as source:
        return frozenset(line.strip() for line in source if line.strip())


def load_gene_panel(
    use_default: bool | None, panel_path: str | Path | None
) -> Collection[str] | None:
    """Load a custom or built-in panel for Python callers, preserving empty panels."""
    if panel_path:
        return read_ids(panel_path)
    return DEFAULT_GENE_PANEL if use_default else None


def filter_families(
    families: dict[str, pd.DataFrame], panel: Collection[str] | None
) -> dict[str, pd.DataFrame]:
    """Filter worksheet rows by exact gene symbol, retaining sheets with no matches."""
    if panel is None:
        return families
    return {
        name: df[df["SYMBOL"].isin(panel)]
        for name, df in families.items()
    }


def load_go_scores(
    scores_path: str | Path | None,
    enrichment_input: str | Path | None,
    output_directory: str | Path | None = None,
    *,
    offline: bool = False,
) -> pd.DataFrame | None:
    """Read supplied scores or generate one reusable TSV for all input workbooks."""
    if enrichment_input:
        script = Path(__file__).resolve().parents[1] / "make_go_enrichments.py"
        scores_path = Path(output_directory or ".") / "go_enrichment_scores.tsv"
        command = [sys.executable, str(script), "--input", str(enrichment_input),
                   "--output", str(scores_path)]
        if offline:
            command.append("--offline")
        subprocess.run(command, check=True)
    if scores_path:
        return pd.read_csv(scores_path, sep="\t")
    return None


def load_report(
    input_path: str | Path,
    ped_path: str | Path,
    output_prefix: str | Path,
    options: ReportOptions,
) -> VaseReport | None:
    """Pair one workbook with its PED and apply any requested filter before plotting."""
    pedigree = load_pedigree(ped_path)
    families = load_and_process_vase_report(input_path)
    if families is None:
        return None
    before_panel = None
    if options.panel_filter:
        before_panel = len({gene for df in families.values() for gene in df["SYMBOL"].dropna() if gene})
    report = VaseReport(
        input_path=Path(input_path),
        output_prefix=Path(output_prefix),
        pedigree=pedigree,
        families=filter_families(families, options.gene_panel) if options.panel_filter else families,
        options=options,
        n_input_genes=before_panel,
    )
    for family, rows in report.families.items():
        matched = matching_transcripts(rows, report.probands)
        if len(matched) != len(rows):
            print(f"{family}: excluded {len(rows) - len(matched)} mismatched ALT annotation rows")
        report.families[family] = matched
    return report


def group_variants(df: pd.DataFrame) -> pd.DataFrame:
    """Keep one representative transcript per gene and site in a family sheet."""
    def aggregate(values: pd.Series) -> object:
        if values.name == ALT_INDICES:
            return ",".join(sorted({i for value in values for i in value.split(",") if i}, key=int))
        if values.name in {"INHERITANCE", "CLIN_SIG"}:
            # A site can have a model or ClinVar annotation on a later transcript.
            return ",".join(sorted(set(values.dropna().map(str))))
        # The first transcript determines the value even when a later one has data.
        return values.iloc[0] if values.notnull().any() else None

    keys = ["chrom", "pos", "ref", "alts"]
    keys.extend(field for field in ("Gene", "SYMBOL") if field in df)
    # Preserve a whole annotation row, including missing values. Don't mix
    # fields from unrelated transcripts or different genes at an overlapping site.
    if "MANE_SELECT" in df or "CANONICAL" in df:
        rank = pd.Series(2, index=df.index)
        if "CANONICAL" in df:
            flag = df["CANONICAL"].astype(str).str.strip().str.upper()
            rank.loc[flag.isin(["YES", "1", "1.0", "TRUE"])] = 1
        if "MANE_SELECT" in df:
            mane = df["MANE_SELECT"].fillna("").astype(str).str.strip().str.upper()
            rank.loc[~mane.isin(["", "-", ".", "0", "NO", "FALSE", "NONE", "NAN", "N/A"])] = 0
        df = df.iloc[rank.to_numpy().argsort(kind="stable")]
    df = df.dropna(subset=keys[:4])
    if len(keys) == len(df.columns):
        # A minimal site-and-gene table has no transcript fields to aggregate.
        return df.drop_duplicates(keys).sort_values(keys, ignore_index=True)
    return df.groupby(keys, as_index=False, dropna=False).agg(aggregate)
