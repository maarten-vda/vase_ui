"""Read VASE workbooks, pedigrees and optional identifier lists."""

from collections.abc import Collection
from pathlib import Path
import math
import subprocess
import sys

from vase_ui import aliases as identifiers
import pandas as pd

from .go_validation import add_mango_percentile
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
            if "SYMBOL" in frame and identifiers.current.get().genes:
                frame["SYMBOL"] = frame["SYMBOL"].map(identifiers.current.get().gene)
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


def is_score_file(path, model):
    """Detect scores by their header, independent of the filename."""
    with Path(path).open(encoding="utf-8-sig") as stream:
        first = stream.readline().rstrip("\r\n")
    if model == "humap" and {"uniprot_id", "rwr_score", "is_seed"} <= set(first.split(",")):
        return True
    header = first.split("\t")
    if "Key" not in header:
        return False
    required = ({"F_enrichment_norm", "P_enrichment_norm", "C_enrichment_norm"} if model == "go"
                else {"humap_score", "humap_score_norm", "humap_is_seed"})
    if not required.issubset(header):
        raise ValueError(f"Invalid {model} score header in {path}. Expected {sorted(required)}")
    return True


def load_go_scores(
    scores_path: str | Path | None,
    enrichment_input: str | Path | None,
    output_directory: str | Path | None = None,
    *,
    offline: bool = False,
    params_path=None,
    goa: str | Path | None = None,
    go: str | Path | None = None,
) -> pd.DataFrame | None:
    """Read supplied scores or generate one reusable TSV for all input workbooks."""
    if enrichment_input:
        script = Path(__file__).resolve().parents[1] / "make_go_enrichments.py"
        scores_path = Path(output_directory or ".") / "go_enrichment_scores.tsv"
        command = [sys.executable, str(script), "--input", str(enrichment_input),
                   "--output", str(scores_path)]
        if identifiers.current.get().path:
            command.extend(["--aliases", str(identifiers.current.get().path)])
        if offline:
            command.append("--offline")
        if params_path:
            command.extend(["--params", str(params_path)])
        if goa is not None:
            command.extend(["--goa", str(goa)])
        if go is not None:
            command.extend(["--go", str(go)])
        subprocess.run(command, check=True)
    if scores_path:
        if not is_score_file(scores_path, "go"):
            raise ValueError("Expected a GO score TSV with a Key column")
        scores = pd.read_csv(scores_path, sep="\t", dtype={"Key": str}, float_precision="round_trip")
        identifiers.current.get().normalize_scores(scores)
        fields = [f"{a}_enrichment_norm" for a in "FPC"]
        for field in [*fields, "mean_go_enrichment", "mean_go_enrichment_norm"]:
            if field in scores:
                values = pd.to_numeric(scores[field], errors="raise")
                if not values.dropna().between(0, 1).all():
                    raise ValueError(f"Invalid GO percentile in {field}")
        if "mango_is_seed" in scores:
            if not scores["mango_is_seed"].isin([True, False]).all():
                raise ValueError("Expected boolean mango_is_seed values")
            scores["mango_is_seed"] = scores["mango_is_seed"].astype(bool)
        add_mango_percentile(scores)
        return scores
    return None


def load_humap_scores(source, directory, params, offline):
    if is_score_file(source, "humap"):
        path = Path(source)
    else:
        from .humap import generate_scores
        from .scoring import read_genes
        path = Path(directory or ".") / "humap_scores.tsv"
        generate_scores(read_genes(source, offline=offline), path, params)
    with path.open(encoding="utf-8-sig") as stream:
        legacy = "uniprot_id" in stream.readline().strip().split(",")
    if legacy:
        scores = pd.read_csv(path, dtype={"uniprot_id": str}).rename(columns={
            "uniprot_id": "Key", "rwr_score": "humap_score", "is_seed": "humap_is_seed", "gene_name": "Gene"
        })
        scores["humap_score_norm"] = pd.to_numeric(scores.humap_score).rank(method="min", pct=True)
    else:
        scores = pd.read_csv(path, sep="\t", dtype={"Key": str}, float_precision="round_trip")
    identifiers.current.get().normalize_scores(scores)
    if scores["Key"].duplicated().any() or scores["Key"].isna().any():
        raise ValueError("Expected unique hu.MAP accessions")
    if not scores["humap_is_seed"].isin([True, False]).all():
        raise ValueError("Expected boolean humap_is_seed values")
    scores["humap_is_seed"] = scores["humap_is_seed"].astype(bool)
    raw = pd.to_numeric(scores.humap_score)
    norm = pd.to_numeric(scores.humap_score_norm)
    if scores.empty or not norm.between(0, 1).all() or not raw.between(0, math.inf, inclusive="left").all():
        raise ValueError("Invalid hu.MAP scores")
    return scores, path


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
        n_input_rows=sum(map(len, families.values())),
    )
    report.n_panel_rows = sum(map(len, report.families.values()))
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
        return ",".join(sorted(set(values.dropna().map(str))))

    keys = ["chrom", "pos", "ref", "alts"]
    keys.extend(field for field in ("Gene", "SYMBOL") if field in df)
    combined = [c for c in ("INHERITANCE", "CLIN_SIG", ALT_INDICES) if c in df]
    # Rank on a narrow table. Its index identifies physical worksheet rows,
    # even after ALT filtering or when the input index has duplicate labels.
    selection = df[keys + combined].copy(deep=False)
    selection.index = pd.RangeIndex(len(df))
    selection["_rank"] = 2
    if "CANONICAL" in df:
        flag = df["CANONICAL"].astype(str).str.strip().str.upper()
        selection.loc[flag.isin(["YES", "1", "1.0", "TRUE"]).to_numpy(), "_rank"] = 1
    if "MANE_SELECT" in df:
        mane = df["MANE_SELECT"].fillna("").astype(str).str.strip().str.upper()
        missing = mane.isin(["", "-", ".", "0", "NO", "FALSE", "NONE", "NAN", "N/A"])
        selection.loc[~missing.to_numpy(), "_rank"] = 0
    selection = selection.dropna(subset=keys[:4])
    if selection.empty:
        return df.iloc[:0].set_index(keys, drop=False)

    groups = selection.groupby(keys, dropna=False)
    # idxmin picks the first row in a tie. Taking entire rows preserves blanks
    # on that transcript without aggregating hundreds of unrelated CSQ fields.
    positions = groups["_rank"].idxmin().to_numpy()
    result = df.iloc[positions].reset_index(drop=True)
    for column in combined:
        result[column] = groups[column].agg(aggregate).to_numpy()
    return result[keys + [column for column in df if column not in keys]]
