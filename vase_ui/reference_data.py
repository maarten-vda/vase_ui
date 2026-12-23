"""Shared reference data for VASE reports and GO enrichment generation.

Load each file on first use and treat the cached collections as read-only
across workbooks.
"""

import ast
from functools import cache
import json
from pathlib import Path
import re
import sys
import warnings

import pandas as pd
import requests

DATA_DIR = Path(__file__).resolve().parent / "data"
if not DATA_DIR.is_dir():  # Source checkout
    DATA_DIR = DATA_DIR.parent.parent / "data"


@cache
def load_x_genes() -> list[str]:
    """Return the bundled X-linked gene symbols in their original order."""
    return ast.literal_eval((DATA_DIR / "x_genes.txt").read_text(encoding="utf-8"))


@cache
def load_gene_map() -> dict[str, str]:
    """Map gene symbols to UniProt accessions."""
    with (DATA_DIR / "hs_gene_to_uniprot.json").open(encoding="utf-8") as stream:
        return json.load(stream)


@cache
def load_uniprot_db() -> dict[str, dict[str, str | int]]:
    """Return protein annotations indexed by UniProt accession."""
    with (DATA_DIR / "hs_uniprot.json").open(encoding="utf-8") as stream:
        return json.load(stream)


def uniprot_from_gene_name(gene_name: str) -> str:
    """Look up the first reviewed human UniProt match for a gene symbol."""
    url = "https://rest.uniprot.org/uniprotkb/search"
    params = {
        "query": f"reviewed:true AND organism_id:9606 AND gene:{gene_name}",
        "format": "tsv",
    }
    headers = {"Accept": "text/plain; format=tsv"}
    try:
        response = requests.get(url, params=params, headers=headers)
        response.raise_for_status()
    except requests.RequestException as error:
        print(f"Error querying UniProt for {gene_name}: {error}", file=sys.stderr)
        return ""

    lines = response.text.strip().split("\n")
    return lines[1].split("\t")[0] if len(lines) >= 2 else ""


def get_uniprot_from_gene_df(
    gene_df: pd.DataFrame, gene_symbol: str, *, offline: bool = False,
) -> str | None:
    """Try the first SWISSPROT and TREMBL annotations before querying UniProt."""
    for column in ("SWISSPROT", "UniProt", "TREMBL"):
        if column not in gene_df or gene_df.empty:
            continue
        value = gene_df[column].iloc[0]
        if isinstance(value, str) and value.startswith(("P", "Q", "O", "A")):
            return value.split(".", 1)[0]

    if offline:
        return None
    try:
        return uniprot_from_gene_name(gene_symbol) or None
    except Exception:
        print(f"error getting uniprot for {gene_symbol}, no GO enrichment data available")
        return ""


def fetch_uniprot_info(uniprot_id: str) -> tuple[str, object]:
    """Fetch a protein's recommended name and sequence length from UniProt."""
    url = f"https://rest.uniprot.org/uniprotkb/{uniprot_id}.json"
    try:
        response = requests.get(url)
        response.raise_for_status()
        data = response.json()
        description = data["proteinDescription"]
        name = description["recommendedName"]["fullName"]["value"] if "recommendedName" in description else ""
        length = data["sequence"]["length"] if "sequence" in data else pd.NA
        return name, length
    except requests.RequestException as error:
        print(f"Error fetching UniProt info: {error}", file=sys.stderr)
        return "", 0


# GRCh38 primary chromosomes in display order, lengths in base pairs.
GRCH38_LENGTHS = {
    '1': 248956422, '2': 242193529, '3': 198295559, '4': 190214555,
    '5': 181538259, '6': 170805979, '7': 159345973, '8': 145138636,
    '9': 138394717, '10': 133797422, '11': 135086622, '12': 133275309,
    '13': 114364328, '14': 107043718, '15': 101991189, '16': 90338345,
    '17': 83257441, '18': 80373285, '19': 58617616, '20': 64444167,
    '21': 46709983, '22': 50818468, 'X': 156040895, 'Y': 57227415, 'MT': 16569,
}


def normalize_chromosome(value: object) -> str:
    """Normalise chromosome aliases for plotting and centromere lookup."""
    chrom = str(value).strip().upper().removeprefix('CHR')
    if chrom == 'M':
        return 'MT'
    if re.fullmatch(r'0*\d{1,2}(?:\.0+)?', chrom):
        return str(int(chrom.split('.')[0]))
    return chrom


@cache
def load_centromeres() -> dict[str, tuple[int, int]]:
    """Combine UCSC BED fragments into one interval per nuclear chromosome."""
    intervals = {}
    for filename in ('centromeres.bed', 'ucsc_centromeres.sorted.bed'):
        path = DATA_DIR / filename
        if not path.is_file():
            continue
        with path.open() as bed:
            for line in bed:
                fields = line.split()
                if len(fields) < 3:
                    continue
                chrom = normalize_chromosome(fields[0])
                if chrom not in GRCH38_LENGTHS or chrom == 'MT':
                    continue
                try:
                    start, end = map(int, fields[1:3])
                except ValueError:
                    continue
                if 0 <= start < end <= GRCH38_LENGTHS[chrom]:
                    left, right = intervals.get(chrom, (start, end))
                    intervals[chrom] = min(left, start), max(right, end)
        if intervals:
            break
    if len(intervals) != len(GRCH38_LENGTHS) - 1:
        warnings.warn("Missing GRCh38 centromere data for some or all chromosomes")
    return intervals
