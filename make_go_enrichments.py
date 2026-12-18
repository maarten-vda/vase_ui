"""Generate GO similarity scores from a headerless gene and proband count TSV."""

import argparse
from collections import Counter
from collections.abc import Mapping, Sequence
import gzip
import json
from pathlib import Path

import pandas as pd

from vase_ui.go_validation import ASPECTS, companion_paths, term_counts, validate_genes
from vase_ui.reference_data import DATA_DIR, load_gene_map, uniprot_from_gene_name


# The order of the three GO aspects determines the order of the TSV columns.
_ASPECTS = ASPECTS
TermGroups = dict[str, list[str]]
CountTables = tuple[pd.DataFrame, pd.DataFrame, pd.DataFrame]


def preload_goa(goa_filepath: str | Path) -> pd.DataFrame:
    """Keep positive GO annotations, including the first data record after GAF comments."""
    with gzip.open(goa_filepath, "rt", encoding="utf-8") as file:
        records = (line.rstrip("\r\n").split("\t") for line in file if not line.startswith("!"))
        annotations = pd.DataFrame(row for row in records
                                   if len(row) >= 9 and "NOT" not in row[3].split("|"))
    if annotations.empty:
        raise ValueError("No positive GO annotations found in the GAF file")
    return annotations


def preprocess_json(json_file: str | Path) -> dict[str, str]:
    """Index ontology labels by the GO identifiers in the node URLs."""
    with open(json_file, encoding="utf-8") as file:
        data = json.load(file)

    labels = {}
    for graph in data.get("graphs", []):
        for node in graph.get("nodes", []):
            go_id = node["id"].rsplit("/", 1)[-1].replace("_", ":")
            label = node.get("lbl")
            if go_id and label:
                labels[go_id] = label
    return labels


def flatten_dict_to_tsv(
    nested_dict: Mapping[str, Mapping[str, object]], output_filepath: str | Path
) -> None:
    """Write raw scores and percentile ranks, using the minimum rank for ties."""
    columns = ["Key", *next(iter(nested_dict.values()))]
    rows = ([accession, *fields.values()] for accession, fields in nested_dict.items())
    df = pd.DataFrame(rows, columns=columns)
    for aspect in _ASPECTS:
        column = f"{aspect}_enrichment"
        df[f"{column}_norm"] = df[column].rank(method="min", pct=True)
    df.to_csv(output_filepath, sep="\t", index=False)


def get_go_terms(goa_data: pd.DataFrame, uniprot_id: str) -> TermGroups:
    """Collect distinct GO IDs for one causative gene's UniProt accession."""
    matches = goa_data[goa_data.iloc[:, 1] == uniprot_id]
    return {
        aspect: list(set(matches.loc[matches.iloc[:, 8] == aspect, 4].tolist()))
        for aspect in _ASPECTS
    }


def translate_go_terms(goa_dict: TermGroups, go_dict: Mapping[str, str]) -> TermGroups:
    """Retain GO identifiers even when the ontology release lacks a label."""
    for aspect in _ASPECTS:
        goa_dict[f"{aspect}_lbl"] = [go_dict.get(term, "Unknown") for term in goa_dict.get(aspect, ())]
    return goa_dict


def add_uniprot_ids(
    df: pd.DataFrame, gene_dict: Mapping[str, str], *, offline: bool = False,
) -> pd.DataFrame:
    """Add accessions to the input counts, looking up only unmapped genes."""
    df[2] = [
        gene_dict[gene] if gene in gene_dict else ("" if offline else uniprot_from_gene_name(gene))
        for gene in df.iloc[:, 0]
    ]
    return df


def get_go_terms_optimized(goa_data: pd.DataFrame) -> dict[str, TermGroups]:
    """Group background terms by accession, preserving their first occurrence order."""
    grouped = {}
    for accession, term, aspect in goa_data.iloc[:, [1, 4, 8]].drop_duplicates().itertuples(
        index=False, name=None
    ):
        if aspect in _ASPECTS:
            if accession not in grouped:
                grouped[accession] = {a: [] for a in _ASPECTS}
            grouped[accession][aspect].append(term)
    return dict(sorted(grouped.items()))


def translate_go_terms_optimized(
    uniprot_go_dict: dict[str, TermGroups], go_json_data: Mapping[str, str]
) -> dict[str, TermGroups]:
    """Attach background labels, retaining unknown terms in the score denominator."""
    for groups in uniprot_go_dict.values():
        for aspect in _ASPECTS:
            groups[f"{aspect}_lbl"] = [go_json_data.get(term, "Unknown") for term in groups[aspect]]
    return uniprot_go_dict


def get_global_counts(uniprot_go_dict: Mapping[str, TermGroups]) -> dict[str, dict[str, float]]:
    """Calculate the fraction of background proteins annotated with each GO term."""
    frequencies = {}
    for aspect in _ASPECTS:
        counts = Counter(term for groups in uniprot_go_dict.values() for term in groups.get(aspect, ()))
        frequencies[aspect] = {term: n / len(uniprot_go_dict) for term, n in counts.items()}
    return frequencies


def get_go_scaled_count(
    score_df: pd.DataFrame | Mapping[str, float],
    go_id_list: Sequence[str],
    global_freqs: Mapping[str, Mapping[str, float]],
    go_set: str,
) -> float:
    """Sum proband counts divided by background frequency for matching terms."""
    if isinstance(score_df, pd.DataFrame):
        score_df = score_df.drop_duplicates("GO_ID").set_index("GO_ID")["Count"].to_dict()
    return sum(score_df[term] / global_freqs[go_set][term] for term in go_id_list if term in score_df)


def _write_scores(
    counts: CountTables,
    output_filepath: str | Path,
    annotations: pd.DataFrame,
    labels: Mapping[str, str],
    genes: pd.DataFrame | None = None,
) -> None:
    terms = get_go_terms_optimized(annotations)
    translate_go_terms_optimized(terms, labels)
    frequencies = get_global_counts(terms)
    print("Calculating GO term similarity scores...")
    indexed_counts = [table.drop_duplicates("GO_ID").set_index("GO_ID")["Count"].to_dict()
                      for table in counts]
    records = {}
    for accession, groups in terms.items():
        record: dict[str, object] = dict(groups)
        for aspect, table in zip(_ASPECTS, indexed_counts, strict=True):
            ids = groups[aspect]
            total = get_go_scaled_count(table, ids, frequencies, aspect)
            record[f"{aspect}_enrichment"] = total / len(ids) if ids else 0
        records[accession] = record
    flatten_dict_to_tsv(records, output_filepath)
    print(f"Saved enrichment scores to {output_filepath}")
    if genes is not None:
        terms_path, validation_path = companion_paths(output_filepath)
        term_counts(counts).to_csv(terms_path, sep="\t", index=False)
        validation = validate_genes(genes, records)
        validation.to_csv(validation_path, sep="\t", index=False)
        n_valid = validation["status"].eq("evaluated").sum()
        print(f"Saved GO term counts to {terms_path} and {n_valid} validation folds to {validation_path}")


def make_enrichment_scores_tsv(
    F_data: pd.DataFrame,
    P_data: pd.DataFrame,
    C_data: pd.DataFrame,
    output_filepath: str | Path,
    goa_filepath: str | Path,
    go_json_filepath: str | Path,
) -> None:
    """Score all background proteins using previously calculated term counts."""
    _write_scores(
        (F_data, P_data, C_data), output_filepath,
        preload_goa(goa_filepath), preprocess_json(go_json_filepath),
    )


def _count_terms(
    genes: pd.DataFrame, annotations: pd.DataFrame, labels: Mapping[str, str]
) -> CountTables:
    """Annotate causative genes and weight each distinct term by the proband count."""
    print("Calculating per-GO term weights...")
    counts = {aspect: Counter() for aspect in _ASPECTS}
    training_rows = annotations[annotations.iloc[:, 1].isin(genes[2])]
    for index, row in genes.iterrows():
        groups = translate_go_terms(get_go_terms(training_rows, row[2]), labels)
        for column, terms in groups.items():
            genes.at[index, column] = str(terms)
        for aspect in _ASPECTS:
            # Preserve the blank count row historically produced for an empty list.
            for term in groups[aspect] or [""]:
                counts[aspect][term] += row[1]

    def count_table(aspect: str) -> pd.DataFrame:
        table = pd.DataFrame(counts[aspect].items(), columns=["GO_ID", "Count"])
        table.insert(1, "GO_Term", table["GO_ID"].map(labels))
        return table

    return count_table("F"), count_table("P"), count_table("C")


def add_go_to_tsv(
    goa_filepath: str | Path,
    gene_proband_df: pd.DataFrame,
    go_json_filepath: str | Path,
    output_file: str | Path,
) -> CountTables:
    """Return the three count tables. The output_file argument is retained for callers."""
    return _count_terms(gene_proband_df, preload_goa(goa_filepath), preprocess_json(go_json_filepath))


def main() -> None:
    """Load the GO references once for both weighting and scoring."""
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input", help="Headerless TSV of gene symbols and proband counts")
    parser.add_argument("--output", help="Path to the GO similarity score TSV")
    parser.add_argument("--goa", default=str(DATA_DIR / "goa_human.gaf.gz"), help="Compressed GO annotations")
    parser.add_argument("--go", default=str(DATA_DIR / "go.json"), help="GO ontology JSON")
    parser.add_argument("--offline", action="store_true", help="Skip remote UniProt lookups")
    args = parser.parse_args()

    genes = pd.read_csv(args.input, sep="\t", header=None, dtype={0: str}, keep_default_na=False)
    if len(genes.columns) != 2:
        parser.error("Expected two columns of gene symbols and positive proband counts")
    genes[1] = pd.to_numeric(genes[1], errors="coerce")
    if not (genes[1].gt(0) & genes[1].mod(1).eq(0) & genes[0].str.strip().ne("")).all():
        parser.error("Expected a gene symbol and a positive integer count per row, without a header")
    genes[0] = genes[0].str.strip()
    add_uniprot_ids(genes, load_gene_map(), offline=args.offline)
    annotations = preload_goa(args.goa)
    labels = preprocess_json(args.go)
    counts = _count_terms(genes, annotations, labels)
    _write_scores(counts, args.output, annotations, labels, genes)


if __name__ == "__main__":
    main()
