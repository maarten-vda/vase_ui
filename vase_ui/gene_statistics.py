"""Aggregate family sheets for the per-gene workbook and both downstream reports."""

from collections.abc import Callable, Collection, Mapping
from pathlib import Path

import pandas as pd

from . import reference_data
from .annotations import clinvar_labels
from .cohort_statistics import de_novo_counts_by_gene
from .genotypes import hemizygous_if_x_linked, parse_genotype, sample_calls
from .intersections import IntersectionCounts, add_intersection_columns
from .reports.formatting import merged_sample_text


FamilySheets = Mapping[str, pd.DataFrame]
GeneStatistics = dict[str, dict[str, object]]
GeneSummary = tuple[pd.DataFrame, GeneStatistics, int, str]
_VARIANT_COLUMNS = ["chrom", "pos", "ref", "alts"]
_PATHOGENIC_LABELS = {"pathogenic", "likely pathogenic", "pathogenic/likely pathogenic"}
_SHARED_FIELDS = {
    "uniprot", "full_name", "gene_length", "f_enrichment", "p_enrichment", "c_enrichment",
    "mean_go_enrichment",
}


def _first_go_rows(scores: pd.DataFrame) -> dict[str, int]:
    """Index the first row for each accession without changing the score columns."""
    positions = {}
    for position, key in enumerate(scores["Key"]):
        if pd.notna(key):
            positions.setdefault(key, position)
    return positions


def get_go_enrichments(
    uniprot: str | None,
    go_enrichments_df: pd.DataFrame,
    *,
    first_rows: Mapping[str, int] | None = None,
) -> tuple:
    """Use the first matching UniProt record and report accessions without scores."""
    if first_rows is None:
        first_rows = _first_go_rows(go_enrichments_df)
    try:
        row = first_rows[uniprot]
        return (
            go_enrichments_df["F_enrichment_norm"].iloc[row],
            go_enrichments_df["P_enrichment_norm"].iloc[row],
            go_enrichments_df["C_enrichment_norm"].iloc[row],
            None,
        )
    except KeyError:
        return "", "", "", uniprot


def calculate_gene_proband_stats(
    gene_df: pd.DataFrame,
    proband_ids: Collection[str],
    male_probands: Collection[str],
    is_x_linked: bool,
) -> tuple[int, int, int, int]:
    """Count worksheet observations using the original per-gene genotype rules.

    The workbook counts literal 1/1 and 0/1 calls. Its compound column counts
    each repeat appearance of a proband key, regardless of the genotype.
    The cohort TSV applies its own distinct-site and carrier rules.
    """
    homozygous = heterozygous = repeat_probands = hemizygous = 0
    seen = set()
    for merged in gene_df["merged2"]:
        for sample, raw_call in sample_calls(merged).items():
            if sample not in proband_ids:
                continue
            zygosity = parse_genotype(raw_call).workbook_zygosity
            if zygosity == "Homozygous alternate":
                homozygous += 1
                if is_x_linked and hemizygous_if_x_linked(zygosity, male=sample in male_probands):
                    hemizygous += 1
            elif zygosity == "Heterozygous":
                heterozygous += 1

            if sample in seen:
                repeat_probands += 1
            seen.add(sample)
    return homozygous, heterozygous, repeat_probands, hemizygous


def _merge_sample_columns(df: pd.DataFrame) -> pd.DataFrame:
    """Retain the raw dictionary and formatted sample text used by later report steps."""
    raw_columns = [col for col in df if str(col).endswith("%raw") and col[:-4] in df]
    samples = [col[:-4] for col in raw_columns]
    positions = {column: index for index, column in enumerate(df.columns)}
    pairs = [(sample, positions[f"{sample}%raw"], positions[sample]) for sample in samples]

    raw_calls = []
    display_calls = []
    for row in df.itertuples(index=False, name=None):
        raw = {sample: row[raw_index] for sample, raw_index, _ in pairs}
        display = {sample: row[index] for sample, _, index in pairs}
        raw_calls.append(str(raw))
        display_calls.append(merged_sample_text(display))

    # The undiagnosed subset and the complete report can share these source sheets.
    df["merged_proband_columns"] = display_calls
    df["merged2"] = raw_calls
    return df.drop(columns=raw_columns + samples, errors="ignore")


def _clinvar_pathogenic_counts(variants: pd.DataFrame) -> dict[str, int]:
    """Count each qualifying site once per gene, even across multiple families."""
    significance = variants.get("Clinical Significance", variants.get("CLIN_SIG"))
    if significance is None:
        return {}
    matches = significance.map(lambda value: not _PATHOGENIC_LABELS.isdisjoint(clinvar_labels(value)))
    sites = variants.loc[matches, ["Gene", *_VARIANT_COLUMNS]].dropna().drop_duplicates()
    return sites.groupby("Gene", sort=False).size().to_dict()


def concatenate_dfs(
    dfs: FamilySheets,
    proband_ids: Collection[str],
    male_probands: Collection[str],
    *,
    pedigree: pd.DataFrame | None = None,
    go_enrichments_df: pd.DataFrame | None = None,
    x_genes: Collection[str] | None = None,
    gene_map: Mapping[str, str] | None = None,
    uniprot_db: Mapping[str, Mapping[str, object]] | None = None,
) -> GeneSummary:
    """Combine annotated sheets and compute the workbook statistics for each gene."""
    frames = [_merge_sample_columns(df) for df in dfs.values() if not df.empty]
    variants = pd.concat(frames, ignore_index=True) if frames else pd.DataFrame(columns=["Gene"])
    del frames
    genes_covered = variants["Gene"].unique().tolist()
    if "" in genes_covered:
        genes_covered.remove("")

    proband_ids = set(proband_ids)
    male_probands = set(male_probands)
    de_novo = de_novo_counts_by_gene(pedigree, dfs, variants) if pedigree is not None else {}
    clinvar_pathogenic = _clinvar_pathogenic_counts(variants)
    stats = {}
    missing_scores = []
    go_rows = None
    for gene, rows in variants.groupby("Gene", sort=False, dropna=False):
        if pd.isna(gene) or gene == "":
            continue
        if x_genes is None:
            x_genes = reference_data.load_x_genes()
        if uniprot_db is None:
            uniprot_db = reference_data.load_uniprot_db()
        if gene_map is None:
            gene_map = reference_data.load_gene_map()
        if gene in gene_map:
            uniprot = gene_map[gene]
        else:
            uniprot = reference_data.get_uniprot_from_gene_df(rows, gene)
        gene_name = uniprot_db[uniprot]["gene_name"] if uniprot in uniprot_db else ""
        gene_length = uniprot_db[uniprot]["length"] if uniprot in uniprot_db else 0

        if go_enrichments_df is None:
            f_score = p_score = c_score = mean_score = "N/A"
        else:
            if go_rows is None:
                go_rows = _first_go_rows(go_enrichments_df)
            f_score, p_score, c_score, missing = get_go_enrichments(
                uniprot, go_enrichments_df, first_rows=go_rows
            )
            if missing is not None:
                missing_scores.append(missing)
            # A zero in any category currently gives a zero workbook mean.
            mean_score = (f_score + p_score + c_score) / 3 if f_score and p_score and c_score else 0

        hom, het, compound, hemizygous = calculate_gene_proband_stats(
            rows, proband_ids, male_probands, gene in x_genes
        )
        de_novo_sites, de_novo_calls = de_novo.get(gene, (0, 0))
        stats[gene] = {
            "uniprot": uniprot,
            "full_name": gene_name,
            "gene_length": gene_length,
            "total_n_variants": len(rows),
            "n_recurrent": int(rows.groupby(_VARIANT_COLUMNS).size().gt(1).sum()),
            "n_de_novo_variants": de_novo_sites,
            "n_de_novo_calls": de_novo_calls,
            "n_clinvar_pathogenic": clinvar_pathogenic.get(gene, 0),
            "n_chrX_hemizygotes": hemizygous,
            "n_hom_probands": hom,
            "n_het_probands": het,
            "n_comp_het_probands": compound,
            "f_enrichment": f_score,
            "p_enrichment": p_score,
            "c_enrichment": c_score,
            "mean_go_enrichment": mean_score,
        }

    missing_text = str(missing_scores).replace("'", "").replace("[", "").replace("]", "")
    return variants, stats, len(genes_covered), missing_text


def _statistics_frame(stats: GeneStatistics) -> pd.DataFrame:
    """Keep the Gene header even when no variants survive panel filtering."""
    frame = pd.DataFrame.from_dict(stats, orient="index")
    frame.index.name = "Gene"
    return frame.reset_index().sort_values(by="Gene")


def _add_undiagnosed_counts(stats: GeneStatistics, subset: GeneStatistics) -> None:
    """Copy only the count fields for genes represented in the selected families."""
    for gene, fields in subset.items():
        for key, value in fields.items():
            if key not in _SHARED_FIELDS:
                stats[gene][f"{key}_undiagnosed"] = value


def _mark_undiagnosed_variants(variants: pd.DataFrame, subset: pd.DataFrame) -> None:
    """Preserve the existing match on coordinates, alleles and formatted sample text."""
    columns = [*_VARIANT_COLUMNS, "merged_proband_columns"]
    matched = variants[columns].merge(
        subset[columns].drop_duplicates(), on=columns, how="left", indicator=True
    )
    variants["undiagnosed_variant"] = matched["_merge"] == "both"


def generate_per_gene_df(
    dfs: FamilySheets,
    undiagnosed_ids: Collection[str],
    output: str | Path,
    intersection_counts: IntersectionCounts | None = None,
    *,
    summarize: Callable[[FamilySheets], GeneSummary],
    gene_panel: Collection[str] | None = None,
) -> tuple[pd.DataFrame, pd.DataFrame, pd.DataFrame, pd.DataFrame]:
    """Write Excel and return the all-family and undiagnosed variant and gene frames.

    Pass the same report-specific summary function for both sets of families.
    The subset is processed first, as its source frames are shared with the full report.
    """
    selected = {name: frame for name, frame in dfs.items() if name in undiagnosed_ids}
    if selected:
        subset, subset_stats, _, _ = summarize(selected)
        subset_frame = _statistics_frame(subset_stats)
    else:
        subset = pd.DataFrame()
        subset_frame = pd.DataFrame()

    variants, stats, gene_count, missing_scores = summarize(dfs)
    print(f"Processed {gene_count} genes with variants in input spreadsheet.")
    if missing_scores:
        print(
            "GO enrichment data was not available for the following genes since uniprot IDs "
            f"were not found in the GO enrichment dataframe: \n{missing_scores}"
        )

    if selected:
        _add_undiagnosed_counts(stats, subset_stats)
    per_gene = _statistics_frame(stats)
    if gene_panel is not None:
        per_gene.insert(1, "in_panel", per_gene["Gene"].isin(gene_panel))
    if selected:
        # Place each subset count immediately after its all-family counterpart.
        columns = []
        for column in per_gene.columns:
            if not column.endswith("_undiagnosed"):
                columns.append(column)
                if f"{column}_undiagnosed" in per_gene:
                    columns.append(f"{column}_undiagnosed")
        per_gene = per_gene[columns]

    add_intersection_columns(per_gene, intersection_counts or {})
    per_gene.replace(to_replace=r"^\s*$", value=0, regex=True, inplace=True)
    per_gene.fillna(0, inplace=True)
    per_gene.to_excel(output, index=False)
    print(f"Per-gene statistics saved to {output}")

    if selected:
        if subset.empty:
            # Filtering can leave selected families without variant columns to match.
            variants["undiagnosed_variant"] = False
        else:
            _mark_undiagnosed_variants(variants, subset)
    return variants, per_gene, subset, subset_frame
