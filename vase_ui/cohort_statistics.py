"""Family structure and variant counts for the per-workbook cohort TSV."""

from collections import Counter, defaultdict
from collections.abc import Collection, Iterator, Mapping
from pathlib import Path
from typing import TextIO

import pandas as pd

from . import reference_data
from .genotypes import Genotype, hemizygous_if_x_linked, parse_genotype, sample_calls


_VARIANT_COLUMNS = ("chrom", "pos", "ref", "alts")
_ParentIDs = tuple[str | None, str | None]


def get_report_samples_by_family(
    dfs: Mapping[str, pd.DataFrame], ped_file_df: pd.DataFrame
) -> dict[str, set[str]]:
    """Match worksheet headers, including %raw columns, to individuals in this PED."""
    ped_sample_ids = set(ped_file_df["individual_id"].astype(str))
    return {
        str(family_id): ped_sample_ids.intersection(
            str(column).split("%", 1)[0] for column in df.columns
        )
        for family_id, df in dfs.items()
    }


def _reported_parent(value: object, family_samples: Collection[str]) -> str | None:
    """Return a parent's PED identifier only when it is present on the family sheet."""
    if pd.isna(value) or str(value).strip() in {"", "0", ".", "nan", "None"}:
        return None
    return str(value) if str(value) in family_samples else None


def _family_structure(
    proband_rows: pd.DataFrame, report_samples_by_family: Mapping[str, Collection[str]]
) -> tuple[dict[str, _ParentIDs], Counter[int]]:
    """Count each affected PED row by the number of parents present on its sheet."""
    proband_parents = {}
    parent_counts = Counter()
    for _, proband in proband_rows.iterrows():
        samples = report_samples_by_family.get(str(proband["family_id"]), ())
        father = _reported_parent(proband["father_id"], samples)
        mother = _reported_parent(proband["mother_id"], samples)
        proband_parents[str(proband["individual_id"])] = (father, mother)
        parent_counts[(father is not None) + (mother is not None)] += 1
    return proband_parents, parent_counts


def _variant_rows(variant_df: pd.DataFrame) -> Iterator[tuple[str, tuple, dict]]:
    """Yield annotated sites with complete coordinates and their original sample calls."""
    required = {*_VARIANT_COLUMNS, "Gene", "merged2"}
    if variant_df.empty or not required.issubset(variant_df.columns):
        return
    for _, variant in variant_df.iterrows():
        gene = str(variant["Gene"])
        if pd.isna(variant["Gene"]) or gene == "":
            continue
        variant_id = tuple(variant[column] for column in _VARIANT_COLUMNS)
        if any(pd.isna(value) for value in variant_id):
            continue
        yield gene, variant_id, sample_calls(variant["merged2"])


def _both_parents_reference(parent_ids: _ParentIDs, calls: dict) -> bool:
    """Require two reported parents and fully called reference genotypes on this row."""
    for parent_id in parent_ids:
        if parent_id is None:
            return False
        raw_call = calls.get(parent_id)
        if raw_call is None:
            return False
        if not parse_genotype(raw_call).is_reference:
            return False
    return True


def _proband_carriers(
    calls: dict, parents: Mapping[str, _ParentIDs]
) -> Iterator[tuple[str, Genotype, bool]]:
    """Apply the same carrier and de novo criteria to the workbook and cohort TSV."""
    for sample, raw_call in calls.items():
        sample = str(sample)
        if sample not in parents:
            continue
        genotype = parse_genotype(raw_call)
        if genotype.is_cohort_carrier:
            yield sample, genotype, _both_parents_reference(parents[sample], calls)


def _scaled_count(carriers_by_variant: Mapping[tuple, set[str]]) -> int:
    """Count each distinct proband–variant pair once."""
    return sum(len(carriers) for carriers in carriers_by_variant.values())


def de_novo_counts_by_gene(
    pedigree: pd.DataFrame,
    families: Mapping[str, pd.DataFrame],
    variants: pd.DataFrame,
) -> dict[str, tuple[int, int]]:
    """Count distinct de novo sites and proband–site pairs using the TSV rules."""
    probands = pedigree[pd.to_numeric(pedigree["affected"], errors="coerce") == 2]
    parents, counts = _family_structure(probands, get_report_samples_by_family(families, pedigree))
    if not counts[2]:
        return {}

    by_gene = defaultdict(lambda: defaultdict(set))
    for gene, site, calls in _variant_rows(variants):
        for sample, _, is_de_novo in _proband_carriers(calls, parents):
            if is_de_novo:
                by_gene[gene][site].add(sample)
    return {gene: (len(sites), _scaled_count(sites)) for gene, sites in by_gene.items()}


def calculate_cohort_stats(
    ped_file_df: pd.DataFrame,
    report_samples_by_family: Mapping[str, Collection[str]],
    variant_df: pd.DataFrame,
    *,
    x_genes: Collection[str] | None = None,
) -> list[tuple[str, int]]:
    """Calculate ordered cohort statistics for one workbook and its associated PED."""
    proband_rows = ped_file_df[pd.to_numeric(ped_file_df["affected"], errors="coerce") == 2]
    male = pd.to_numeric(proband_rows["sex"], errors="coerce") == 1
    male_proband_ids = set(proband_rows.loc[male, "individual_id"].astype(str))
    proband_parents, parent_counts = _family_structure(proband_rows, report_samples_by_family)

    variant_probands = defaultdict(set)
    de_novo = defaultdict(set)
    homozygous = defaultdict(set)
    heterozygous = defaultdict(set)
    hemizygous = defaultdict(set)
    gene_variant_probands = defaultdict(set)
    compound_het_positions = defaultdict(set)

    for gene, variant_id, calls in _variant_rows(variant_df):
        for sample_id, genotype, is_de_novo in _proband_carriers(calls, proband_parents):
            variant_probands[variant_id].add(sample_id)
            gene_variant_probands[(gene, variant_id)].add(sample_id)
            if is_de_novo:
                de_novo[variant_id].add(sample_id)

            zygosity = genotype.cohort_zygosity
            if zygosity == "Homozygous alternate":
                homozygous[variant_id].add(sample_id)
            elif zygosity == "Heterozygous":
                heterozygous[variant_id].add(sample_id)
                # Split ALT records at a single locus are one position.
                compound_het_positions[(gene, sample_id)].add(variant_id[:2])

            if hemizygous_if_x_linked(zygosity, male=sample_id in male_proband_ids):
                if x_genes is None:
                    x_genes = reference_data.load_x_genes()
                if gene in x_genes:
                    hemizygous[variant_id].add(sample_id)

    recurrent = {site: ids for site, ids in variant_probands.items() if len(ids) > 1}
    recurrent_genes = {
        gene for (gene, _), ids in gene_variant_probands.items() if len(ids) > 1
    }
    compound_het_probands = {
        sample for (_, sample), loci in compound_het_positions.items() if len(loci) > 1
    }
    # The gene denominator includes annotated rows without an eligible proband call.
    genes = set(variant_df["Gene"].dropna().astype(str)) - {""} if "Gene" in variant_df else set()

    return [
        ("Number of probands", len(proband_parents)),
        ("Number of trios", parent_counts[2]),
        ("Number of doublets", parent_counts[1]),
        ("Number of singletons", parent_counts[0]),
        ("Number of unique genes", len(genes)),
        ("Number of unique variants", len(variant_probands)),
        ("Number of variants scaled by probands", _scaled_count(variant_probands)),
        ("Number of unique de novo variants", len(de_novo)),
        ("Number of de novo variants scaled by probands", _scaled_count(de_novo)),
        ("Number of unique homozygous variants", len(homozygous)),
        (
            "Number of homozygous variants scaled by how many probands they are found in",
            _scaled_count(homozygous),
        ),
        ("Number of unique heterozygous variants", len(heterozygous)),
        ("Number of heterozygous variants scaled by probands", _scaled_count(heterozygous)),
        ("Number of unique hemizygous variants", len(hemizygous)),
        ("Number of hemizygous variants scaled by probands", _scaled_count(hemizygous)),
        ("Number of unique recurrent variants", len(recurrent)),
        ("Number of recurrent variants scaled by number of probands", _scaled_count(recurrent)),
        ("Number of genes with recurrent variants", len(recurrent_genes)),
        ("Number of compound heterozygous probands", len(compound_het_probands)),
    ]


def write_cohort_stats(
    ped_file_df: pd.DataFrame,
    report_samples_by_family: Mapping[str, Collection[str]],
    variant_df: pd.DataFrame,
    output_path: str | Path | TextIO,
    *,
    x_genes: Collection[str] | None = None,
) -> None:
    """Write the cohort TSV with the original statistic labels and row order."""
    stats = calculate_cohort_stats(
        ped_file_df, report_samples_by_family, variant_df, x_genes=x_genes
    )
    pd.DataFrame(stats, columns=["Statistic", "Count"]).to_csv(output_path, sep="\t", index=False)
