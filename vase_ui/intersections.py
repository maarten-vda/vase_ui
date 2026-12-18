"""Gene presence and distinct variant overlap between VASE workbooks."""

from collections import Counter, defaultdict
from collections.abc import Mapping

import numpy as np
import pandas as pd


GeneVariantSets = dict[str, set[tuple[str, str, str, str]]]
IntersectionCounts = dict[str, dict[str, int]]


def normalize_variant_component(value: object) -> str:
    """Format whole numbers as integers while preserving strings exactly."""
    if isinstance(value, (int, float, np.integer, np.floating)) and float(value).is_integer():
        return str(int(value))
    return str(value)


def get_gene_variant_sets(dfs: Mapping[str, pd.DataFrame]) -> GeneVariantSets:
    """Collect distinct (chrom, pos, ref, alts) keys per gene across family sheets.

    Chromosome aliases remain distinct. The complete alternate allele field,
    including allele order and spacing, forms one component of the key.
    """
    variants_by_gene = defaultdict(set)
    variant_columns = ['chrom', 'pos', 'ref', 'alts']
    for df in dfs.values():
        if not {'Gene', *variant_columns} <= set(df.columns):
            continue
        for row in df[['Gene', *variant_columns]].itertuples(index=False, name=None):
            gene, *variant = row
            if pd.isna(gene) or str(gene) == '':
                continue
            if any(pd.isna(value) for value in variant):
                continue
            variants_by_gene[str(gene)].add(
                tuple(normalize_variant_component(value) for value in variant)
            )
    return dict(variants_by_gene)


def get_intersection_counts(
    current_variants: GeneVariantSets,
    comparison_variants: Mapping[str, GeneVariantSets],
) -> IntersectionCounts:
    """Record genes present in both files, including zero shared sites.

    Missing genes have a default count of zero but remain absent from the
    keys, so the workbook can distinguish them from genes with other alleles.
    """
    return {
        filename: Counter({
            gene: len(variants & peer_variants[gene])
            for gene, variants in current_variants.items()
            if gene in peer_variants
        })
        for filename, peer_variants in comparison_variants.items()
    }


def add_intersection_columns(
    per_gene_df: pd.DataFrame, intersection_counts: IntersectionCounts
) -> pd.DataFrame:
    """Append shared-gene flags and the existing integer overlap columns."""
    for filename, counts_by_gene in intersection_counts.items():
        per_gene_df[f"shared_gene_{filename}"] = per_gene_df["Gene"].isin(counts_by_gene)
    for filename, counts_by_gene in intersection_counts.items():
        per_gene_df[f"n_isec_{filename}"] = (
            per_gene_df['Gene'].map(counts_by_gene).fillna(0).astype(int)
        )
    return per_gene_df
