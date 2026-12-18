"""Aggregate family sheets for the per-gene workbook and both downstream reports."""

from collections.abc import Callable, Collection, Mapping
from dataclasses import dataclass, field
from pathlib import Path

import pandas as pd

from . import reference_data
from .annotations import clinvar_labels
from .cohort_statistics import de_novo_counts_by_gene
from .gene_hit_rules import CANDIDATE_COLUMNS, GeneHitRules, load_gene_hit_rules
from .genotypes import Genotype, parse_genotype, sample_calls
from .go_validation import mean_go_score
from .intersections import IntersectionCounts, add_intersection_columns, normalize_variant_component
from .phenotypes import PhenotypeProfiles, phenotype_summary, write_phenotype_pairs
from .predictors import candidate_predictor_means
from .reports.formatting import merged_sample_text


FamilySheets = Mapping[str, pd.DataFrame]


class GeneStatistics(dict[str, dict[str, object]]):
    """Retain the profiled carriers separately from the public summary columns."""

    def __init__(self, *, with_phenotypes: bool = False) -> None:
        super().__init__()
        self.profiles: dict[str, PhenotypeProfiles] | None = {} if with_phenotypes else None


GeneSummary = tuple[pd.DataFrame, GeneStatistics, int, str]
_VARIANT_COLUMNS = ["chrom", "pos", "ref", "alts"]
Site = tuple[str, str, str, str]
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


@dataclass(slots=True)
class GeneCarriers:
    """Keep reported sites separate from the ALT alleles observed in affected carriers."""

    sites: set[Site] = field(default_factory=set)
    alleles: set[Site] = field(default_factory=set)
    families: set[str] = field(default_factory=set)
    heterozygous: dict[str, set[Site]] = field(default_factory=dict)
    homozygous: set[tuple[str, Site]] = field(default_factory=set)
    haploid: set[tuple[str, Site]] = field(default_factory=set)

    @property
    def probands(self) -> set[str]:
        return set(self.heterozygous) | {sample for sample, _ in self.homozygous | self.haploid}

    def add_call(self, family: str, site: Site, sample: str, call: Genotype) -> None:
        zygosity = call.workbook_zygosity
        if zygosity is None:
            return
        self.families.add(family)
        alts = site[3].split(",")
        for index in call.alternate_indices:
            if index <= len(alts) and alts[index - 1].strip() not in {"", "."}:
                self.alleles.add((*site[:3], alts[index - 1].strip()))
        if zygosity == "Heterozygous":
            self.heterozygous.setdefault(sample, set()).add(site)
        elif zygosity == "Homozygous alternate":
            self.homozygous.add((sample, site))
        elif zygosity == "Haploid alternate":
            self.haploid.add((sample, site))

    def genotype_counts(
        self, male_probands: Collection[str], is_x_linked: bool
    ) -> tuple[int, int, int, int]:
        """Count het/hom calls per site and compound candidates across distinct loci."""
        het = sum(map(len, self.heterozygous.values()))
        compound = sum(
            len({site[:2] for site in sites}) >= 2 for sites in self.heterozygous.values()
        )
        hemi = 0
        if is_x_linked:
            hemi = sum(sample in male_probands for sample, _ in self.homozygous | self.haploid)
        return len(self.homozygous), het, compound, hemi


def gene_carriers(dfs: FamilySheets, proband_ids: Collection[str]) -> dict[str, GeneCarriers]:
    """Read raw or prepared VASE sheets before merging their sample columns.

    The PED identifies sample columns, including calls the HTML formatter
    leaves as text. Use the row's FORMAT layout and the original raw cell
    when available, including for mixed phased/unphased columns.
    """
    genes: dict[str, GeneCarriers] = {}
    probands = set(map(str, proband_ids))
    for family, df in dfs.items():
        symbol = "SYMBOL" if "SYMBOL" in df else "Gene"
        if df.empty or not {symbol, *_VARIANT_COLUMNS} <= set(df):
            continue
        samples = [col for col in df if str(col) in probands]
        values = df[[symbol, *_VARIANT_COLUMNS]].copy(deep=False)
        values["FORMAT"] = df.get("FORMAT", "GT")
        for col in samples:
            key = f"{col}%raw"
            if key in df:
                values[col] = df[key].where(df[key].notna() & df[key].ne(""), df[col])
            else:
                values[col] = df[col]
        for gene, chrom, pos, ref, alts, fmt, *cells in values.itertuples(index=False, name=None):
            if pd.isna(gene) or gene == "":
                continue
            if gene not in genes:
                genes[gene] = GeneCarriers()
            carriers = genes[gene]
            if any(pd.isna(v) for v in (chrom, pos, ref, alts)):
                continue
            site = tuple(map(normalize_variant_component, (chrom, pos, ref, alts)))
            carriers.sites.add(site)
            for sample, value in zip(samples, cells):
                call = value if isinstance(value, Genotype) else parse_genotype(value, fmt)
                carriers.add_call(family, site, str(sample), call)
    return genes


def calculate_gene_proband_stats(
    gene_df: pd.DataFrame,
    proband_ids: Collection[str],
    male_probands: Collection[str],
    is_x_linked: bool,
) -> tuple[int, int, int, int]:
    """Count genotypes for callers supplying an already merged gene table."""
    carriers = GeneCarriers()
    for row in gene_df.to_dict("records"):
        site = tuple(map(normalize_variant_component, (row[col] for col in _VARIANT_COLUMNS)))
        for sample, raw in sample_calls(row["merged2"]).items():
            if sample in proband_ids:
                carriers.add_call("", site, sample, parse_genotype(raw, row.get("FORMAT", "GT")))
    return carriers.genotype_counts(male_probands, is_x_linked)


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
    phenotypes: PhenotypeProfiles | None = None,
    offline: bool = False,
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
    carriers_by_gene = gene_carriers(dfs, proband_ids)
    de_novo = de_novo_counts_by_gene(pedigree, dfs, variants) if pedigree is not None else {}
    clinvar_pathogenic = _clinvar_pathogenic_counts(variants)
    stats = GeneStatistics(with_phenotypes=phenotypes is not None)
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
            uniprot = reference_data.get_uniprot_from_gene_df(rows, gene, offline=offline)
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
            mean_score = mean_go_score(f_score, p_score, c_score)

        carriers = carriers_by_gene[gene]
        hom, het, compound, hemizygous = carriers.genotype_counts(male_probands, gene in x_genes)
        de_novo_sites, de_novo_calls = de_novo.get(gene, (0, 0))
        stats[gene] = {
            "uniprot": uniprot,
            "full_name": gene_name,
            "gene_length": gene_length,
            "total_n_variants": len(rows),
            "n_unique_variants": len(carriers.sites),
            "n_families": len(carriers.families),
            "n_unique_alleles": len(carriers.alleles),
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
        if phenotypes is not None and stats.profiles is not None:
            profiles = {p: phenotypes[p] for p in carriers.probands if p in phenotypes}
            stats.profiles[gene] = profiles
            pair_count, mean = phenotype_summary(profiles)
            stats[gene]["n_phenotype_pairs"] = pair_count
            stats[gene]["mean_phenotype_similarity"] = mean

    missing_text = str(missing_scores).replace("'", "").replace("[", "").replace("]", "")
    return variants, stats, len(genes_covered), missing_text


def _statistics_frame(stats: GeneStatistics) -> pd.DataFrame:
    """Keep the Gene header even when no variants survive panel filtering."""
    frame = pd.DataFrame.from_dict(stats, orient="index")
    frame.index.name = "Gene"
    return frame.reset_index().sort_values(by="Gene")


def _add_undiagnosed_counts(stats: GeneStatistics, subset: GeneStatistics) -> None:
    """Include zero counts even when all selected family sheets were filtered out."""
    for gene, fields in stats.items():
        selected = subset.get(gene, {})
        for key in fields.keys() - _SHARED_FIELDS:
            default = None if key == "mean_phenotype_similarity" else 0
            fields[f"{key}_undiagnosed"] = selected.get(key, default)


def _mark_undiagnosed_variants(variants: pd.DataFrame, subset: pd.DataFrame) -> None:
    """Preserve the existing match on coordinates, alleles and formatted sample text."""
    columns = [*_VARIANT_COLUMNS, "merged_proband_columns"]
    matched = variants[columns].merge(
        subset[columns].drop_duplicates(), on=columns, how="left", indicator=True
    )
    variants["undiagnosed_variant"] = matched["_merge"] == "both"


def candidate_genes(
    per_gene: pd.DataFrame, predictor_means: pd.DataFrame, gene_hit_rules: GeneHitRules | None = None,
) -> pd.DataFrame:
    """Select from all summary statistics and return the fixed candidate worksheet columns."""
    rules = gene_hit_rules if gene_hit_rules is not None else load_gene_hit_rules()
    selected = rules.select(per_gene, predictor_means)
    genes = per_gene.loc[selected].reindex(columns=list(CANDIDATE_COLUMNS)).rename(columns=CANDIDATE_COLUMNS)
    genes["mean_go_enrichment"] = pd.to_numeric(genes["mean_go_enrichment"], errors="coerce")
    return genes


def _write_gene_workbook(
    output: str | Path, summary: pd.DataFrame, candidates: pd.DataFrame,
    profiles: Mapping[str, PhenotypeProfiles] | None,
) -> None:
    """Keep the original summary first and stream optional pair sheets last."""
    from openpyxl import Workbook
    from openpyxl.cell import WriteOnlyCell
    from openpyxl.styles import Font
    from openpyxl.utils import get_column_letter

    book = Workbook(write_only=True)
    for name, frame in [("Sheet1", summary), ("Candidate_genes", candidates)]:
        sheet = book.create_sheet(name)
        if name == "Candidate_genes":
            sheet.freeze_panes = "B2"
            sheet.auto_filter.ref = f"A1:{get_column_letter(len(frame.columns))}{len(frame) + 1}"
            for i, column in enumerate(frame.columns, 1):
                sheet.column_dimensions[get_column_letter(i)].width = max(15, len(column) + 5)
        headers = [WriteOnlyCell(sheet, value=column) for column in frame.columns]
        for cell in headers:
            cell.font = Font(bold=True)
        sheet.append(headers)
        for row in frame.itertuples(index=False, name=None):
            sheet.append([None if pd.isna(value) else value for value in row])
    if profiles is not None:
        write_phenotype_pairs(book, profiles)
    book.save(output)


def generate_per_gene_df(
    dfs: FamilySheets,
    undiagnosed_ids: Collection[str],
    output: str | Path,
    intersection_counts: IntersectionCounts | None = None,
    *,
    summarize: Callable[[FamilySheets], GeneSummary],
    gene_panel: Collection[str] | None = None,
    predictor_means: pd.DataFrame | None = None,
    gene_hit_rules: GeneHitRules | None = None,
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
    if predictor_means is None:
        predictor_means = candidate_predictor_means(dfs.values())
    candidates = candidate_genes(per_gene, predictor_means, gene_hit_rules)
    profiles = stats.profiles if isinstance(stats, GeneStatistics) else None
    _write_gene_workbook(output, per_gene, candidates, profiles)
    print(f"Per-gene statistics saved to {output}")

    if selected:
        if subset.empty:
            # Filtering can leave selected families without variant columns to match.
            variants["undiagnosed_variant"] = False
        else:
            _mark_undiagnosed_variants(variants, subset)
    return variants, per_gene, subset, subset_frame
