"""Aggregate family sheets for the per-gene workbook and both downstream reports."""

from collections.abc import Callable, Collection, Mapping
from dataclasses import dataclass, field
from pathlib import Path

import numpy as np
from vase_ui import aliases as identifiers
import pandas as pd

from . import reference_data
from .annotations import clinvar_labels
from .cohort_statistics import de_novo_counts_by_gene
from .gene_hit_rules import CANDIDATE_COLUMNS, GeneHitRules, is_boolean_field, load_gene_hit_rules
from .gencc import GENCC_FLAGS, GENCC_LABELS, annotate_gencc
from .genotypes import Genotype, parse_genotype, sample_calls
from .go_validation import mean_go_score
from .intersections import IntersectionCounts, add_intersection_columns, normalize_variant_component
from .params import DEFAULTS
from .phenotype_validation import evaluate_metrics
from .phenotypes import PhenotypeAnalysis, PhenotypeProfiles, analyse_phenotypes, write_phenotype_sheets
from .predictors import candidate_predictor_means
from .reports.formatting import merged_sample_text
from .transcripts import ALT_INDICES, carried_alleles


FamilySheets = Mapping[str, pd.DataFrame]


class GeneStatistics(dict[str, dict[str, object]]):
    """Retain the profiled carriers separately from the public summary columns."""

    analysis: PhenotypeAnalysis | None = None


GeneSummary = tuple[pd.DataFrame, GeneStatistics, int, str]
_VARIANT_COLUMNS = ["chrom", "pos", "ref", "alts"]
Site = tuple[str, str, str, str]
_PATHOGENIC_LABELS = {"pathogenic", "likely pathogenic", "pathogenic/likely pathogenic"}
_HUMAP_FIELDS = ("humap_score", "humap_score_norm", "humap_is_seed")
_SHARED_FIELDS = {
    *_HUMAP_FIELDS,
    "uniprot", "full_name", "gene_length", "f_enrichment", "p_enrichment", "c_enrichment",
    "mean_go_enrichment", "mean_go_enrichment_norm", "mango_is_seed",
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
    allele_families: dict[Site, set[str]] = field(default_factory=dict)
    families: set[str] = field(default_factory=set)
    heterozygous: dict[str, set[Site]] = field(default_factory=dict)
    homozygous: set[tuple[str, Site]] = field(default_factory=set)
    haploid: set[tuple[str, Site]] = field(default_factory=set)

    @property
    def alleles(self):
        return self.allele_families.keys()

    @property
    def probands(self) -> set[str]:
        return set(self.heterozygous) | {sample for sample, _ in self.homozygous | self.haploid}

    def add_call(
        self, family: str, site: Site, sample: str, call: Genotype, annotated: object = None,
    ) -> None:
        zygosity = call.workbook_zygosity
        if zygosity is None:
            return
        alleles = carried_alleles(site, call.alternate_indices, annotated)
        if not alleles:
            return
        self.families.add(family)
        for allele in alleles:
            self.allele_families.setdefault(allele, set()).add(family)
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

    Use the row's FORMAT layout and original raw cell when available.
    """
    genes: dict[str, GeneCarriers] = {}
    probands = set(map(str, proband_ids))
    for family, df in dfs.items():
        symbol = "SYMBOL" if "SYMBOL" in df else "Gene"
        if df.empty or not {symbol, *_VARIANT_COLUMNS} <= set(df):
            continue
        samples = [col for col in df if str(col) in probands]
        fields = {col: df[col] for col in (symbol, *_VARIANT_COLUMNS)}
        fields["FORMAT"] = df.get("FORMAT", "GT")
        fields[ALT_INDICES] = df.get(ALT_INDICES, "")
        for col in samples:
            key = f"{col}%raw"
            if key in df:
                fields[col] = df[key].where(df[key].notna() & df[key].ne(""), df[col])
            else:
                fields[col] = df[col]
        values = pd.DataFrame(fields, index=df.index)
        for gene, chrom, pos, ref, alts, fmt, annotated, *cells in values.itertuples(index=False, name=None):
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
                carriers.add_call(family, site, str(sample), call, annotated)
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
                carriers.add_call("", site, sample, parse_genotype(raw, row.get("FORMAT", "GT")), row.get(ALT_INDICES))
    return carriers.genotype_counts(male_probands, is_x_linked)


def _merge_sample_columns(df: pd.DataFrame) -> pd.DataFrame:
    """Build both sample summaries together, leaving shared family sheets untouched."""
    raw_columns = [col for col in df if str(col).endswith("%raw") and col[:-4] in df]
    samples = [col[:-4] for col in raw_columns]
    if samples:
        # Avoid materialising every VEP annotation in a Python tuple for each row.
        raw_calls = [
            str(dict(zip(samples, row))) for row in df[raw_columns].itertuples(index=False, name=None)
        ]
        display_calls = [
            merged_sample_text(dict(zip(samples, row))) for row in df[samples].itertuples(index=False, name=None)
        ]
    else:
        raw_calls, display_calls = "{}", ""
    merged = pd.DataFrame(
        {"merged_proband_columns": display_calls, "merged2": raw_calls}, index=df.index,
    )
    annotations = df.drop(columns=[*raw_columns, *samples, *merged.columns], errors="ignore")
    return pd.concat([annotations, merged], axis=1, copy=False)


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
    humap_scores: pd.DataFrame | None = None,
    phenotypes: PhenotypeProfiles | None = None,
    phenotype_metric: str = DEFAULTS["phenotypes"]["metric"],
    diagnoses: Mapping[str, set[str]] | None = None,
    comparison_prefix: Path | str | None = None,
    phenotype_analysis: PhenotypeAnalysis | None = None,
    phenotype_permutations: int = DEFAULTS["phenotypes"]["permutations"],
    phenotype_seed: int = DEFAULTS["phenotypes"]["random_seed"],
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
    stats = GeneStatistics()
    if phenotype_analysis is not None:
        stats.analysis = phenotype_analysis
    elif phenotypes is not None:
        carriers = {g: c.probands for g, c in carriers_by_gene.items()}

        def analyse(scorer):
            return analyse_phenotypes(
                phenotypes, carriers, dfs, proband_ids, pedigree, scorer=scorer,
                permutations=phenotype_permutations, seed=phenotype_seed,
            )

        stats.analysis = evaluate_metrics(analyse, phenotype_metric, diagnoses, comparison_prefix)
    missing_scores = []
    go_rows = None
    humap = humap_scores.set_index("Key") if humap_scores is not None else None
    # Group just the fields needed for UniProt fallback and per-gene row counts.
    columns = [c for c in ("Gene", "SWISSPROT", "UniProt", "TREMBL") if c in variants]
    for gene, rows in variants[columns].groupby("Gene", sort=False, dropna=False):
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
        uniprot = identifiers.current.get().protein(uniprot)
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
            if uniprot in go_rows and "mean_go_enrichment" in go_enrichments_df:
                mean_score = go_enrichments_df["mean_go_enrichment"].iat[go_rows[uniprot]]

        carriers = carriers_by_gene[gene]
        hom, het, compound, hemizygous = carriers.genotype_counts(male_probands, gene in x_genes)
        de_novo_sites, de_novo_calls = de_novo.get(gene, (0, 0))
        stats[gene] = {
            "full_name": gene_name,
            "gene_length": gene_length,
            "uniprot": uniprot,
            "total_n_variants": len(rows),
            "n_unique_variants": len(carriers.sites),
            "n_families": len(carriers.families),
            "n_unique_alleles": len(carriers.alleles),
            "n_recurrent": sum(len(ids) >= 2 for ids in carriers.allele_families.values()),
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
        if go_enrichments_df is not None:
            for field in ("mean_go_enrichment_norm", "mango_is_seed"):
                if field in go_enrichments_df:
                    stats[gene][field] = (go_enrichments_df[field].iat[go_rows[uniprot]]
                                          if uniprot in go_rows else None)
        if humap is not None:
            stats[gene].update({field: humap.at[uniprot, field] if uniprot in humap.index else None
                                for field in _HUMAP_FIELDS})
        if stats.analysis is not None:
            stats[gene].update(stats.analysis.summaries[gene])

    missing_text = str(missing_scores).replace("'", "").replace("[", "").replace("]", "")
    return variants, stats, len(genes_covered), missing_text


def _statistics_frame(stats: GeneStatistics) -> pd.DataFrame:
    """Keep the leading gene columns even when no variants survive panel filtering."""
    if not stats:
        return pd.DataFrame(columns=["Gene", "full_name", "gene_length"])
    frame = pd.DataFrame.from_dict(stats, orient="index")
    frame.index.name = "Gene"
    return frame.reset_index().sort_values(by="Gene")


def _add_undiagnosed_counts(stats: GeneStatistics, subset: GeneStatistics) -> None:
    """Include zero counts even when all selected family sheets were filtered out."""
    for gene, fields in stats.items():
        selected = subset.get(gene, {})
        for key in fields.keys() - _SHARED_FIELDS:
            default = 0 if key.startswith("n_") or key == "total_n_variants" else None
            fields[f"{key}_undiagnosed"] = selected.get(key, default)


def candidate_genes(
    per_gene: pd.DataFrame, predictor_means: pd.DataFrame, gene_hit_rules: GeneHitRules | None = None,
) -> pd.DataFrame:
    """Return selected genes with their matching rules and rule inputs."""
    rules = gene_hit_rules if gene_hit_rules is not None else load_gene_hit_rules()
    selected, evidence, _ = rules.evaluate(per_gene, predictor_means)
    return _candidate_sheet(per_gene, selected, evidence)


def _candidate_sheet(
    per_gene: pd.DataFrame, selected: pd.Series, evidence: pd.DataFrame,
) -> pd.DataFrame:
    columns = list(CANDIDATE_COLUMNS)
    for field in ("mean_go_enrichment_norm", "mango_is_seed", *_HUMAP_FIELDS, *GENCC_FLAGS, *GENCC_LABELS,
                  "n_phenotyped_families", "n_phenotype_pairs", "expected_HPO_overlap",
                  "HPO_overlap_difference", "HPO_empirical_p", "HPO_FDR"):
        if field in per_gene:
            columns.append(field)
    genes = per_gene.loc[selected].reindex(columns=columns).rename(columns=CANDIDATE_COLUMNS)
    genes["mean_go_enrichment"] = pd.to_numeric(genes["mean_go_enrichment"], errors="coerce")
    # Compare source names before applying the shorter candidate column aliases.
    extra = [field for field in evidence if field not in columns]
    return pd.concat([genes, evidence.loc[selected, extra]], axis=1)


def _write_gene_workbook(
    output: str | Path, sheets: Mapping[str, pd.DataFrame], analysis: PhenotypeAnalysis | None,
) -> None:
    """Keep the original summary first and stream optional pair sheets last."""
    from openpyxl import Workbook
    from openpyxl.cell import WriteOnlyCell
    from openpyxl.styles import Font
    from openpyxl.utils import get_column_letter

    flag_values = {0: False, 1: True, "0": False, "1": True, "false": False, "true": True}
    book = Workbook(write_only=True)
    for name, frame in sheets.items():
        sheet = book.create_sheet(name)
        if name != "Sheet1":
            sheet.freeze_panes = "B2"
            sheet.auto_filter.ref = f"A1:{get_column_letter(len(frame.columns))}{len(frame) + 1}"
            for i, column in enumerate(frame.columns, 1):
                width = 60 if column in {"expression", "rule", "matched_rules", "exclusion_rules"} else 15
                sheet.column_dimensions[get_column_letter(i)].width = max(width, len(column) + 5)
        headers = [WriteOnlyCell(sheet, value=column) for column in frame.columns]
        for cell in headers:
            cell.font = Font(bold=True)
        sheet.append(headers)
        flags = [i for i, column in enumerate(frame.columns)
                 if column == "selected" or is_boolean_field(column)]
        for row in frame.itertuples(index=False, name=None):
            values = [None if pd.isna(v) else v.item() if isinstance(v, np.generic) else v for v in row]
            for i in flags:
                value = values[i]
                if value is not None:
                    values[i] = flag_values[value.casefold() if isinstance(value, str) else value]
            sheet.append(values)
    if analysis is not None:
        write_phenotype_sheets(book, analysis)
    book.save(output)


def generate_per_gene_df(
    dfs: FamilySheets,
    undiagnosed_ids: Collection[str] | None,
    output: str | Path,
    intersection_counts: IntersectionCounts | None = None,
    *,
    summarize: Callable[[FamilySheets], GeneSummary],
    summarize_subset: Callable[[FamilySheets], GeneSummary] | None = None,
    gene_panel: Collection[str] | None = None,
    predictor_means: pd.DataFrame | None = None,
    undiagnosed_predictor_means: pd.DataFrame | None = None,
    undiagnosed_intersections: IntersectionCounts | None = None,
    gencc: pd.DataFrame | None = None,
    gene_hit_rules: GeneHitRules | None = None,
    cohort_counts: dict | None = None,
) -> tuple[pd.DataFrame, pd.DataFrame, pd.DataFrame, pd.DataFrame]:
    """Write Excel and return the all-family and undiagnosed variant and gene frames.

    Only the full cohort is used for diagnosis benchmarking.
    The subset is processed first, as its source frames are shared with the full report.
    """
    selected = {name: frame for name, frame in dfs.items() if undiagnosed_ids and name in undiagnosed_ids}
    if selected:
        subset, subset_stats, _, _ = (summarize_subset or summarize)(selected)
        subset_frame = _statistics_frame(subset_stats)
    else:
        subset = pd.DataFrame()
        subset_frame = pd.DataFrame(columns=["Gene"])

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
        per_gene.insert(3, "in_panel", per_gene["Gene"].isin(gene_panel))
    if selected:
        # Place each subset count immediately after its all-family counterpart.
        columns = []
        for column in per_gene.columns:
            if not column.endswith("_undiagnosed"):
                columns.append(column)
                if f"{column}_undiagnosed" in per_gene:
                    columns.append(f"{column}_undiagnosed")
        per_gene = per_gene[columns]

    if gencc is not None:
        annotate_gencc(per_gene, gencc)
    add_intersection_columns(per_gene, intersection_counts or {})
    if predictor_means is None:
        predictor_means = candidate_predictor_means(dfs.values())
    rules = gene_hit_rules if gene_hit_rules is not None else load_gene_hit_rules()
    sheets = {"Sheet1": per_gene}
    summaries = []

    def evaluate(frame: pd.DataFrame, predictors: pd.DataFrame, cohort: str, sheet: str) -> None:
        mask, matches, counts = rules.evaluate(frame, predictors, cohort)
        sheets[sheet] = _candidate_sheet(frame, mask, matches)
        if cohort_counts is not None:
            totals = {"genes_evaluated": len(frame), "candidate_genes": len(sheets[sheet]),
                      "excluded_hits": int((matches.n_matched_rules.gt(0) & ~mask).sum())}
            if phenotypes_enabled:
                totals["genes_with_hpo_test"] = int(frame["HPO_empirical_p"].count()) if len(frame) else 0
            cohort_counts[cohort] = totals
        summaries.append(counts)

    phenotypes_enabled = getattr(stats, "analysis", None) is not None
    evaluate(per_gene, predictor_means, "all", "Candidate_genes")
    if undiagnosed_ids is not None:
        # Recalculate counts, predictor means and HPO statistics on the selected
        # families. Only invariant gene annotations are shared between cohorts.
        subset_rules = subset_frame.copy()
        if undiagnosed_predictor_means is None:
            undiagnosed_predictor_means = candidate_predictor_means(selected.values())
        lookup = per_gene.set_index("Gene")
        for field in ("in_panel", *GENCC_FLAGS, *GENCC_LABELS):
            if field in lookup:
                subset_rules[field] = subset_rules["Gene"].map(lookup[field])
        for field in per_gene.columns:
            if field.endswith("_undiagnosed"):
                source = field.removesuffix("_undiagnosed")
                if source in subset_rules:
                    subset_rules[field] = subset_rules[source]
        add_intersection_columns(subset_rules, undiagnosed_intersections or {})
        evaluate(subset_rules, undiagnosed_predictor_means, "undiagnosed", "Candidate_genes_undiagnosed")
    sheets["rule_summary"] = pd.concat(summaries, ignore_index=True)
    _write_gene_workbook(output, sheets, getattr(stats, "analysis", None))
    print(f"Per-gene statistics saved to {output}")

    if undiagnosed_ids is not None:
        # concatenate_dfs preserves sheet order. Identical genotypes on two
        # sheets must not transfer undiagnosed status between families.
        flags = np.repeat(
            [family in selected for family in dfs], [len(frame) for frame in dfs.values()]
        ) if selected else False
        status = pd.Series(flags, index=variants.index, name="undiagnosed_variant", dtype=bool)
        variants = pd.concat([variants, status], axis=1, copy=False)
    return variants, per_gene, subset, subset_frame
