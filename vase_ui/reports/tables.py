"""Select and format the eight annotation tables used in both HTML report views."""

from collections.abc import Sequence

import pandas as pd

from ..genotypes import PROBAND_FIELD_PATTERN


_CORE_FREQUENCIES = ("gnomAD exomes AF", "gnomAD genomes AF", "gnomAD_AF")
_CORE_COLUMNS = (
    "qual", "filter", "Consequence", "IMPACT", "VARIANT_CLASS", *_CORE_FREQUENCIES,
)
_MAX_SCORE_COLUMNS = ("AlphaMissense_score", "ESM1b_score", "VARITY_R_score")
_SPLICE_COLUMNS = ("SpliceDistance", "MaxEntScan_alt", "MaxEntScan_diff")
_VEP_COLUMNS = (
    *_MAX_SCORE_COLUMNS, "CADD_PHRED_score", "SIFT", "PolyPhen", "CADD_PHRED", "CADD_phred",
    "CADD_raw_rankscore", "DANN_rankscore", "DANN_score", "Eigen-phred", "FATHMM_pred",
    "LRT_pred", "MetaLR_pred", "MetaSVM_pred", "MutationAssessor_pred", "MutationTaster_pred",
    "PROVEAN_pred", "Polyphen2_HVAR_pred", *_SPLICE_COLUMNS, "phyloP20way_mammalian",
    "phastCons20way_mammalian", "GERP++_RS", "Eigen-PC-raw_rankscore", "Eigen-raw_rankscore",
    "FATHMM_converted_rankscore", "GERP++_RS_rankscore", "GTEx_V6_gene", "GTEx_V6_tissue",
    "LRT_converted_rankscore", "MetaLR_rankscore", "MetaSVM_rankscore",
    "MutationAssessor_score_rankscore", "MutationTaster_converted_rankscore",
    "PROVEAN_converted_rankscore", "Polyphen2_HVAR_rankscore", "fathmm-MKL_coding_pred",
    "fathmm-MKL_coding_rankscore", "phastCons20way_mammalian_rankscore",
    "phyloP20way_mammalian_rankscore",
)
_OTHER_PREDICTOR_COLUMNS = (
    "SpliceAI", "SpliceAI_pred_DS_AG", "SpliceAI_pred_DS_AL", "SpliceAI_pred_DS_DG",
    "SpliceAI_pred_DS_DL", "pLI", "pRec", "pNull", "mis_z", "syn_z", "LoF", "LoF_filter",
    "LoF_flags", "LoF_info", "LoFtool", *_SPLICE_COLUMNS, "ada_score", "rf_score",
)
_GENE_PROTEIN_COLUMNS = (
    "gnomAD_ID", "UniProt", "STRAND", "EXON", "INTRON", "Protein Position", "cDNA_position",
    "CDS_position", "Codons", "UNIPROT_ISOFORM", "HGVSc", "HGVSp", "TREMBL", "TSL", "APPRIS",
    "HGNC_ID", "MANE ID", "Gencode Transcript ID", "Gencode Gene ID", "ENSP", "UNIPARC",
    "BIOTYPE", "CANONICAL", "CCDS", "Feature_type",
)
_FREQUENCY_COLUMNS = (
    "AF", "gnomAD exomes AF", "gnomAD genomes AF", "gnomAD exomes AFR_AF",
    "gnomAD exomes AMR_AF", "gnomAD exomes ASJ_AF", "gnomAD exomes EAS_AF",
    "gnomAD exomes FIN_AF", "gnomAD exomes NFE_AF", "gnomAD exomes MID_AF",
    "gnomAD exomes OTH_AF", "gnomAD exomes SAS_AF", "gnomAD genomes AFR_AF",
    "gnomAD genomes AMI_AF", "gnomAD genomes AMR_AF", "gnomAD genomes ASJ_AF",
    "gnomAD genomes EAS_AF", "gnomAD genomes FIN_AF", "gnomAD genomes MID_AF",
    "gnomAD genomes NFE_AF", "gnomAD genomes OTH_AF", "gnomAD genomes SAS_AF",
    "gnomAD genomes EUR_AF", "gnomAD exomes REMAINING_AF", "gnomAD genomes REMAINING_AF",
    "MAX_AF", "MAX_AF_POPS", "gnomAD_AF", "gnomAD_AFR_AF", "gnomAD_AMR_AF", "gnomAD_ASJ_AF",
    "gnomAD_EAS_AF", "gnomAD_FIN_AF", "gnomAD_NFE_AF", "gnomAD_MID_AF", "gnomAD_OTH_AF",
    "gnomAD_SAS_AF", "gnomAD_EUR_AF",
)
_CLINICAL_COLUMNS = (
    "Existing_variation", "Clinical Significance", "PUBMED", "G2P_disease", "G2P_Category",
    "G2P_Allelic_Requirement", "G2P_consequences", "G2P_organs",
)


def _select_columns(
    df: pd.DataFrame, essential_columns: Sequence[str], columns: Sequence[str]
) -> pd.DataFrame:
    """Keep available columns in report order, with the shared identifiers first."""
    return df[[col for col in (*essential_columns, *columns) if col in df.columns]]


def create_core_info_table(df: pd.DataFrame, essential_columns: Sequence[str]) -> pd.DataFrame:
    """Replace blank core frequencies in place for both the core and subsequent tables."""
    # Preserve mixed types in a gene subset with no blanks. Inferring a numeric
    # dtype unconditionally would change displayed values such as 0 to 0.0.
    for col in _CORE_FREQUENCIES:
        if col in df:
            df[col] = df[col].replace("", 0.0)
    return _select_columns(df, essential_columns, _CORE_COLUMNS).fillna("")


def create_inheritance_table(df: pd.DataFrame, essential_columns: Sequence[str]) -> pd.DataFrame:
    """Select sample display columns using the first row's raw genotype fields."""
    sample_columns = []
    if len(df.columns):
        first_row = df.iloc[0]
        for col in df.columns:
            if PROBAND_FIELD_PATTERN.match(str(first_row[col])):
                sample_columns.append(str(col).split("%", 1)[0])
    columns = ("AC", "AN", "merged_proband_columns", *sample_columns, "INHERITANCE", "ALLELE")
    return _select_columns(df, essential_columns, columns).fillna("")


def _maximum_display_score(value: object) -> object:
    """Preserve missing values and display the largest numeric score across annotations."""
    if pd.isna(value):
        return value
    parts = str(value).split("&")
    return max((float(part) for part in parts if part not in {".", ""}), default="")


def create_vep_scores_table(df: pd.DataFrame, essential_columns: Sequence[str]) -> pd.DataFrame:
    """Apply the existing HTML score reductions and CADD rounding to the source frame."""
    # HTML uses the maximum for ESM1b. The predictor plot uses the minimum.
    for col in _MAX_SCORE_COLUMNS:
        if col in df:
            df[col] = df[col].apply(_maximum_display_score)
    if "CADD_PHRED_score" in df:
        scores = df["CADD_PHRED_score"]
        numeric = pd.to_numeric(scores, errors="coerce")
        df["CADD_PHRED_score"] = numeric.round(2).where(numeric.notna(), scores)
    return _select_columns(df, essential_columns, _VEP_COLUMNS).fillna("")


def create_other_predictors_table(
    df: pd.DataFrame, essential_columns: Sequence[str]
) -> pd.DataFrame:
    """Include the splice distance and MaxEntScan fields also shown in the VEP table."""
    return _select_columns(df, essential_columns, _OTHER_PREDICTOR_COLUMNS).fillna("")


def create_gene_protein_table(df: pd.DataFrame, essential_columns: Sequence[str]) -> pd.DataFrame:
    """Select transcript and protein annotations."""
    return _select_columns(df, essential_columns, _GENE_PROTEIN_COLUMNS).fillna("")


def create_allele_freq_table(df: pd.DataFrame, essential_columns: Sequence[str]) -> pd.DataFrame:
    """Display blank strings as zero throughout the detailed frequency table."""
    return _select_columns(df, essential_columns, _FREQUENCY_COLUMNS).replace("", 0.0)


def create_clinical_table(df: pd.DataFrame, essential_columns: Sequence[str]) -> pd.DataFrame:
    """Select clinical significance and disease annotations."""
    return _select_columns(df, essential_columns, _CLINICAL_COLUMNS).fillna("")


def create_remaining_annotations_table(
    df: pd.DataFrame,
    core_table: pd.DataFrame,
    inheritance_table: pd.DataFrame,
    vep_table: pd.DataFrame,
    other_predictors_table: pd.DataFrame,
    gene_table: pd.DataFrame,
    freq_table: pd.DataFrame,
    clinical_table: pd.DataFrame,
    essential_columns: Sequence[str],
) -> pd.DataFrame:
    """Show FORMAT first, then unassigned annotations in worksheet order."""
    covered = {"chrom", "pos", "ref", "alts", "merged2", "FORMAT"}
    for table in (
        core_table, inheritance_table, vep_table, other_predictors_table,
        gene_table, freq_table, clinical_table,
    ):
        covered.update(table.columns)
    remaining = ["FORMAT", *(col for col in df.columns if col not in covered)]
    return _select_columns(df, essential_columns, remaining).fillna("")


def create_annotation_tables(
    df: pd.DataFrame, essential_columns: Sequence[str]
) -> tuple[pd.DataFrame, ...]:
    """Build the eight report tables in rendering order, retaining in-place formatting."""
    tables = (
        create_core_info_table(df, essential_columns),
        create_inheritance_table(df, essential_columns),
        create_vep_scores_table(df, essential_columns),
        create_other_predictors_table(df, essential_columns),
        create_gene_protein_table(df, essential_columns),
        create_allele_freq_table(df, essential_columns),
        create_clinical_table(df, essential_columns),
    )
    remaining = create_remaining_annotations_table(df, *tables, essential_columns)
    return (*tables, remaining)
