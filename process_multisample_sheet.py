import warnings
import pandas as pd
import json
from collections import defaultdict
from pathlib import Path
import argparse
import subprocess
import numpy as np 
import re
import requests
import sys
import ast
import os
import html
import tempfile
from urllib.parse import quote, quote_plus
warnings.simplefilter(action='ignore', category=FutureWarning)
warnings.simplefilter(action='ignore', category=pd.errors.SettingWithCopyWarning)

PROBAND_FIELD_PATTERN = re.compile(r'^(?:\d+/\d+|\.\/\.|None/None):.*')
MAX_HTML_FILE_SIZE_BYTES = 20_000_000


# Load required data files
data_dir = Path(__file__).resolve().parent / "data"

x_genes = ast.literal_eval((data_dir / "x_genes.txt").read_text())
uniprot_db_dict = None
gene_dict = None

''' This part is for helper functions '''

def load_and_process_vase_report(file_path):
    """Load TSV file and return DataFrame"""
    try:
        dfs = pd.read_excel(file_path, sheet_name=None)
        print(f"Loaded {len(dfs)} families from {file_path}")
        return dfs
    except Exception as e:
        print(f"Error loading file: {e}")
        return None

def which_strand(strand):
    if strand == 1:
        return '1 (F)'
    elif strand == -1:
        return '-1 (R)'

def any_score_above_threshold(score_str, threshold, direction):
    if pd.isna(score_str):
        return False
    scores = [float(s) for s in str(score_str).split('&') if s.strip() != '.' and s.strip() != '']
    if direction == "above":
        return any(score > threshold for score in scores)
    elif direction == "below":
        return any(score < threshold for score in scores)
    return False

def is_missing_or_empty(value):
    return pd.isna(value) or value == '' or str(value).strip() == ''

def any_score_above_threshold_or_missing(score_str, threshold, direction="below"):
    # If missing/empty, consider it as passing (absent from gnomAD)
    if is_missing_or_empty(score_str):
        return True
    
    try:
        scores = [float(s.strip()) for s in str(score_str).split('&') if s.strip()]
        if not scores:  # Empty after splitting/cleaning
            return True
            
        if direction == "above":
            return any(score > threshold for score in scores)
        elif direction == "below":
            return any(score < threshold for score in scores)
    except (ValueError, TypeError):
        return True  # Treat parsing errors as missing/absent
    
    return False

def uniprot_from_gene_name(gene_name):
    """
    Query UniProt for a given gene name and return the first UniProt ID
    """
    url = "https://rest.uniprot.org/uniprotkb/search"
    params = {
        "query": f"reviewed:true AND organism_id:9606 AND gene:{gene_name}",
        "format": "tsv"
    }
    headers = {
        "Accept": "text/plain; format=tsv"
    }
    
    try:
        response = requests.get(url, params=params, headers=headers)
        response.raise_for_status()
        
        lines = response.text.strip().split('\n')
        if len(lines) >= 2:  # Header + at least one data row
            # Split by tab and get first column (UniProt ID)
            uniprot_id = lines[1].split('\t')[0]
            return uniprot_id
        else:
            return ''
            
    except requests.RequestException as e:
        print(f"Error querying UniProt for {gene_name}: {e}", file=sys.stderr)
        return ''

def get_uniprot_from_gene_df(gene_df, gene_symbol):
    try:
        uniprot = gene_df['SWISSPROT'].iloc[0].split(".")[0]
        if uniprot and (uniprot[0] == 'P' or uniprot[0] == 'Q' or uniprot[0] == 'O' or uniprot[0] == 'A'): # check if its a likely canonical uniprot
            return uniprot
    except Exception:
        pass
    try:
        uniprot = gene_df['TREMBL'].iloc[0].split(".")[0]
        if uniprot and (uniprot[0] == 'P' or uniprot[0] == 'Q' or uniprot[0] == 'O' or uniprot[0] == 'A'): # check if its a likely canonical uniprot
            return uniprot
    except Exception as e:
        pass
    try:
        uniprot = uniprot_from_gene_name(gene_symbol)
        if uniprot:
            return uniprot
    except Exception as e:
        print(f"error getting uniprot for {gene_symbol}, no GO enrichment data available")
        return ''
    
def is_valid_integer(value):
    try:
        int(value)
        return True
    except (ValueError, TypeError):
        return False

def fetch_uniprot_info(uniprot_id):
    url = f"https://rest.uniprot.org/uniprotkb/{uniprot_id}.json"
    try:
        response = requests.get(url)
        response.raise_for_status()
        data = response.json()
        gene_name = data['proteinDescription']['recommendedName']['fullName']['value'] if 'recommendedName' in data['proteinDescription'] else ''
        gene_length = data['sequence']['length'] if 'sequence' in data else pd.NA
        return gene_name, gene_length
    except requests.RequestException as e:
        print(f"Error fetching UniProt info: {e}", file=sys.stderr)
        return '', 0

def get_go_enrichments(uniprot):
    global go_enrichments_df
    mask = go_enrichments_df['Key'] == uniprot
    try:
        f_enrichment = go_enrichments_df[mask]["F_enrichment_norm"].iloc[0]
        p_enrichment = go_enrichments_df[mask]["P_enrichment_norm"].iloc[0]
        c_enrichment = go_enrichments_df[mask]["C_enrichment_norm"].iloc[0]
        return f_enrichment, p_enrichment, c_enrichment, None
    except Exception as e:
        return '', '', '', uniprot

def calculate_gene_proband_stats(gene_df, proband_ids, male_probands, is_x_linked):
    n_hom_probands = 0
    n_het_probands = 0
    n_comp_het_probands = 0
    n_x_linked_hemizygotes = 0
    probands_with_variants = set()

    for merged_proband_fields in gene_df['merged2']:
        inheritance_dict = ast.literal_eval(merged_proband_fields)
        for key, value in inheritance_dict.items():
            if key not in proband_ids:
                continue

            genotype = value.split(':')[0]
            if genotype == '1/1':
                n_hom_probands += 1
            elif genotype == '0/1':
                n_het_probands += 1

            if key in probands_with_variants:
                n_comp_het_probands += 1
            else:
                probands_with_variants.add(key)

            if is_x_linked and key in male_probands and genotype == '1/1':
                n_x_linked_hemizygotes += 1

    return (
        n_hom_probands,
        n_het_probands,
        n_comp_het_probands,
        n_x_linked_hemizygotes,
    )


def get_report_samples_by_family(dfs, ped_file_df):
    ped_sample_ids = set(ped_file_df['individual_id'].astype(str))
    report_samples_by_family = {}
    for family_id, df in dfs.items():
        report_samples_by_family[str(family_id)] = {
            str(column).split('%', 1)[0]
            for column in df.columns
            if str(column).split('%', 1)[0] in ped_sample_ids
        }
    return report_samples_by_family


def parse_path_list(value, argument_name):
    paths = [path.strip() for path in value.split(',')]
    if not paths or any(not path for path in paths):
        raise ValueError(f"{argument_name} must be a comma-separated list of non-empty paths")
    return paths


def build_output_names(input_files, output_directory=None):
    output_directory = Path(output_directory) if output_directory else Path(".")
    output_names = [
        str(output_directory / Path(input_file).stem)
        for input_file in input_files
    ]

    if len(output_names) != len(set(output_names)):
        raise ValueError("Input files produce duplicate output names; ensure their filenames have distinct stems")
    return output_names


def normalize_variant_component(value):
    if isinstance(value, (int, float, np.integer, np.floating)) and float(value).is_integer():
        return str(int(value))
    return str(value)


def get_gene_variant_sets(dfs):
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


def get_intersection_counts(current_variants, comparison_variants):
    return {
        filename: {
            gene: len(variants & comparison_variants.get(gene, set()))
            for gene, variants in current_variants.items()
        }
        for filename, comparison_variants in comparison_variants.items()
    }


def add_intersection_columns(per_gene_df, intersection_counts):
    for filename, counts_by_gene in intersection_counts.items():
        per_gene_df[f"n_isec_{filename}"] = (
            per_gene_df['Gene'].map(counts_by_gene).fillna(0).astype(int)
        )
    return per_gene_df


def calculate_cohort_stats(ped_file_df, report_samples_by_family, variant_df):
    proband_rows = ped_file_df[pd.to_numeric(ped_file_df['affected'], errors='coerce') == 2]
    proband_ids = set(proband_rows['individual_id'].astype(str))
    male_proband_ids = set(
        proband_rows.loc[pd.to_numeric(proband_rows['sex'], errors='coerce') == 1, 'individual_id'].astype(str)
    )

    n_trios = 0
    n_doublets = 0
    n_singletons = 0
    proband_parents = {}
    for _, proband in proband_rows.iterrows():
        family_samples = report_samples_by_family.get(str(proband['family_id']), set())
        has_father = (
            not pd.isna(proband['father_id'])
            and str(proband['father_id']).strip() not in {'', '0', '.', 'nan', 'None'}
            and str(proband['father_id']) in family_samples
        )
        has_mother = (
            not pd.isna(proband['mother_id'])
            and str(proband['mother_id']).strip() not in {'', '0', '.', 'nan', 'None'}
            and str(proband['mother_id']) in family_samples
        )
        proband_parents[str(proband['individual_id'])] = (
            str(proband['father_id']) if has_father else None,
            str(proband['mother_id']) if has_mother else None,
        )
        if has_father and has_mother:
            n_trios += 1
        elif has_father or has_mother:
            n_doublets += 1
        else:
            n_singletons += 1

    variant_probands = defaultdict(set)
    variant_class_probands = {
        'homozygous': defaultdict(set),
        'heterozygous': defaultdict(set),
        'hemizygous': defaultdict(set),
    }
    gene_variant_probands = defaultdict(set)
    compound_het_variants = defaultdict(set)
    denovo_variant_probands = defaultdict(set)

    if not variant_df.empty and {'chrom', 'pos', 'ref', 'alts', 'Gene', 'merged2'} <= set(variant_df.columns):
        for _, variant in variant_df.iterrows():
            gene = str(variant['Gene'])
            if pd.isna(variant['Gene']) or gene == '':
                continue
            variant_id = tuple(variant[column] for column in ('chrom', 'pos', 'ref', 'alts'))
            if any(pd.isna(value) for value in variant_id):
                continue

            inheritance_dict = variant['merged2']
            if not isinstance(inheritance_dict, dict):
                inheritance_dict = ast.literal_eval(inheritance_dict)

            for sample_id, raw_call in inheritance_dict.items():
                sample_id = str(sample_id)
                if sample_id not in proband_ids:
                    continue
                genotype = str(raw_call).split(':', 1)[0]
                alleles = re.split(r'[/|]', genotype)
                if not alleles or any(allele in {'', '.'} for allele in alleles):
                    continue
                alternate_alleles = [allele for allele in alleles if allele != '0']
                if not alternate_alleles:
                    continue

                variant_probands[variant_id].add(sample_id)
                gene_variant_probands[(gene, variant_id)].add(sample_id)

                parent_ids = proband_parents.get(sample_id, (None, None))
                if all(parent_id is not None for parent_id in parent_ids):
                    for parent_id in parent_ids:
                        raw_parent_call = inheritance_dict.get(parent_id)
                        if raw_parent_call is None:
                            break
                        parent_genotype = str(raw_parent_call).split(':', 1)[0]
                        parent_alleles = re.split(r'[/|]', parent_genotype)
                        if (
                            not parent_alleles
                            or any(allele in {'', '.'} for allele in parent_alleles)
                            or any(allele != '0' for allele in parent_alleles)
                        ):
                            break
                    else:
                        denovo_variant_probands[variant_id].add(sample_id)

                is_homozygous = len(alleles) == 2 and len(set(alleles)) == 1
                is_heterozygous = len(alleles) == 2 and len(set(alleles)) > 1
                is_hemizygous = (
                    sample_id in male_proband_ids
                    and gene in x_genes
                    and (len(alleles) == 1 or is_homozygous)
                )
                if is_homozygous:
                    variant_class_probands['homozygous'][variant_id].add(sample_id)
                if is_heterozygous:
                    variant_class_probands['heterozygous'][variant_id].add(sample_id)
                    compound_het_variants[(gene, sample_id)].add(variant_id)
                if is_hemizygous:
                    variant_class_probands['hemizygous'][variant_id].add(sample_id)

    def variant_count_and_scaled_count(carriers_by_variant):
        return len(carriers_by_variant), sum(len(carriers) for carriers in carriers_by_variant.values())

    n_unique_homozygous, n_scaled_homozygous = variant_count_and_scaled_count(
        variant_class_probands['homozygous']
    )
    n_unique_heterozygous, n_scaled_heterozygous = variant_count_and_scaled_count(
        variant_class_probands['heterozygous']
    )
    n_unique_hemizygous, n_scaled_hemizygous = variant_count_and_scaled_count(
        variant_class_probands['hemizygous']
    )
    recurrent_variants = {
        variant_id: carriers
        for variant_id, carriers in variant_probands.items()
        if len(carriers) > 1
    }
    n_recurrent_genes = len({
        gene
        for (gene, _), carriers in gene_variant_probands.items()
        if len(carriers) > 1
    })
    n_compound_het_probands = len({
        sample_id
        for (_, sample_id), variants in compound_het_variants.items()
        if len(variants) > 1
    })
    n_unique_genes = (
        len(set(variant_df['Gene'].dropna().astype(str)) - {''})
        if 'Gene' in variant_df.columns else 0
    )
    n_unique_variants, n_scaled_variants = variant_count_and_scaled_count(variant_probands)
    n_unique_denovo_variants, n_scaled_denovo_variants = variant_count_and_scaled_count(
        denovo_variant_probands
    )

    return [
        ('Number of probands', len(proband_ids)),
        ('Number of trios', n_trios),
        ('Number of doublets', n_doublets),
        ('Number of singletons', n_singletons),
        ('Number of unique genes', n_unique_genes),
        ('Number of unique variants', n_unique_variants),
        ('Number of variants scaled by probands', n_scaled_variants),
        ('Number of unique de novo variants', n_unique_denovo_variants),
        ('Number of de novo variants scaled by probands', n_scaled_denovo_variants),
        ('Number of unique homozygous variants', n_unique_homozygous),
        ('Number of homozygous variants scaled by how many probands they are found in', n_scaled_homozygous),
        ('Number of unique heterozygous variants', n_unique_heterozygous),
        ('Number of heterozygous variants scaled by probands', n_scaled_heterozygous),
        ('Number of unique hemizygous variants', n_unique_hemizygous),
        ('Number of hemizygous variants scaled by probands', n_scaled_hemizygous),
        ('Number of unique recurrent variants', len(recurrent_variants)),
        ('Number of recurrent variants scaled by number of probands', sum(
            len(carriers) for carriers in recurrent_variants.values()
        )),
        ('Number of genes with recurrent variants', n_recurrent_genes),
        ('Number of compound heterozygous probands', n_compound_het_probands),
    ]


def write_cohort_stats(ped_file_df, report_samples_by_family, variant_df, output_path):
    stats = calculate_cohort_stats(ped_file_df, report_samples_by_family, variant_df)
    pd.DataFrame(stats, columns=['Statistic', 'Count']).to_csv(output_path, sep='\t', index=False)


'''This part is for dataframe processing'''

def create_core_info_table(df, essential_columns):
    """Create core variant evaluation table"""
    core_cols = essential_columns + ['qual', 'filter',  'Consequence', 'IMPACT', 'VARIANT_CLASS', 'gnomAD exomes AF', 'gnomAD genomes AF', 'gnomAD_AF']

    available_columns = [col for col in core_cols if col in df.columns]
    for i in ["gnomAD exomes AF", "gnomAD genomes AF", "gnomAD_AF"]:
        try:
            df[i] = df[i].replace("", 0.0)
        except KeyError:
            continue # Ignore if column not present
    return df[available_columns].fillna('')

def create_inheritance_table(df, essential_columns):
    """Create inheritance and genotype table"""
    proband_columns = []

    for col in df.columns:
        if PROBAND_FIELD_PATTERN.match(str(df.iloc[0][col])):
            col_interpretable = str(col).split('%')[0]
            proband_columns.append(col_interpretable)
 
    inheritance_columns = essential_columns + ['AC', 'AN', 'merged_proband_columns'] + proband_columns + ['INHERITANCE', 'ALLELE']

    available_columns = [col for col in inheritance_columns if col in df.columns]

    return df[available_columns].fillna('')

def create_vep_scores_table(df, essential_columns):
    """Create VEP and prediction scores table"""
    vep_cols = essential_columns + ['AlphaMissense_score', 'ESM1b_score', 'VARITY_R_score', 'CADD_PHRED_score', 'SIFT', 'PolyPhen', 'CADD_PHRED', 'CADD_phred', 'CADD_raw_rankscore', 'DANN_rankscore', 'DANN_score', 'Eigen-phred', 'FATHMM_pred', 'LRT_pred', 'MetaLR_pred', 'MetaSVM_pred', 'MutationAssessor_pred', 'MutationTaster_pred', 'PROVEAN_pred', 'Polyphen2_HVAR_pred', 'SpliceDistance', 'MaxEntScan_alt', 'MaxEntScan_diff', 'phyloP20way_mammalian', 'phastCons20way_mammalian', 'GERP++_RS', 'Eigen-PC-raw_rankscore', 'Eigen-raw_rankscore', 'FATHMM_converted_rankscore', 'GERP++_RS_rankscore', 'GTEx_V6_gene', 'GTEx_V6_tissue', 'LRT_converted_rankscore', 'MetaLR_rankscore', 'MetaSVM_rankscore', 'MutationAssessor_score_rankscore', 'MutationTaster_converted_rankscore', 'PROVEAN_converted_rankscore', 'Polyphen2_HVAR_rankscore', 'fathmm-MKL_coding_pred', 'fathmm-MKL_coding_rankscore', 'phastCons20way_mammalian_rankscore', 'phyloP20way_mammalian_rankscore']
    available_columns = [col for col in vep_cols if col in df.columns]

    score_columns = ['AlphaMissense_score', 'ESM1b_score', 'VARITY_R_score']

    for col in score_columns:
        def process_entry(x):
            if pd.isnull(x) or pd.isna(x):
                return x  # Keep NaN as-is

            parts = str(x).split('&')
            # Filter out '.' and empty strings
            valid_numbers = [float(p) for p in parts if p not in {'.', ''}]

            if valid_numbers:
                return max(valid_numbers)
            elif '&' in str(x):
                return ''  # All values were '.' or ''
            elif str(x).strip() == '.':
                return ''  # Single '.' becomes empty string
            else:
                try:
                    return float(x)  # Try convert to float for non-& single numeric values
                except ValueError:
                    return x  # Leave as-is if not a float
        try:
            df.loc[:, col] = df[col].apply(process_entry)
        except KeyError:
            continue
    if 'CADD_PHRED_score' in df:
        scores = df['CADD_PHRED_score']
        numeric = pd.to_numeric(scores, errors='coerce')
        df['CADD_PHRED_score'] = numeric.round(2).where(numeric.notna(), scores)

    return df[available_columns].fillna('')

def create_other_predictors_table(df, essential_columns):
    """Create prediction scores table"""
    vep_cols = essential_columns + ['SpliceAI', 'SpliceAI_pred_DS_AG', 'SpliceAI_pred_DS_AL', 'SpliceAI_pred_DS_DG', 'SpliceAI_pred_DS_DL', 'pLI', 'pRec', 'pNull', 'mis_z', 'syn_z', 'LoF', 'LoF_filter', 'LoF_flags', 'LoF_info', 'LoFtool', 'SpliceDistance', 'MaxEntScan_alt', 'MaxEntScan_diff', 'ada_score', 'rf_score']
    available_columns = [col for col in vep_cols if col in df.columns]
    return df[available_columns].fillna('')

def create_gene_protein_table(df, essential_columns):
    """Create gene and protein annotation table"""
    gene_columns = essential_columns + ['gnomAD_ID', 'UniProt', 'STRAND', 'EXON', 'INTRON', 'Protein Position', 'cDNA_position', 'CDS_position', 'Codons', 'UNIPROT_ISOFORM', 'HGVSc', 'HGVSp', 'TREMBL', 'TSL', 'APPRIS', 'HGNC_ID', 'MANE ID', 'Gencode Transcript ID', 'Gencode Gene ID', 'ENSP', 'UNIPARC', 'BIOTYPE', 'CANONICAL', 'CCDS']
    gene_columns += ['Feature_type']

    available_columns = [col for col in gene_columns if col in df.columns]
    return df[available_columns].fillna('')

def create_allele_freq_table(df, essential_columns):
    """Create detailed allele frequency table"""
    freq_cols = essential_columns + ['AF', 'gnomAD exomes AF', 'gnomAD genomes AF', 'gnomAD exomes AFR_AF', 
                                     'gnomAD exomes AMR_AF', 'gnomAD exomes ASJ_AF', 'gnomAD exomes EAS_AF', 
                                     'gnomAD exomes FIN_AF', 'gnomAD exomes NFE_AF', 'gnomAD exomes MID_AF', 
                                     'gnomAD exomes OTH_AF', 'gnomAD exomes SAS_AF', 'gnomAD genomes AFR_AF', 
                                     'gnomAD genomes AMI_AF', 'gnomAD genomes AMR_AF', 'gnomAD genomes ASJ_AF', 
                                     'gnomAD genomes EAS_AF', 'gnomAD genomes FIN_AF', 'gnomAD genomes MID_AF', 
                                     'gnomAD genomes NFE_AF', 'gnomAD genomes OTH_AF', 'gnomAD genomes SAS_AF', 
                                     'gnomAD genomes EUR_AF', 'gnomAD exomes REMAINING_AF', 
                                     'gnomAD genomes REMAINING_AF', 'MAX_AF', 'MAX_AF_POPS', 'gnomAD_AF', 'gnomAD_AFR_AF',
                                     'gnomAD_AMR_AF', 'gnomAD_ASJ_AF', 'gnomAD_EAS_AF', 'gnomAD_FIN_AF',
                                     'gnomAD_NFE_AF', 'gnomAD_MID_AF', 'gnomAD_OTH_AF', 'gnomAD_SAS_AF',
                                     'gnomAD_EUR_AF']
    available_columns = [col for col in freq_cols if col in df.columns]
    return df[available_columns].replace("", 0.0)

def create_clinical_table(df, essential_columns):
    """Create clinical significance table"""
    clinical_columns = essential_columns + ['Existing_variation', 'Clinical Significance', 'PUBMED', 'G2P_disease', 'G2P_Category', 'G2P_Allelic_Requirement', 'G2P_consequences', 'G2P_organs']
    available_columns = [col for col in clinical_columns if col in df.columns]
    return df[available_columns].fillna('')

def create_remaining_annotations_table(df, core_table, inheritance_table, vep_table, other_predictors_table, gene_table, freq_table, clinical_table, essential_columns):
    """Create table with all remaining annotations"""
    # Get all columns not covered in other tables
    covered_columns = set()
    
    core_cols = core_table.columns.tolist()
    inheritance_cols = inheritance_table.columns.tolist()
    vep_cols = vep_table.columns.tolist()
    gene_cols = gene_table.columns.tolist()
    freq_cols = freq_table.columns.tolist()
    clinical_cols = clinical_table.columns.tolist()
    other_predictors_cols = other_predictors_table.columns.tolist()

    covered_columns.update(core_cols + inheritance_cols + vep_cols + gene_cols + freq_cols + clinical_cols + other_predictors_cols + ['chrom', 'pos', 'ref', 'alts', 'merged2', 'FORMAT']) 

    # Keep basic location info and add remaining columns
    remaining_columns = essential_columns.copy() + ['FORMAT']
    remaining_columns.extend([col for col in df.columns if col not in covered_columns])
    
    available_columns = [col for col in remaining_columns if col in df.columns]
    df = df[available_columns].fillna('')
    return df

def concatenate_dfs(dfs):
    global uniprot_db_dict, gene_dict
    if uniprot_db_dict is None:
        uniprot_db_dict = ast.literal_eval((data_dir / "hs_uniprot.json").read_text())
    if gene_dict is None:
        gene_dict = ast.literal_eval((data_dir / "hs_gene_to_uniprot.json").read_text())
    family_dfs = []
    for sheet_name, df in dfs.items(): # merge proband fields to get same dimensions and concatenate df
        if df.empty:
            continue
        #merge the proband fields
        # Formatting already paired each sample with its %raw genotype column.
        # A first-row genotype may be phased, haploid or missing.
        raw_columns = [col for col in df if str(col).endswith('%raw') and col[:-4] in df]
        interpretable_columns = [col[:-4] for col in raw_columns]

        ### What this block does is merge all proband fields into two columns, merged2 which contains raw PROBAND fields and merged_proband_columns which is the display output
        column_positions = {column: index for index, column in enumerate(df.columns)}
        proband_field_positions = [
            (
                col,
                column_positions[f"{col}%raw"],
                column_positions[col],
            )
            for col in interpretable_columns
        ]
        raw_merge = []
        interpretable_merge = []
        for row in df.itertuples(index=False, name=None):
            merged_proband_fields = {}
            merged_proband_interpretable = {}
            for col, raw_position, interpretable_position in proband_field_positions:
                merged_proband_fields[col] = row[raw_position]
                bold_col = f"<b>{col}</b>"
                merged_proband_interpretable[bold_col] = row[interpretable_position]
            raw_merge.append(str(merged_proband_fields))
            interpretable_merge.append(str(merged_proband_interpretable).replace("{", "").replace("}", "").replace(",", "").replace("'", ""))

        # Add the merged proband dictionary as a new column
        df['merged_proband_columns'] = interpretable_merge
        df['merged2'] = raw_merge # the reason theres two here is because I want a nice display one and one as a dict to use for ast literal eval
        # drop the original proband columns
        df = df.drop(columns=raw_columns, errors='ignore')   
        df = df.drop(columns=interpretable_columns, errors='ignore')
        family_dfs.append(df)

    if family_dfs:
        concatenated_df = pd.concat(family_dfs, ignore_index=True)
    else:
        concatenated_df = pd.DataFrame(columns=['Gene'])

    per_gene_stats = {}
    genes_covered = concatenated_df['Gene'].unique()
    no_go_scores = []

    genes_covered = genes_covered.tolist()
    if "" in genes_covered:
        genes_covered.remove("")

    proband_ids = set(probands_list)
    male_probands = set(male_probands_list)
    for i, gene_df in concatenated_df.groupby('Gene', sort=False, dropna=False):
        if pd.isna(i) or i == "":
            continue
        uniprot = gene_dict[i] if i in gene_dict else get_uniprot_from_gene_df(gene_df, i)
        gene_name = uniprot_db_dict[uniprot]['gene_name'] if uniprot in uniprot_db_dict else '' # This just gets the full name e.g. Proteinase K instead of PRTK
        gene_length = uniprot_db_dict[uniprot]['length'] if uniprot in uniprot_db_dict else 0
        if "go_enrichments_df" in globals():
            f_enrichment, p_enrichment, c_enrichment, uniprot_id_out = get_go_enrichments(uniprot)
            mean_go_enrichment = (f_enrichment + p_enrichment + c_enrichment) / 3 if (f_enrichment and p_enrichment and c_enrichment) else 0
        else:
            f_enrichment, p_enrichment, c_enrichment, mean_go_enrichment = 'N/A', 'N/A', 'N/A', 'N/A'
        if "uniprot_id_out" in locals() and uniprot_id_out is not None:
            no_go_scores.append(uniprot_id_out)

        # calculate the relevant statistics for the gene
        total_n_variants = gene_df.shape[0]
        columns_to_check = ['chrom', 'pos', 'ref', 'alts']
        n_recurrent = int(gene_df.groupby(columns_to_check).size().gt(1).sum())
        (
            n_hom_probands,
            n_het_probands,
            n_comp_het_probands,
            n_x_linked_hemizygotes,
        ) = calculate_gene_proband_stats(
            gene_df, proband_ids, male_probands, i in x_genes
        )

        # store the statistics in the per_gene_stats dictionary
        per_gene_stats[i] = {
            'uniprot': uniprot,
            'full_name': gene_name,
            'gene_length': gene_length,
            'total_n_variants': total_n_variants,
            'n_recurrent': n_recurrent,
            'n_chrX_hemizygotes': n_x_linked_hemizygotes,
            'n_hom_probands': n_hom_probands,
            'n_het_probands': n_het_probands,
            'n_comp_het_probands': n_comp_het_probands,
            'f_enrichment': f_enrichment,
            'p_enrichment': p_enrichment,
            'c_enrichment': c_enrichment,
            'mean_go_enrichment': mean_go_enrichment,
        }

    no_go_scores = str(no_go_scores).replace("'", "").replace("[", "").replace("]", "")

    return concatenated_df, per_gene_stats, len(genes_covered), no_go_scores

def generate_per_gene_df(dfs, undiagnosed_ids, output, intersection_counts=None):
    intersection_counts = intersection_counts or {}
    undiagnosed_dfs = {sheet_name: df for sheet_name, df in dfs.items() if sheet_name in undiagnosed_ids}
    if len(undiagnosed_dfs) == 0: # Alt processing for when submitted without undiagnosed family ids variable
        concatenated_undiagnosed_df = pd.DataFrame()
        undiagnosed_per_gene_df = pd.DataFrame()
        concatenated_df, per_gene_stats, len_genes_covered, no_go_scores = concatenate_dfs(dfs)
        print(f"Processed {len_genes_covered} genes with variants in input spreadsheet.")
        if len(no_go_scores) > 0:
            print(f"GO enrichment data was not available for the following genes since uniprot IDs were not found in the GO enrichment dataframe: \n{no_go_scores}")

        per_gene_df = pd.DataFrame.from_dict(per_gene_stats, orient='index')
        per_gene_df.index.name = 'Gene'
        per_gene_df.reset_index(inplace=True)
        per_gene_df = per_gene_df.sort_values(by='Gene', ascending=True)
        per_gene_df = add_intersection_columns(per_gene_df, intersection_counts)
        per_gene_df.replace(to_replace=r'^\s*$', value=0, regex=True, inplace=True)
        per_gene_df.fillna(0, inplace=True)
        per_gene_df.to_excel(output, index=False)
        print(f"Per-gene statistics saved to {output}")

        return concatenated_df, per_gene_df, concatenated_undiagnosed_df, undiagnosed_per_gene_df

    else: #Main processing for when undiagnosed family ids variable is provided
        concatenated_undiagnosed_df, undiagnosed_per_gene_stats, _, _ = concatenate_dfs(undiagnosed_dfs)
        undiagnosed_per_gene_df = pd.DataFrame.from_dict(undiagnosed_per_gene_stats, orient='index')
        undiagnosed_per_gene_df.index.name = 'Gene'
        undiagnosed_per_gene_df.reset_index(inplace=True)
        undiagnosed_per_gene_df = undiagnosed_per_gene_df.sort_values(by='Gene', ascending=True)

        concatenated_df, per_gene_stats, len_genes_covered, no_go_scores = concatenate_dfs(dfs)

        print(f"Processed {len_genes_covered} genes with variants in input spreadsheet.")
        if len(no_go_scores) > 0:
            print(f"GO enrichment data was not available for the following genes since uniprot IDs were not found in the GO enrichment dataframe: \n{no_go_scores}")

        for key, value in undiagnosed_per_gene_stats.items():
            for stat_key, stat_value in value.items():
                if stat_key not in ["uniprot", "f_enrichment", "p_enrichment", "c_enrichment", 'gene_length', 'full_name', 'mean_go_enrichment']:  # Skip per-gene stats that are indifferent to diagnosis status
                    per_gene_stats[key][stat_key + "_undiagnosed"] = stat_value

        per_gene_df = pd.DataFrame.from_dict(per_gene_stats, orient='index')
        per_gene_df.index.name = 'Gene'
        per_gene_df.reset_index(inplace=True)
        per_gene_df = per_gene_df.sort_values(by='Gene', ascending=True)

        # resort columns for ease of interpretation
        cols = per_gene_df.columns.tolist()
        undiagnosed_cols = [col for col in cols if col.endswith('_undiagnosed')]
        regular_cols = [col for col in cols if not col.endswith('_undiagnosed')]
        reordered_cols = []
        for col in regular_cols:
            reordered_cols.append(col)
            undiag_col = f"{col}_undiagnosed"
            if undiag_col in undiagnosed_cols:
                reordered_cols.append(undiag_col)
        per_gene_df = per_gene_df[reordered_cols]
        per_gene_df = add_intersection_columns(per_gene_df, intersection_counts)
        per_gene_df.replace(to_replace=r'^\s*$', value=0, regex=True, inplace=True)
        per_gene_df.fillna(0, inplace=True)
        per_gene_df.to_excel(output, index=False)
        print(f"Per-gene statistics saved to {output}")

        # Add a column for whether a variant is undiagnosed, where a row with the same chrom, pos, ref, alts, and merged_proband_columns can be found in undiagnosed_df
        merge_columns = ['chrom', 'pos', 'ref', 'alts', 'merged_proband_columns']
        temp = concatenated_df[merge_columns].merge(
            concatenated_undiagnosed_df[merge_columns].drop_duplicates(),
            on=merge_columns,
            how='left',
            indicator=True
        )
        concatenated_df['undiagnosed_variant'] = temp['_merge'] == 'both'


        return concatenated_df, per_gene_df, concatenated_undiagnosed_df, undiagnosed_per_gene_df

def make_hgvs_id(row, proband_ids=None, proband_columns=None):
    alt_alleles = str(row['alts']).split(',')
    format_fields = str(row.get('FORMAT', '')).split(':')
    try:
        gt_index = format_fields.index('GT')
    except ValueError:
        gt_index = None

    if proband_ids is None:
        proband_ids = set(globals().get('probands_list', []))
    if proband_columns is None:
        proband_columns = row.index
    causative_alt_indexes = set()
    if gt_index is not None:
        for column in proband_columns:
            column_name = str(column)
            if column_name.endswith('%raw'):
                sample_id = column_name[:-4]
            elif column_name in proband_ids:
                sample_id = column_name
            else:
                continue
            if sample_id not in proband_ids:
                continue

            sample_fields = str(row[column]).split(':')
            if gt_index >= len(sample_fields):
                continue
            genotype = sample_fields[gt_index]
            for allele_index in re.split(r'[/|]', genotype):
                if allele_index.isdigit() and int(allele_index) > 0:
                    alt_index = int(allele_index) - 1
                    if alt_index < len(alt_alleles):
                        causative_alt_indexes.add(alt_index)

    if causative_alt_indexes:
        selected_alts = [
            alt_alleles[index] for index in sorted(causative_alt_indexes)
        ]
    else:
        selected_alts = alt_alleles
    gnomad_id = (
        f"{row['chrom']}-{row['pos']}-{row['ref']}-{','.join(selected_alts)}"
    )
    if row["HGVSc"] != "" and pd.notna(row["HGVSc"]): # If theres already an HGVS ID use that if not try and calculate
        hgvs_c = row["HGVSc"].split(":")[1]
        if row["HGVSp"] != "" and pd.notna(row["HGVSp"]):
            protein_change = row["HGVSp"].split(":")[1]
        else:
            protein_change = "."
        row["HGVS coding"] = hgvs_c
        row["HGVS protein"] = protein_change
        row["gnomAD_ID"] = gnomad_id
        return row
    wt_codon = row["Codons"].split("/")[0] if pd.notna(row["Codons"]) else row["ref"]
    wt_codon = ''.join(c for c in wt_codon if c.isupper())
    mut_codon = row["Codons"].split("/")[1] if pd.notna(row["Codons"]) else row["alts"]
    mut_codon = ''.join(c for c in mut_codon if c.isupper())
    cds_pos = str(row["CDS_position"]).replace("-", "_").replace(".0", "") if pd.notna(row["CDS_position"]) else "?"

    if wt_codon != "" and mut_codon != "":
        hgvs_c = f"c.{cds_pos}{wt_codon}>{mut_codon}"
    if wt_codon == "" and mut_codon != "":
        hgvs_c = f"c.{cds_pos}ins{mut_codon}"
    if wt_codon != "" and mut_codon == "":
        hgvs_c = f"c.{cds_pos}del{wt_codon}"
            # Safely split 'Amino_acids' and construct 'Protein change'
    if 'Amino_acids' in row.index and 'Protein_position' in row.index:
        try:
            aa_split = row['Amino_acids'].split('/')
            prot_pos = str(row['Protein_position']).split('.')[0]
            if len(aa_split) != 2: # Catch synonymous variants:
                protein_change = "p." + aa_split[0] + prot_pos + "="
            else:
                protein_change = "p." + aa_split[0] + prot_pos + aa_split[1]
        except AttributeError: # This is to catch when theres no protein change info, catches NANs in either field
            if "?" in str(row['Protein_position']):
                protein_change = str(row['Protein_position'])
            else:
                protein_change = "."
    row["HGVS coding"] = hgvs_c
    row["HGVS protein"] = protein_change
    row["gnomAD_ID"] = gnomad_id
    return row

def format_spliceai(row):
    try:
        # Only process SpliceAI if the column exists
        if "SpliceAI" not in row or pd.isna(row["SpliceAI"]) or row["SpliceAI"] == '':
            return row
        if "|" in str(row["SpliceAI"]):
            out_str  = ""
            _, _, DS_AG, DS_AL, DS_DG, DS_DL, rest = row["SpliceAI"].split('|', 6)
            scores = {'Acceptor Gain': DS_AG, 'Acceptor Loss': DS_AL, 'Donor Gain': DS_DG, 'Donor Loss': DS_DL}
            for key, value in scores.items():
                if value != '.' and float(value) > 0.0:
                    out_str += f"{key}:{value}<br>"
            if out_str == "":
                row["SpliceAI"] = "No significant score"
                return row
            else:
                row["SpliceAI"] = out_str
                return row
        else:
            row["SpliceAI"] = "No significant score"
            return row
    except KeyError:
        row["SpliceAI"] = "No score available"
        return row

def format_proband_fields(row, proband_columns=None):
    format_fields = row['FORMAT'].split(':') if 'FORMAT' in row and pd.notna(row['FORMAT']) else []
    format_indexes = {}
    for index, field in enumerate(format_fields):
        format_indexes.setdefault(field, index)
    if proband_columns is None:
        proband_columns = [
            col for col in row.index
            if PROBAND_FIELD_PATTERN.match(str(row[col]))
        ]
    for col in proband_columns:
        if not PROBAND_FIELD_PATTERN.match(str(row[col])):
            continue
        col_raw = f"{col}%raw"
        proband_string = ""
        try:
            sample_values = row[col].split(':')
            proband_format_dict = {}
            for field, index in format_indexes.items():
                proband_format_dict[field] = sample_values[index] if index < len(sample_values) else '.'
            #GT, AD, DP, GQ, PL = row[col].split(':', 4)
        except Exception as e: # In case of malformed entries
            print(f"Error occurred while processing column {col}: {e}")
            continue
        n_alts = len(proband_format_dict.get('AD', '').split(',')) ## below is to handle multi-allelic sites
        if n_alts < 3:
            if proband_format_dict.get('GT') == '0/0':
                proband_string += f"Wildtype<br>"
            elif proband_format_dict.get('GT') == './.' or proband_format_dict.get('GT') == 'None/None':
                proband_string += f"No Call<br>"
            elif proband_format_dict.get('GT') == '0/1':
                proband_string += f"Heterozygous<br>"
            elif proband_format_dict.get('GT') == '1/1':
                proband_string += f"Homozygous<br>"
            ref_ad, alt_ad = proband_format_dict.get('AD', '').split(',') if proband_format_dict.get('AD', '') != '.' and ',' in proband_format_dict.get('AD', '') else ('.', '.')
        else:
            call1, call2 = proband_format_dict.get('GT', '').split('/')
            if call1 == call2 and call1 != '0' and call1 != '.' and call1 != 'None':
                proband_string += f"Homozygous<br>"
            elif call1 == call2 and call1 == '0':
                proband_string += f"Wildtype<br>"
            elif call1 == "." and call2 == "." or call1 == "None" and call2 == "None":
                proband_string += f"No Call<br>"
            elif call1 != call2 and call1 != '.' and call2 != '.':
                proband_string += f"Heterozygous<br>"
            AD_fields = proband_format_dict.get('AD', '').split(',')
            ref_ad = AD_fields[0]
            alt_ad = sum(int(AD_fields[i]) for i in range(1, n_alts))
        proband_string += f"{ref_ad} WT reads, {alt_ad} MUT reads<br>"
        proband_string += f"Genotype Quality: {proband_format_dict.get('GQ', '.')}<br>"
        row[col_raw] = row[col]
        row[col] = proband_string
    return row

'''This part is for HTML generation'''

COLUMN_TOOLTIPS = {
    'HGVS coding': 'HGVSc ID. Represents the nucleotide change at the cDNA position in corresponding transcript (See Transcript & Protein Annotations table).',
    'HGVS protein': 'HGVSp ID. Represents the amino acid change in corresponding transcript (See Transcript & Protein Annotations table).',
    'INHERITANCE': 'VASE model under which this variant was identified. DOES NOT REPRESENT TRUE GENETIC INHERITANCE!!!',
    'gnomAD exomes AF': 'Allele frequency in gnomAD v4.1 exomes dataset. 0.0 means the variant is absent in gnomAD exomes.',
    'gnomAD genomes AF': 'Allele frequency in gnomAD v4.1 genomes dataset. 0.0 means the variant is absent in gnomAD genomes.',
    'chrom': 'Chromosome.',
    'pos': 'Position on chromosome.',
    'id': 'Existing variation IDs.',
    'ref': 'Reference allele.',
    'alts': 'Alternate alleles.',
    'qual': 'Phred-scaled quality score for the assertion of alternative allele. Check Allelic Depth if QUAL < 350.',
    'filter': 'Boolean flag for whether the variant passes variant calling filters.',
    'ALLELE': 'Placeholder tooltip text for ALLELE.',
    'AC': 'Count of alternative alleles observed. Homozygous variants are counted twice!',
    'AN': 'Total number of alleles observed at the position, counting both reference and alternative alleles.',
    'FORMAT': 'Placeholder tooltip text for FORMAT.',
    'Consequence': 'Ensembl Variation calculated variant consequence. See https://www.ensembl.org/info/genome/variation/prediction/predicted_data.html.',
    'IMPACT': 'Placeholder tooltip text for IMPACT.',
    'SYMBOL': 'Placeholder tooltip text for SYMBOL.',
    'Gene': 'Gene symbol. See Transcript & Protein Annotations table for UniProt and transcript info.',
    'Feature_type': 'Placeholder tooltip text for Feature_type.',
    'Feature': 'Placeholder tooltip text for Feature.',
    'BIOTYPE': 'Placeholder tooltip text for BIOTYPE.',
    'EXON': 'Placeholder tooltip text for EXON.',
    'INTRON': 'Placeholder tooltip text for INTRON.',   
    'HGVSc': 'Placeholder tooltip text for HGVSc.',
    'HGVSp': 'Placeholder tooltip text for HGVSp.',
    'cDNA_position': 'Placeholder tooltip text for cDNA_position.',
    'CDS_position': 'Placeholder tooltip text for CDS_position.',
    'Protein_position': 'Placeholder tooltip text for Protein_position.',
    'Amino_acids': 'Placeholder tooltip text for Amino_acids.',
    'Codons': 'Placeholder tooltip text for Codons.',
    'Existing_variation': 'Placeholder tooltip text for Existing_variation.',
    'DISTANCE': 'Placeholder tooltip text for DISTANCE.',
    'STRAND': 'Strand on which the variant is located (for HGVSc IDs).',
    'FLAGS': 'Placeholder tooltip text for FLAGS.',
    'VARIANT_CLASS': 'Variant class - SNV, Insertion, Deletion.',
    'SYMBOL_SOURCE': 'Placeholder tooltip text for SYMBOL_SOURCE.',
    'HGNC_ID': 'Placeholder tooltip text for HGNC_ID.',
    'CANONICAL': 'Placeholder tooltip text for CANONICAL.',
    'MANE': 'Placeholder tooltip text for MANE.',
    'MANE_SELECT': 'Placeholder tooltip text for MANE_SELECT.',
    'MANE_PLUS_CLINICAL': 'Placeholder tooltip text for MANE_PLUS_CLINICAL.',
    'TSL': 'Placeholder tooltip text for TSL.',
    'APPRIS': 'Placeholder tooltip text for APPRIS.',
    'CCDS': 'Placeholder tooltip text for CCDS.',
    'ENSP': 'Placeholder tooltip text for ENSP.',
    'SWISSPROT': 'Placeholder tooltip text for SWISSPROT.',
    'TREMBL': 'Placeholder tooltip text for TREMBL.',
    'UNIPARC': 'Placeholder tooltip text for UNIPARC.',
    'UNIPROT_ISOFORM': 'Placeholder tooltip text for UNIPROT_ISOFORM.',
    'GENE_PHENO': 'Placeholder tooltip text for GENE_PHENO.',
    'SIFT': 'SIFT score and prediction. Included for legacy purposes.',
    'PolyPhen': 'PolyPhen2-HumDiv score and prediction. Included for legacy purposes.',
    'DOMAINS': 'Placeholder tooltip text for DOMAINS.',
    'miRNA': 'Placeholder tooltip text for miRNA.',
    'HGVS_OFFSET': 'Placeholder tooltip text for HGVS_OFFSET.',
    'AF': 'Placeholder tooltip text for AF.',
    'AFR_AF': 'Placeholder tooltip text for AFR_AF.',
    'AMR_AF': 'Placeholder tooltip text for AMR_AF.',
    'EAS_AF': 'Placeholder tooltip text for EAS_AF.',
    'EUR_AF': 'Placeholder tooltip text for EUR_AF.',
    'SAS_AF': 'Placeholder tooltip text for SAS_AF.',
    'gnomADe_AF': 'Placeholder tooltip text for gnomADe_AF.',
    'gnomADe_AFR_AF': 'Placeholder tooltip text for gnomADe_AFR_AF.',
    'gnomADe_AMR_AF': 'Placeholder tooltip text for gnomADe_AMR_AF.',
    'gnomADe_ASJ_AF': 'Placeholder tooltip text for gnomADe_ASJ_AF.',
    'gnomADe_EAS_AF': 'Placeholder tooltip text for gnomADe_EAS_AF.',
    'gnomADe_FIN_AF': 'Placeholder tooltip text for gnomADe_FIN_AF.',
    'gnomADe_MID_AF': 'Placeholder tooltip text for gnomADe_MID_AF.',
    'gnomADe_NFE_AF': 'Placeholder tooltip text for gnomADe_NFE_AF.',
    'gnomADe_REMAINING_AF': 'Placeholder tooltip text for gnomADe_REMAINING_AF.',
    'gnomADe_SAS_AF': 'Placeholder tooltip text for gnomADe_SAS_AF.',
    'gnomADg_AF': 'Placeholder tooltip text for gnomADg_AF.',
    'gnomADg_AFR_AF': 'Placeholder tooltip text for gnomADg_AFR_AF.',
    'gnomADg_AMI_AF': 'Placeholder tooltip text for gnomADg_AMI_AF.',
    'gnomADg_AMR_AF': 'Placeholder tooltip text for gnomADg_AMR_AF.',
    'gnomADg_ASJ_AF': 'Placeholder tooltip text for gnomADg_ASJ_AF.',
    'gnomADg_EAS_AF': 'Placeholder tooltip text for gnomADg_EAS_AF.',
    'gnomADg_FIN_AF': 'Placeholder tooltip text for gnomADg_FIN_AF.',
    'gnomADg_MID_AF': 'Placeholder tooltip text for gnomADg_MID_AF.',
    'gnomADg_NFE_AF': 'Placeholder tooltip text for gnomADg_NFE_AF.',
    'gnomADg_REMAINING_AF': 'Placeholder tooltip text for gnomADg_REMAINING_AF.',
    'gnomADg_SAS_AF': 'Placeholder tooltip text for gnomADg_SAS_AF.',
    'MAX_AF': 'Placeholder tooltip text for MAX_AF.',
    'MAX_AF_POPS': 'Placeholder tooltip text for MAX_AF_POPS.',
    'CLIN_SIG': 'Placeholder tooltip text for CLIN_SIG.',
    'SOMATIC': 'Placeholder tooltip text for SOMATIC.',
    'PHENO': 'Placeholder tooltip text for PHENO.',
    'PUBMED': 'Placeholder tooltip text for PUBMED.',
    'MOTIF_NAME': 'Placeholder tooltip text for MOTIF_NAME.',
    'MOTIF_POS': 'Placeholder tooltip text for MOTIF_POS.',
    'HIGH_INF_POS': 'Placeholder tooltip text for HIGH_INF_POS.',
    'MOTIF_SCORE_CHANGE': 'Placeholder tooltip text for MOTIF_SCORE_CHANGE.',
    'TRANSCRIPTION_FACTORS': 'Placeholder tooltip text for TRANSCRIPTION_FACTORS.',
    'SpliceAI_pred_DP_AG': 'Placeholder tooltip text for SpliceAI_pred_DP_AG.',
    'SpliceAI_pred_DP_AL': 'Placeholder tooltip text for SpliceAI_pred_DP_AL.',
    'SpliceAI_pred_DP_DG': 'Placeholder tooltip text for SpliceAI_pred_DP_DG.',
    'SpliceAI_pred_DP_DL': 'Placeholder tooltip text for SpliceAI_pred_DP_DL.',
    'SpliceAI_pred_DS_AG': 'SpliceAI Delta Score for Acceptor Gain. Ranges from 0 to 1, with higher scores being more likely to affect splicing.',
    'SpliceAI_pred_DS_AL': 'SpliceAI Delta Score for Acceptor Loss. Ranges from 0 to 1, with higher scores being more likely to affect splicing.',
    'SpliceAI_pred_DS_DG': 'SpliceAI Delta Score for Donor Gain. Ranges from 0 to 1, with higher scores being more likely to affect splicing.',
    'SpliceAI_pred_DS_DL': 'SpliceAI Delta Score for Donor Loss. Ranges from 0 to 1, with higher scores being more likely to affect splicing.',
    'SpliceAI_pred_SYMBOL': 'Placeholder tooltip text for SpliceAI_pred_SYMBOL.',
    '5UTR_annotation': 'Placeholder tooltip text for 5UTR_annotation.',
    '5UTR_consequence': 'Placeholder tooltip text for 5UTR_consequence.',
    'Existing_InFrame_oORFs': 'Placeholder tooltip text for Existing_InFrame_oORFs.',
    'Existing_OutOfFrame_oORFs': 'Placeholder tooltip text for Existing_OutOfFrame_oORFs.',
    'Existing_uORFs': 'Placeholder tooltip text for Existing_uORFs.',
    'CADD_PHRED': 'Phred-scaled CADD score. Ranges from 0 to 30, with higher scores indicating more deleterious variants. Scores above 25.3 have evidence of pathogenicity.',
    'CADD_RAW': 'Placeholder tooltip text for CADD_RAW.',
    'popEVE_converted_rankscore': 'Placeholder tooltip text for popEVE_converted_rankscore.',
    'popEVE_pred': 'Placeholder tooltip text for popEVE_pred.',
    'popEVE_score': 'Placeholder tooltip text for popEVE_score.',
    'AlphaMissense_pred': 'Placeholder tooltip text for AlphaMissense_pred.',
    'AlphaMissense_rankscore': 'Placeholder tooltip text for AlphaMissense_rankscore.',
    'AlphaMissense_score': 'AlphaMissense score. Ranges from 0 to 1, with 0 meaning benign and 1 meaning pathogenic. Scores above 0.791 have evidence of pathogenicity.',
    'ESM1b_converted_rankscore': 'Placeholder tooltip text for ESM1b_converted_rankscore.',
    'ESM1b_pred': 'Placeholder tooltip text for ESM1b_pred.',
    'ESM1b_score': 'ESM1b score. Ranges from around -20 to 5, with more negative scores being more deleterious, 0 being benign, and positive scores being beneficial. Scores under -10.7 have evidence of pathogenicity.',
    'VARITY_R_rankscore': 'Placeholder tooltip text for VARITY_R_rankscore.',
    'VARITY_R_score': 'VARITY_R score. Ranges from 0 to 1, with 0 meaning benign and 1 meaning pathogenic. Scores above 0.675 have evidence for pathogenicity.',
    'Clinical Significance': 'Placeholder tooltip text for Clinical Significance.',
    'Gencode Transcript ID': 'Placeholder tooltip text for Gencode Transcript ID.',
    'Gencode Gene ID': 'Placeholder tooltip text for Gencode Gene ID.',
    'UniProt': 'Placeholder tooltip text for UniProt.',
    'Protein Position': 'Placeholder tooltip text for Protein Position.',
    'MANE ID': 'Placeholder tooltip text for MANE ID.',
}


def get_column_tooltip(column_name):
    return COLUMN_TOOLTIPS.get(column_name, f'Placeholder tooltip text for {column_name}.')

def dataframe_to_html_table(df):
    """Convert DataFrame to HTML table format for template insertion"""
    if df.empty:
        return "<tr><td colspan='100%'>No data available</td></tr>"
    
    # Create header row    
    header_cells = []
    for i, col in enumerate(df.columns):
        column_name = str(col)
        tooltip_text = html.escape(get_column_tooltip(column_name))
        escaped_column_name = html.escape(column_name)
        header_cells.append(
            '<th>'
            '<div class="header-cell">'
            f'<span class="header-label">{escaped_column_name}</span>'
            '<span class="header-tooltip-wrap">'
            f'<button type="button" class="header-tooltip" aria-label="Tooltip for {escaped_column_name}">?</button>'
            f'<span class="header-tooltip-panel" role="tooltip">{tooltip_text}</span>'
            '</span>'
            f'<button type="button" class="filter-btn" onclick="toggleFilter(this, {i})" aria-label="Open filters for {escaped_column_name}">▾</button>'
            '</div>'
            '</th>\n'
        )

    header = '<tr>' + ''.join(header_cells) + '</tr>'
    
    # Create data rows
    rows = []
    for _, row in df.iterrows():
        gnomad_id = ''
        if 'gnomAD_ID' in row.index and not pd.isna(row['gnomAD_ID']):
            gnomad_id = str(row['gnomAD_ID']).strip()

        row_cells = []
        for column_name, value in zip(df.columns, row):
            if pd.isna(value):
                cell_value = ''
            else:
                cell_value = str(value)

            if column_name == 'Gene' and cell_value:
                gene_query = quote_plus(cell_value)
                row_cells.append(
                    f'<td><a href="https://www.omim.org/search?index=entry&limit=10&sort=score+desc%2C+prefix_sort+desc&search={gene_query}" target="_blank" rel="noopener noreferrer">{html.escape(cell_value)}</a></td>'
                )
            elif column_name in {'gnomADe_AF', 'gnomAD exomes AF', 'gnomAD_exomes_AF', 'gnomAD_ID'} and cell_value and gnomad_id:
                gnomad_query = quote(gnomad_id, safe='')
                row_cells.append(
                    f'<td><a href="https://gnomad.broadinstitute.org/variant/{gnomad_query}?dataset=gnomad_r4" target="_blank" rel="noopener noreferrer">{html.escape(cell_value)}</a></td>'
                )
            elif column_name == "UniProt" and cell_value:
                uniprot_query = quote_plus(cell_value)
                row_cells.append(
                    f'<td><a href="https://www.uniprot.org/uniprotkb/{uniprot_query}" target="_blank" rel="noopener noreferrer">{html.escape(cell_value)}</a></td>'
                )
            else:
                row_cells.append(f'<td>{cell_value}</td>')

        row_html = '<tr>' + ''.join(row_cells) + '</tr>'
        rows.append(row_html)

    return '<thead>' + header + '</thead><tbody>\n' + "\n".join(rows) + '</tbody>'

def generate_per_view_header(sheet_name, variant_count, pass_count, fail_count, per_gene_df_line, per_gene_undiag_df_line):
    
    family_id = is_valid_integer(sheet_name)
    if family_id:
        insert = "family ID"
    else:
        insert = "gene"
    if per_gene_df_line is not None:
        n_recurrent = per_gene_df_line['n_recurrent'].iloc[0]
        if per_gene_undiag_df_line is not None:
            n_recurrent_undiagnosed = per_gene_undiag_df_line['n_recurrent'].iloc[0] if not per_gene_undiag_df_line.empty else 0
        else:
            n_recurrent_undiagnosed = "No data"
        if per_gene_df_line['f_enrichment'].iloc[0] != "N/A": # only need to do one since if one is N/A they all are
            mean_go_enrichments = per_gene_df_line['f_enrichment'].iloc[0] + per_gene_df_line['p_enrichment'].iloc[0] + per_gene_df_line['c_enrichment'].iloc[0]
            mean_go_enrichments = round(mean_go_enrichments / 3, 2) if mean_go_enrichments else 0
        else:
            mean_go_enrichments = "No data"

        header = f"""<div id={sheet_name} class="content-wrapper">
        <!-- Statistics Section -->
        <section class="stats-grid">
        <div class="grid-item merged-header">
        Variant Statistics for {insert} {sheet_name}
        </div>
        <div class="grid-item">
        <span class="stat-number">{variant_count}</span>
        <span class="stat-label">Total Variants</span>
        </div>
        <div class="grid-item">
        <span class="stat-number">{pass_count}</span>
        <span class="stat-label">PASS Variants</span>
        </div>
        <div class="grid-item">
        <span class="stat-number">{fail_count}</span>
        <span class="stat-label">FAIL Variants</span>
        </div>
        <div class="grid-item">
        <span class="stat-number">{n_recurrent}</span>
        <span class="stat-label">Recurrent Variants</span>
        </div>
        <div class="grid-item">
        <span class="stat-number">{n_recurrent_undiagnosed}</span>
        <span class="stat-label">Recurrent Undiagnosed Variants</span>
        </div>
        <div class="grid-item">
        <span class="stat-number">{mean_go_enrichments}</span>
        <span class="stat-label">Mean GO Enrichment Score</span>
        </div>
    </section>"""
    else:
        header = f"""<div id={sheet_name} class="content-wrapper">
                <!-- Statistics Section -->
                <section class="stats">
                    <div class="stat-item">
                        <h2 style="font-size: 1.5em; color: white;">Variant Statistics for {insert} {sheet_name}</h2>
                    </div>
                    <div class="stat-item">
                        <span class="stat-number">{variant_count}</span>
                        <span class="stat-label">Total Variants</span>
                    </div>
                    <div class="stat-item">
                        <span class="stat-number">{pass_count}</span>
                        <span class="stat-label">PASS Variants</span>
                    </div>
                    <div class="stat-item">
                        <span class="stat-number">{fail_count}</span>
                        <span class="stat-label">FAIL Variants</span>
                    </div>
                </section>"""
    return header 

def generate_variant_report_html(variant_count, pass_count, fail_count, core_table,
                                inheritance_table, vep_table, other_predictors_table,
                                gene_table, freq_table, clinical_table, remaining_table, sheet_name, per_gene_df_line=None, per_gene_undiag_df_line=None):
    
    # Convert DataFrames to HTML tables
    core_table_html = dataframe_to_html_table(core_table)
    inheritance_table_html = dataframe_to_html_table(inheritance_table)
    vep_table_html = dataframe_to_html_table(vep_table)
    other_predictors_table_html = dataframe_to_html_table(other_predictors_table)
    gene_table_html = dataframe_to_html_table(gene_table)
    freq_table_html = dataframe_to_html_table(freq_table)
    clinical_table_html = dataframe_to_html_table(clinical_table)
    remaining_table_html = dataframe_to_html_table(remaining_table)

    header = generate_per_view_header(sheet_name, variant_count, pass_count, fail_count, per_gene_df_line, per_gene_undiag_df_line)

    # Generate the HTML report
    html_report = header + f"""
            <!-- Main Content -->
            <div class="content">
                <!-- Core Information Table -->
                <section class="table-section" id="{sheet_name}-core_section">
                    <div class="table-header core">
                        Core Variant Information
                    </div>
                    <div class="table-description">
                        Essential information for variant evaluation including location, gene mapping, impact assessment, allele frequency, and quality metrics.
                    </div>
                    <div class="table-container">
                        <table id="{sheet_name}-core_table">
                            {core_table_html}
                        </table>
                    </div>
                </section>

                <!-- Inheritance and Genotype Table -->
                <section class="table-section" id="{sheet_name}-inheritance_section">
                    <div class="table-header inheritance">
                        Inheritance & Genotype Analysis
                    </div>
                    <div class="table-description">
                        Inheritance patterns, allele counts, trio genotypes, and quality scores for family-based analysis.
                    </div>
                    <div class="table-container">
                        <table id="{sheet_name}-inheritance_table">
                            {inheritance_table_html}
                        </table>
                    </div>
                </section>

                <!-- VEP Scores Table -->
                <section class="table-section" id="{sheet_name}-vep_section">
                    <div class="table-header vep">
                        VEP Prediction Scores
                    </div>
                    <div class="table-description">
                        Comprehensive pathogenicity predictions from multiple algorithms including SIFT, PolyPhen, CADD, and conservation scores.
                    </div>
                    <div class="table-container">
                        <table id="{sheet_name}-vep_table">
                            {vep_table_html}
                        </table>
                    </div>
                </section>

                <!-- Other Predictors Table -->
                <section class="table-section" id="{sheet_name}-other_predictors_section">
                    <div class="table-header other-predictors">
                        Other Predictors
                    </div>
                    <div class="table-description">
                        Scores from other in silico predictors like pLI and SpliceAI.
                    </div>
                    <div class="table-container">
                        <table id="{sheet_name}-other_predictors_table">
                            {other_predictors_table_html}
                        </table>
                    </div>
                </section>

                <!-- Gene and Protein Information -->
                <section class="table-section" id="{sheet_name}-gene_section">
                    <div class="table-header gene">
                        Transcript & Protein Annotations
                    </div>
                    <div class="table-description">
                        Detailed gene and protein information including transcript IDs, exon positions, and functional annotations.
                    </div>
                    <div class="table-container">
                        <table id="{sheet_name}-gene_table">
                            {gene_table_html}
                        </table>
                    </div>
                </section>

                <!-- Detailed Allele Frequencies -->
                <section class="table-section" id="{sheet_name}-freq_section">
                    <div class="table-header freq">
                        Population Allele Frequencies
                    </div>
                    <div class="table-description">
                        Comprehensive allele frequency data across different populations and databases (gnomAD, 1000 Genomes).
                    </div>
                    <div class="table-container">
                        <table id="{sheet_name}-freq_table">
                            {freq_table_html}
                        </table>
                    </div>
                </section>

                <!-- Clinical Table -->
                <section class="table-section" id="{sheet_name}-clinical_section">
                    <div class="table-header clinical">
                        Clinical Information
                    </div>
                    <div class="table-description">
                        Comprehensive clinical significance data including G2P annotations and disease associations.
                    </div>
                    <div class="table-container">
                        <table id="{sheet_name}-clinical_table">
                            {clinical_table_html}
                        </table>
                    </div>
                </section>

                <!-- Remaining Annotations -->
                <section class="table-section" id="{sheet_name}-remaining_section">
                    <div class="table-header remaining">
                        Additional Annotations
                    </div>
                    <div class="table-description">
                        Supplementary annotations and metadata not covered in the primary analysis sections.
                    </div>
                    <div class="table-container">
                        <table id="{sheet_name}-remaining_table">
                            {remaining_table_html}
                        </table>
                    </div>
                </section>
            </div>
        </div>
    """
    
    return html_report

def generate_html_table_section(df, sheet_name):
    """Generate HTML report with all tables"""
    if df is None or df.empty:
        return f"<div id={sheet_name} class='content-wrapper active'><p>No variants identified in family {sheet_name}</p></div>"

    essential_columns = ['HGVS coding', 'HGVS protein', 'Gene']


    # Create all tables
    core_table = create_core_info_table(df, essential_columns)
    inheritance_table = create_inheritance_table(df, essential_columns)
    vep_table = create_vep_scores_table(df, essential_columns)
    other_predictors_table = create_other_predictors_table(df, essential_columns)
    gene_table = create_gene_protein_table(df, essential_columns)
    freq_table = create_allele_freq_table(df, essential_columns)
    clinical_table = create_clinical_table(df, essential_columns)
    remaining_table = create_remaining_annotations_table(df, core_table, inheritance_table, vep_table, other_predictors_table, gene_table, freq_table, clinical_table, essential_columns)

    variant_count = str(len(df))
    pass_count = str(len(df[df['filter'] == 'PASS']))
    fail_count = str(len(df[df['filter'] != 'PASS']))


    # Convert to HTML
    table_section = generate_variant_report_html(variant_count, pass_count, fail_count, core_table, inheritance_table, vep_table, other_predictors_table, 
                                            gene_table, freq_table, clinical_table, remaining_table, sheet_name)
    
    return table_section

def script_json(value):
    return json.dumps(value).replace('<', '\\u003c').replace('>', '\\u003e').replace('&', '\\u0026')


def numbered_html_paths(output_file, count):
    output_path = Path(output_file)
    if count == 1:
        return [output_path]
    return [
        output_path.with_name(f"{output_path.stem}_part_{index:03d}{output_path.suffix}")
        for index in range(1, count + 1)
    ]


def generate_html_chunks(section_items, output_file, render_html, report_kind, max_bytes=MAX_HTML_FILE_SIZE_BYTES):
    if max_bytes <= 0:
        raise ValueError("max_bytes must be greater than zero")

    section_ids = [section_id for section_id, _ in section_items]
    if len(section_ids) != len(set(section_ids)):
        raise ValueError(f"{report_kind} report section IDs must be unique")

    output_path = Path(output_file)
    provisional_file_map = [(section_id, output_path.name) for section_id in section_ids]
    longest_default = max(
        section_ids,
        key=lambda section_id: len(script_json(section_id).encode("utf-8")),
        default="",
    )
    empty_page = render_html(
        "",
        section_ids,
        provisional_file_map,
        output_path.name,
        longest_default,
    )
    base_size = len(empty_page.encode("utf-8"))

    chunks = []
    current_chunk = []
    current_size = base_size
    for section_id, section_html in section_items:
        section_size = len(section_html.encode("utf-8"))
        if current_chunk and current_size + section_size > max_bytes:
            chunks.append(current_chunk)
            current_chunk = []
            current_size = base_size
        current_chunk.append((section_id, section_html))
        current_size += section_size

    if current_chunk or not chunks:
        chunks.append(current_chunk)

    while True:
        paths = numbered_html_paths(output_path, len(chunks))
        file_map = []
        for chunk_index, chunk in enumerate(chunks):
            file_map.extend((section_id, paths[chunk_index].name) for section_id, _ in chunk)

        pages = []
        adjusted_chunks = []
        needs_repartition = False
        for chunk_index, chunk in enumerate(chunks):
            default_section = chunk[0][0] if chunk else ""
            page_html = render_html(
                "".join(section_html for _, section_html in chunk),
                section_ids,
                file_map,
                paths[chunk_index].name,
                default_section,
            )
            page_size = len(page_html.encode("utf-8"))

            if page_size > max_bytes and len(chunk) > 1:
                midpoint = len(chunk) // 2
                adjusted_chunks.extend((chunk[:midpoint], chunk[midpoint:]))
                needs_repartition = True
            else:
                adjusted_chunks.append(chunk)
                pages.append((paths[chunk_index], page_html, page_size, chunk))

        if needs_repartition:
            chunks = adjusted_chunks
            continue

        for path, page_html, page_size, chunk in pages:
            if page_size > max_bytes:
                section_description = (
                    f"containing only section {chunk[0][0]!r}"
                    if chunk
                    else "with no report sections"
                )
                print(
                    f"Warning: {report_kind} HTML {section_description} is {page_size:,} bytes, "
                    f"exceeding the {max_bytes:,}-byte limit and cannot be split further.",
                    file=sys.stderr,
                )
            path.write_bytes(page_html.encode("utf-8"))
            print(f"{report_kind} HTML report generated and saved to {path} ({page_size:,} bytes)")

        return [path for path, _, _, _ in pages]


def generate_html_report(section_items, output_file, per_gene_output, max_bytes=MAX_HTML_FILE_SIZE_BYTES):
    template_path = data_dir / "template_multisample.html"
    if not template_path.exists():
        print(f"Template file {template_path} not found!")
        return
    
    with open(template_path, 'r') as f:
        template = f.read()

    def render_html(table_section, proband_tabs, file_map, current_file, default_proband):
        html_content = template.replace("{{TABLE_SECTION}}", table_section)
        html_content = html_content.replace("{{PROBAND_TABS}}", script_json(proband_tabs))
        html_content = html_content.replace("{{DEFAULT_PROBAND}}", script_json(default_proband))
        html_content = html_content.replace("{{PROBAND_FILE_MAP}}", script_json(file_map))
        html_content = html_content.replace("{{CURRENT_REPORT_FILE}}", script_json(current_file))
        html_content = html_content.replace("{{PER_GENE_FPATH}}", Path(per_gene_output).name)
        return html_content

    return generate_html_chunks(
        section_items,
        output_file,
        render_html,
        "Family",
        max_bytes,
    )

def generate_per_gene_html_table_section(df, per_gene_df_line, undiagnosed_per_gene_df_line, gene):


    essential_columns = ['HGVS coding', 'HGVS protein', 'Gene', 'undiagnosed_variant']

    # Create all tables
    core_table = create_core_info_table(df, essential_columns)
    inheritance_table = create_inheritance_table(df, essential_columns)
    vep_table = create_vep_scores_table(df, essential_columns)
    other_predictors_table = create_other_predictors_table(df, essential_columns)
    gene_table = create_gene_protein_table(df, essential_columns)
    freq_table = create_allele_freq_table(df, essential_columns)
    clinical_table = create_clinical_table(df, essential_columns)
    remaining_table = create_remaining_annotations_table(df, core_table, inheritance_table, vep_table, other_predictors_table, gene_table, freq_table, clinical_table, essential_columns)
   
    variant_count = str(len(df))
    pass_count = str(len(df[df['filter'] == 'PASS']))
    fail_count = str(len(df[df['filter'] != 'PASS']))

        # Convert to HTML
    table_section = generate_variant_report_html(variant_count, pass_count, fail_count, core_table, inheritance_table, vep_table, other_predictors_table, 
                                            gene_table, freq_table, clinical_table, remaining_table, gene, per_gene_df_line, undiagnosed_per_gene_df_line)
    

    return table_section

def generate_per_gene_html(section_items, output, per_family_output, max_bytes=MAX_HTML_FILE_SIZE_BYTES):
    template_path = data_dir / "per_gene_view_template.html"
    if not template_path.exists():
        print(f"Template file {template_path} not found!")
        return
    
    with open(template_path, 'r') as f:
        template = f.read()

    section_items = sorted(section_items, key=lambda section: section[0])
    gene_tabs = sorted(section_id for section_id, _ in section_items)

    def render_html(table_section, _, file_map, current_file, default_gene):
        html_content = template.replace("{{TABLE_SECTION}}", table_section)
        html_content = html_content.replace("{{GENE_LIST}}", script_json(gene_tabs))
        html_content = html_content.replace("{{DEFAULT_GENE}}", script_json(default_gene))
        html_content = html_content.replace("{{GENE_FILE_MAP}}", script_json(file_map))
        html_content = html_content.replace("{{CURRENT_REPORT_FILE}}", script_json(current_file))
        html_content = html_content.replace("{{PER_FAMILY_FPATH}}", Path(per_family_output).name)
        return html_content

    return generate_html_chunks(
        section_items,
        output,
        render_html,
        "Per-gene",
        max_bytes,
    )

def process_df(df, proband_ids=None):

    ### THIS TOP PART IS FOR FORMATTING THE DATA ENTRIES
    # Strip version suffix from 'SWISSPROT'
    if 'SWISSPROT' in df.columns:
        try:
            df['SWISSPROT'] = df['SWISSPROT'].str.split('.').str[0]
        except Exception:
            pass  # Skip if .str.split fails (e.g., non-string column)

    # Format 'qual' to 2 decimal places
    if 'qual' in df.columns:
        try:
            df['qual'] = df['qual'].astype(float).round(2).map(lambda x: f"{x:.2f}")
        except (Exception):
            pass  # Skip if conversion or formatting fails

    # Apply 'which_strand' function to 'STRAND'
    if 'STRAND' in df.columns:
        try:
            df['STRAND'] = df['STRAND'].apply(which_strand)
        except Exception:
            pass  # Catch-all in case which_strand raises anything

    # Process 'SpliceAI' column for extracting Gene info from missing Gene rows
    if 'SpliceAI' in df.columns:
        missing_gene_mask = (
            df['Gene'].eq('')
            & df['SpliceAI'].ne('')
        )
        df.loc[missing_gene_mask, 'Gene'] = df.loc[missing_gene_mask, 'SpliceAI'].map(
            lambda value: value.split('|')[1] if pd.notna(value) and '|' in str(value) else ''
        )
    df = df.apply(format_spliceai, axis=1)
    df = df.replace('None/None', './.', regex=True)
    proband_columns = [
        col for col in df.columns
        if df[col].astype(str).str.match(PROBAND_FIELD_PATTERN).any()
    ]
    df = df.apply(format_proband_fields, axis=1, args=(proband_columns,))
    if proband_ids is None:
        proband_ids = set(globals().get('probands_list', []))
    hgvs_proband_columns = [
        col for col in df.columns
        if (
            str(col).endswith('%raw')
            and str(col)[:-4] in proband_ids
        ) or str(col) in proband_ids
    ]
    df = df.apply(
        make_hgvs_id,
        axis=1,
        args=(proband_ids, hgvs_proband_columns),
    )

    df = df[(df['Gene'] != '') & (df['Gene'].notnull()) & (df['Gene'] != pd.NA)]  # Drop rows where gene is missing, most of these will be noncanonical isoforms
    df['Consequence'] = df['Consequence'].str.replace('&', '<br>') # These fields are quite long if theres multiple CSQ annotations


    ### THIS PART IS FOR RENAMING COLUMNS
    rename_dict = {"CLIN_SIG": "Clinical Significance", "Gene": "Gencode Gene ID", "SYMBOL": "Gene", "SWISSPROT": "UniProt", "Protein_Position": "Protein Position", "Feature": "Gencode Transcript ID", "MANE_SELECT": "MANE ID"}
    for key, value in rename_dict.items():
        if key in df.columns:
            df.rename(columns={key: value}, inplace=True)
    for col in df.columns:
        if col.startswith('gnomADg_'):
            new_col = col.replace('gnomADg_', 'gnomAD genomes ')
            df.rename(columns={col: new_col}, inplace=True)
        elif col.startswith('gnomADe_'):
            new_col = col.replace('gnomADe_', 'gnomAD exomes ')
            df.rename(columns={col: new_col}, inplace=True)
    df.replace(to_replace=[None, '', ' '], value=np.nan, inplace=True)
    df.replace(to_replace=[np.nan], value='', inplace=True)

    # THIS BOTTOM PART IS COLUMN BLACKLISTING
    column_blacklist = ['AF', 'id', 'Protein_position', 'Amino_acids', 'gnomADg', 'gnomADg_AF_ami', 'gnomADg_AF_oth', 'gnomADg_AF_afr', 'gnomADg_AF_sas', 'gnomADg_AF_raw', 'gnomADg_AF_asj', 'gnomADg_AF_fin', 'gnomADg_AF_amr', 'gnomADg_AF_nfe', 'gnomADg_AF_eas', 'ALLELE_NUM']
    column_blacklist += ['AFR_AF', 'AMR_AF', 'ASJ_AF', 'EAS_AF', 'FIN_AF', 'NFE_AF', 'OTH_AF', 'SAS_AF', 'MAX_AF', 'EUR_AF', 'EVE_CLASS']
    column_blacklist += ['SOMATIC', 'PHENO', 'MANE', "SYMBOL_SOURCE", "GENE_PHENO", "IMPACT", "ALLELE"]
    long_cols_blacklist = ['GeneRIFs', 'GO', 'REACTOME', 'Summary', 'GO_BP', 'GO_CC', 'GO_MF', 'MIM_MORBID', 'AlphaMissense_pred', 'VARITY_R_pred', 'ESM1b_pred', 'DOMAINS']
    column_blacklist += long_cols_blacklist
    column_blacklist += ['SpliceAI_pred_SYMBOL']
    df = df[[col for col in df.columns if col not in column_blacklist]]

    return df


# GRCh38 primary chromosomes in display order, lengths in base pairs.
GRCH38_LENGTHS = {
    '1': 248956422, '2': 242193529, '3': 198295559, '4': 190214555,
    '5': 181538259, '6': 170805979, '7': 159345973, '8': 145138636,
    '9': 138394717, '10': 133797422, '11': 135086622, '12': 133275309,
    '13': 114364328, '14': 107043718, '15': 101991189, '16': 90338345,
    '17': 83257441, '18': 80373285, '19': 58617616, '20': 64444167,
    '21': 46709983, '22': 50818468, 'X': 156040895, 'Y': 57227415, 'MT': 16569,
}


def normalize_chromosome(value):
    chrom = str(value).strip().upper().removeprefix('CHR')
    if chrom == 'M':
        return 'MT'
    if re.fullmatch(r'0*\d{1,2}(?:\.0+)?', chrom):
        return str(int(chrom.split('.')[0]))
    return chrom


def load_centromeres():
    """Combine UCSC BED fragments into one interval per nuclear chromosome."""
    intervals = {}
    for filename in ('centromeres.bed', 'ucsc_centromeres.sorted.bed'):
        path = data_dir / filename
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


BIN_BP = 1_000_000


def variant_density(variant_df):
    """Bin unique report variants using 1-based, inclusive GRCh38 coordinates."""
    bins = {chrom: np.zeros((length + BIN_BP - 1) // BIN_BP, dtype=int)
            for chrom, length in GRCH38_LENGTHS.items()}
    seen = set()
    skip_reasons = defaultdict(int)
    columns = variant_df.reindex(columns=['chrom', 'pos', 'ref', 'alts'])
    for chrom, pos, ref, alts in columns.itertuples(index=False, name=None):
        if pd.isna(chrom) or not str(chrom).strip():
            skip_reasons['missing chromosome'] += 1
            continue
        chrom = normalize_chromosome(chrom)
        if chrom not in GRCH38_LENGTHS:
            skip_reasons['unsupported chromosome or contig'] += 1
            continue
        try:
            pos = float(pos)
        except (TypeError, ValueError, OverflowError):
            pos = np.nan
        if not pos.is_integer():
            skip_reasons['missing or non-integer position'] += 1
            continue
        if not 1 <= pos <= GRCH38_LENGTHS[chrom]:
            skip_reasons['position outside GRCh38 chromosome bounds'] += 1
            continue
        ref = '' if pd.isna(ref) else str(ref).strip()
        alts = '' if pd.isna(alts) else ','.join(a.strip() for a in str(alts).split(','))
        key = (chrom, int(pos), ref, alts)
        if key not in seen:
            seen.add(key)
            bins[chrom][(int(pos) - 1) // BIN_BP] += 1
    skipped = sum(skip_reasons.values())
    if skipped:
        reasons = ', '.join(f'{reason}={count}' for reason, count in skip_reasons.items())
        warnings.warn(f"Skipped {skipped} ideogram rows ({reasons})", stacklevel=2)
    return bins, skipped


def draw_ideogram(bins, centromeres):
    from matplotlib.colors import LinearSegmentedColormap, PowerNorm
    from matplotlib.figure import Figure
    from matplotlib.cm import ScalarMappable

    ink = '#203344'
    nuclear = [chrom for chrom in bins if chrom != 'MT']
    total = sum(values.sum() for values in bins.values())
    peak = max(1, max(values.max() for chrom, values in bins.items() if chrom != 'MT'))
    # A square-root scale preserves differences among sparse bins even with hotspots.
    norm = PowerNorm(gamma=.5, vmin=0, vmax=peak)
    cmap = LinearSegmentedColormap.from_list(
        'density', ['#edf0f3', '#ffcd85', '#f58045', '#c33253', '#77215d', '#271343'])
    fig = Figure(figsize=(180 / 25.4, 6.25), facecolor='white')
    fig.text(.035, .95, 'Genome-wide variant density', fontsize=12, weight='bold')
    summary = f'GRCh38   ·   {total:,} unique variant{"s" if total != 1 else ""}'
    if bins['MT'][0]:
        summary += f"   ·   {bins['MT'][0]:,} MT (count only)"
    fig.text(.035, .91, summary, fontsize=8)

    bar_ax = fig.add_axes([.57, .93, .38, .021])
    ticks = np.unique(np.round(np.linspace(0, np.sqrt(peak), 6) ** 2).astype(int))
    bar = fig.colorbar(ScalarMappable(norm=norm, cmap=cmap), cax=bar_ax,
                       orientation='horizontal', ticks=ticks)
    bar.outline.set_visible(False)
    bar.ax.tick_params(length=2, pad=2, colors=ink)
    bar.ax.set_title('Unique variants per 1 Mb window', fontsize=8, loc='left', pad=5)

    ax = fig.add_axes([.095, .079, .815, .752])
    ax.spines[:].set_visible(False)
    ax.tick_params(length=0, pad=5, colors=ink)
    ax.set_axisbelow(True)
    ax.grid(axis='x', color='#d9e1e6', linewidth=.5)
    ax.set(xlim=(0, 250), ylim=(len(nuclear) - .5, -.5))
    ax.set_xticks(range(0, 251, 25))
    ax.set_yticks(range(len(nuclear)), nuclear)
    ax.text(-.025, 1.023, 'Chr', transform=ax.transAxes, ha='right', weight='bold')
    ax.text(0, 1.023, 'Position (Mb)', transform=ax.transAxes, weight='bold')
    ax.text(1.065, 1.023, 'Variants', transform=ax.transAxes, ha='right', weight='bold')
    if centromeres:
        ax.text(.49, 1.023, '▼  Centromere', transform=ax.transAxes)
    for y, chrom in enumerate(nuclear):
        counts = bins[chrom]
        edges = np.arange(len(counts) + 1, dtype=float)
        edges[-1] = GRCH38_LENGTHS[chrom] / BIN_BP
        ax.pcolormesh(edges, [y - .30, y + .30], counts[None, :], cmap=cmap, norm=norm)
        if chrom in centromeres:
            midpoint = sum(centromeres[chrom]) / (2 * BIN_BP)
            ax.plot(midpoint, y - .43, 'v', ms=3.6, mew=0, color=ink, clip_on=False)
        n = counts.sum()
        ax.text(1.065, y, f'{n:,}', transform=ax.get_yaxis_transform(),
                ha='right', va='center', color=ink if n else '#768592')
    return fig


def plot_frames(dfs):
    """Normalize chromosome identifiers without copying wide annotation tables."""
    frames = {}
    for name, df in dfs.items():
        if not df.empty:
            frames[name] = df.copy(deep=False)
            frames[name]['chrom'] = df['chrom'].map(normalize_chromosome)
    return frames


def proband_read_depths(dfs, proband_ids):
    """Read sample FORMAT/DP before HTML formatting, once per carrier and variant."""
    from cohort_plots import carrier_calls
    frames = plot_frames(dfs)
    calls = carrier_calls(frames, proband_ids, detailed=False)
    depths = [c.depth for c in calls.values() if c.depth is not None]
    return depths, len(calls) - len(depths)


FIGURE_STYLE = {'font.family': 'DejaVu Sans', 'font.size': 8, 'text.color': '#203344',
                'svg.fonttype': 'none', 'pdf.fonttype': 42}


def save_figure(fig, prefix, pdf=None):
    if pdf is not None:
        pdf.savefig(fig, dpi=600)
    for extension in ('svg', 'pdf', 'png'):
        fig.savefig(f"{prefix}.{extension}", dpi=600)


def plot_read_depths(depths, output_prefix, pdf=None):
    """Plot total read depth for alternate-carrying proband calls."""
    import matplotlib as mpl
    from matplotlib.figure import Figure
    from matplotlib.ticker import MaxNLocator, StrMethodFormatter

    if not depths:
        return
    with mpl.rc_context(FIGURE_STYLE):
        ink = '#203344'
        fig = Figure(figsize=(150 / 25.4, 3.65), facecolor='white')
        fig.text(.055, .91, 'Read depth in probands carrying an alternate allele',
                 weight='bold', fontsize=11)
        median = np.median(depths)
        q1, q3 = np.percentile(depths, [25, 75])
        fig.text(.055, .845, f'{len(depths):,} proband–variant calls     ·     '
                 f'Median {median:,.1f}×     ·     Interquartile range {q1:,.1f}–{q3:,.1f}×')
        ax = fig.add_axes([.145, .165, .815, .605])
        # Integer bin edges keep equal depths together and bound rendering work.
        maximum = max(depths)
        width = maximum // 60 + 1
        edges = np.arange(0, maximum + width + 1, width) - .5
        ax.hist(depths, bins=edges, color='#126b7b', edgecolor='white', linewidth=.35)
        ax.axvline(median, color='#b43716', lw=1.4, ls='--', label='Median')
        ax.legend(frameon=False, loc='lower right', bbox_to_anchor=(1, 1),
                  borderaxespad=0, borderpad=.25)
        ax.set_xlim(edges[0], edges[-1])
        ax.set_xlabel('Read depth (×)', color=ink)
        ax.set_ylabel('Proband–variant calls', color=ink)
        ax.set_axisbelow(True)
        ax.grid(axis='y', color='#dce5eb', linewidth=.6)
        ax.spines[['top', 'right']].set_visible(False)
        ax.spines[['bottom', 'left']].set_color('#8194a2')
        ax.tick_params(colors=ink)
        for axis in (ax.xaxis, ax.yaxis):
            axis.set_major_locator(MaxNLocator(nbins=6, integer=True))
            axis.set_major_formatter(StrMethodFormatter('{x:,.0f}'))
        save_figure(fig, f'{output_prefix}_read_depth', pdf)


def plot_variant_ideogram(variant_df, output_prefix, pdf=None):
    """Export a double-column GRCh38 density figure."""
    import matplotlib as mpl

    bins, skipped = variant_density(variant_df)
    total = int(sum(values.sum() for values in bins.values()))
    if total:
        with mpl.rc_context(FIGURE_STYLE):
            fig = draw_ideogram(bins, load_centromeres())
            save_figure(fig, f"{output_prefix}_ideogram", pdf)
    return {'plotted': total, 'skipped': skipped}


def generate_plots(dfs, probands, output_name, mode):
    from contextlib import nullcontext
    import matplotlib as mpl
    from matplotlib.backends.backend_pdf import PdfPages
    from cohort_plots import CATEGORIES, QC, CHAR, VARIANT, additional_figures, carrier_calls

    frames = plot_frames(dfs)
    if not frames:
        print(f"No variants available for {output_name}")
        return
    all_plots = mode == 'all'
    calls = carrier_calls(frames, probands, detailed=all_plots)
    depths = [c.depth for c in calls.values() if c.depth is not None]
    print(f"Read depth: {len(depths)} alternate-carrying proband calls with DP, "
          f"{len(calls) - len(depths)} without usable DP")
    variants = pd.concat([df[VARIANT] for df in frames.values()], ignore_index=True)
    depth_prefix = location_prefix = output_name
    book = nullcontext()
    if all_plots:
        root = Path(f'{output_name}_plots')
        for subdir in CATEGORIES:
            (root / subdir).mkdir(parents=True, exist_ok=True)
        depth_prefix = root / QC / Path(output_name).name
        location_prefix = root / CHAR / Path(output_name).name
        book = PdfPages(root / f'{Path(output_name).name}_visualisations.pdf')
    with mpl.rc_context(FIGURE_STYLE), book as pdf:
        result = plot_variant_ideogram(variants, location_prefix, pdf)
        duplicates = len(variants) - result['plotted'] - result['skipped']
        print(f"Ideogram: {len(variants)} rows, {result['plotted']} unique variants, "
              f"{duplicates} duplicate rows, {result['skipped']} skipped")
        if depths:
            plot_read_depths(depths, depth_prefix, pdf)
        else:
            print("No read depth histogram generated for this report.")
        if all_plots:
            for folder, name, fig in additional_figures(frames, calls, probands):
                if fig is not None:
                    save_figure(fig, root / folder / name, pdf)
            print(f"Generated {pdf.get_pagecount()} figures in {root}")


def main():
    ''' Parsing arguments and declaring global variables '''
    global ped_file_df, probands_list, male_probands_list, go_enrichments_df
    parser = argparse.ArgumentParser(description="Process VASE Excel reports and generate reports.")
    parser.add_argument("--input", required=True, help="Comma-separated paths to input VASE report Excel files")
    parser.add_argument("--output", metavar="OUTPUT_DIR", help="Directory for generated files (defaults to the current directory)")
    parser.add_argument("--panel", required=False, action='store_true', default=None, help="Flag to ")
    parser.add_argument("--panel_path", required=False, default=None, help="Path to the gene panel list (optional)")
    parser.add_argument("--undiagnosed", required=False, help="Path to the undiagnosed family IDs list, same as the family IDs from the associated PED file (optional)")
    parser.add_argument("--go_scores", required=False, help="Path to GO enrichment scores TSV file (optional; see gitlab README)")
    parser.add_argument("--make_go_enrichments", metavar="INPUT_TSV", help="Generate GO enrichment scores from this gene/proband count TSV using the bundled GO data")
    parser.add_argument("--ped", required=True, help="Comma-separated PED paths, in the same order as --input")
    parser.add_argument("--plots", choices=("none", "basic", "all"), default="basic",
                        help="none disables figures, basic draws density and read depth (default), all adds cohort figures and a combined PDF")
    parser.add_argument("--no-reports", action="store_true",
                        help="Generate figures only, skipping HTML, Excel and TSV reports")
    args = parser.parse_args()
    if args.no_reports and args.plots == "none":
        parser.error("--no-reports and --plots none are mutually exclusive")

    if args.go_scores and args.make_go_enrichments:
        parser.error("--go_scores and --make_go_enrichments cannot be used together")

    try:
        input_files = parse_path_list(args.input, "--input")
        ped_files = parse_path_list(args.ped, "--ped")
        output_names = build_output_names(input_files, args.output)
    except ValueError as error:
        parser.error(str(error))
    if len(input_files) != len(ped_files):
        parser.error(
            f"--input has {len(input_files)} file(s), but --ped has {len(ped_files)}; "
            "provide one PED file for each input in the same order"
        )
    if args.output:
        Path(args.output).mkdir(parents=True, exist_ok=True)
    intersection_filenames = [Path(input_file).name for input_file in input_files]
    if len(intersection_filenames) != len(set(intersection_filenames)):
        parser.error("Input files must have unique filenames to create n_isec_<filename> columns")

    if not args.no_reports and args.make_go_enrichments:
        with tempfile.TemporaryDirectory() as temp_dir:
            go_scores_path = Path(temp_dir) / "go_scores.tsv"
            make_go_script = Path(__file__).resolve().with_name("make_go_enrichments.py")
            subprocess.run(
                [
                    sys.executable,
                    str(make_go_script),
                    "--input",
                    args.make_go_enrichments,
                    "--output",
                    str(go_scores_path),
                ],
                check=True,
            )
            go_enrichments_df = pd.read_csv(go_scores_path, sep='\t')
    elif not args.no_reports and args.go_scores:
        go_enrichments_df = pd.read_csv(args.go_scores, sep='\t')

    panel = args.panel
    panel_file = args.panel_path
    if not args.no_reports and args.undiagnosed:
        with open(args.undiagnosed, 'r') as f:
            undiagnosed_ids = [line.strip() for line in f if line.strip()]
    else:
        undiagnosed_ids = []

    ''' Gene panel processing '''
    if args.panel and args.panel_path:
        parser.error("Cannot use both --panel and --panel_path. Use --panel to filter by default gene panel or provide a custom panel with --panel_path.")

    # read panel file into list where each line is a gene
    if panel_file:
        with open(panel_file, 'r') as f:
            gene_panel = [line.strip() for line in f if line.strip()]
    elif panel:
        gene_panel = [
        'AIMP2', 'ANKLE2', 'ANKRD11', 'AP2S1', 'ARCN1', 'ASPM', 'ASXL3', 'ATR', 'ATRIP', 'ATRX', 
        'BLM', 'BUB1', 'CASC5', 'CASK', 'CDC45', 'CDC6', 'CDK5RAP2', 'CDKL5', 'CDKN1C', 'CDT1', 'CDK4',
        'CENPE', 'CENPF', 'CENPH', 'CENPJ', 'CEP135', 'CEP152', 'CEP192', 'CEP63', 'CIT', 'CREBBP', 'COG4', 'CRNKL1', 'CTNNB1', 'DBF4', 'DCHS1',
        'DDX11', 'DNA2', 'DNMT3A', 'DONSON', 'DPP6', 'DYRK1A', 'EED', 'EP300', 'ERCC5', 'ERCC6L',
        'ERCC6', 'ERCC8', 'ESCO2', 'EZH2', 'FANCD2', 'FOXG1', 'GMNN', 'IGF1', 'IGF1R', 'HMGA2', 'HUWE1', 'INCENP',
        'KAT6B', 'KIF11', 'KMT2A', 'KMT2D', 'KNTC1', 'KNL1', 'LARP7', 'LIG4', 'LMNB1', 'LMNB2', 'MCM4', 'MCM5', 'MCM3', 'MCM7', 'MCPH1', 
        'MED12', 'METTL5', 'MRE11A', 'MYCN', 'NARS', 'NBN', 'NCAPD2', 'NCAPD3', 'NCAPH', 'NDE1', 'NCAPG2', 'NDC80', 'NDE1', 'NIPBL', 'NSD1',
        'NSUN2', 'ORC1', 'ORC4', 'ORC6', 'PAK3', 'PCNT', 'PHC1', 'PHGDH', 'PIK3R1', 'PAPSS2',
        'PLK4', 'PNKP', 'POC1A', 'POLA1', 'POLE', 'PRIM1', 'PRPS1', 'RAD50', 'RAD51', 'RBBP8', 'RAC1',
        'RBM10', 'RECQL4', 'RNU4ATAC', 'RTTN', 'SETD2', 'SMARCA4', 'SMARCAL1', 'SRCAP', 'STIL', 'SMC5', 'SMPD4', 'SOX5', 
        'TELO2', 'TMEM137', 'TCF4', 'TONSL', 'TOP3A', 'TRAIP', 'TRIO', 'TSEN54', 'TUBG1', 'TUBGCP6', 'VPS13B', 'WDR4', 
        'WDR62', 'WHSC1', 'XRCC1', 'XRCC4', 'ZNF335', 'TEDC1', 'KMD6A', 'PTPN11'
    ]

    prepared_reports = []
    for input_file, ped_file, output_name in zip(input_files, ped_files, output_names):
        ped_file_df = pd.read_csv(
            ped_file,
            sep='\t',
            header=None,
            dtype={'individual_id': str},
            names=['family_id', 'individual_id', 'father_id', 'mother_id', 'sex', 'affected'],
        )
        probands_list = ped_file_df[ped_file_df['affected'] == 2]['individual_id'].tolist()
        male_probands_list = ped_file_df[
            (ped_file_df['affected'] == 2) & (ped_file_df['sex'] == 1)
        ]['individual_id'].tolist()
        proband_ids = set(probands_list)

        dfs = load_and_process_vase_report(input_file)
        if dfs is None:
            parser.error(f"Could not load input report: {input_file}")

        if panel or panel_file:
            for sheet_name, df in dfs.items():
                dfs[sheet_name] = df[df['SYMBOL'].isin(gene_panel)]

        if args.plots != 'none':
            generate_plots(dfs, proband_ids, output_name, args.plots)
        if args.no_reports:
            continue

        for sheet_name, df in dfs.items():
            dfs[sheet_name] = df.groupby(['chrom', 'pos', 'ref', 'alts'], as_index=False).agg(
                lambda x: ','.join(sorted(set(x.dropna()))) if x.name == 'INHERITANCE' else (x.iloc[0] if x.notnull().any() else None)
            )
            dfs[sheet_name] = process_df(dfs[sheet_name], proband_ids)

        prepared_reports.append({
            'input_file': input_file,
            'output_name': output_name,
            'ped_file_df': ped_file_df,
            'probands_list': probands_list,
            'male_probands_list': male_probands_list,
            'dfs': dfs,
            'gene_variants': get_gene_variant_sets(dfs),
        })

    for report_index, report in enumerate(prepared_reports):
        input_file = report['input_file']
        output_name = report['output_name']
        ped_file_df = report['ped_file_df']
        probands_list = report['probands_list']
        male_probands_list = report['male_probands_list']
        proband_ids = set(probands_list)
        dfs = report['dfs']
        output_file = output_name + '_report.html'
        per_gene_sheets = output_name + '_per_gene.xlsx'
        per_gene_html = output_name + '_per_gene.html'
        stats_file = output_name + '_stats.tsv'

        comparison_variants = {
            intersection_filenames[index]: other_report['gene_variants']
            for index, other_report in enumerate(prepared_reports)
            if index != report_index
        }
        intersection_counts = get_intersection_counts(
            report['gene_variants'], comparison_variants
        )

        family_sections = [
            (sheet_name, generate_html_table_section(df, sheet_name))
            for sheet_name, df in dfs.items()
        ]
        report_samples_by_family = get_report_samples_by_family(dfs, ped_file_df)

        print(f"Generating HTML report for {input_file}...")
        generate_html_report(family_sections, output_file, per_gene_html)

        print(f"Generating per-gene statistics spreadsheet for {input_file}...")
        concatenated_df, per_gene_df, concatenated_undiagnosed_df, undiagnosed_per_gene_df = generate_per_gene_df(
            dfs, undiagnosed_ids, per_gene_sheets, intersection_counts
        )
        
        write_cohort_stats(ped_file_df, report_samples_by_family, concatenated_df, stats_file)
        print(f"Cohort statistics saved to {stats_file}")

        print(f"Generating per-gene HTML report for {input_file}...")
        gene_sections = []
        if not concatenated_df.empty and 'Gene' in concatenated_df.columns:
            for gene in concatenated_df['Gene'].dropna().unique():
                if gene == '':
                    continue
                gene_df = concatenated_df[concatenated_df['Gene'] == gene]
                per_gene_df_line = per_gene_df[per_gene_df['Gene'] == gene]
                if args.undiagnosed:
                    undiagnosed_per_gene_df_line = undiagnosed_per_gene_df[
                        undiagnosed_per_gene_df['Gene'] == gene
                    ]
                else:
                    undiagnosed_per_gene_df_line = None
                table_section = generate_per_gene_html_table_section(
                    gene_df, per_gene_df_line, undiagnosed_per_gene_df_line, gene
                )
                gene_sections.append((gene, table_section))

        generate_per_gene_html(gene_sections, per_gene_html, output_file)

if __name__ == "__main__":
    main()
