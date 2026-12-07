import argparse
import sys
import pandas as pd
import numpy as np
import json
import requests
from scipy.stats import rankdata
import ast
import gzip
from pathlib import Path

data_dir = Path(__file__).resolve().parent / "data"
gene_dict = ast.literal_eval((data_dir / "hs_gene_to_uniprot.json").read_text())


'''
This script makes TSVs with the number of times a go term is found in known MPD disease genes 
scaled by the number of probands where the gene is causative.
Input for this is genes_found_protein_only.tsv, goa_human.gaf (https://current.geneontology.org/annotations/goa_human.gaf.gz), and go.json (https://purl.obolibrary.org/obo/go.json)
'''


''' This section is for helper functions '''

def preload_goa(goa_filepath):
    ''' This function loads the GO annotations (GOA) file into a pd df'''
    with gzip.open(goa_filepath, 'rt', encoding='utf-8') as file:
        filtered_lines = [line for line in file if not line.startswith('!')]
        data = [line.strip().split('\t') for line in filtered_lines]
        data = pd.DataFrame(data[1:])
        return(data)

def preprocess_json(json_file):
    """
    Preprocess the JSON file into a dictionary mapping IDs to their 'lbl' values (ie the terms themselves).
    """
    with open(json_file, 'r') as file:
        data = json.load(file)
    
    id_to_lbl = {}
    for graph in data.get("graphs", []):
        for node in graph.get("nodes", []):
            node_id = node.get("id")
            go_id = node_id.split("/")[-1]
            go_id = go_id.replace("_", ":")
            lbl = node.get("lbl")
            if go_id and lbl:
                id_to_lbl[go_id] = lbl

    return id_to_lbl

def flatten_dict_to_tsv(nested_dict, output_filepath):
    ''' This function converts a nested dict to a TSV file and normalises the enrichment scores with ECDF'''
    
    rows = []
    for outer_key, inner_dict in nested_dict.items():
        row = [outer_key]
        for inner_key in inner_dict:
            row.append(inner_dict[inner_key])
        rows.append(row)
    df = pd.DataFrame(rows, columns=['Key'] + list(next(iter(nested_dict.values())).keys()))
    
    # Calculate percentile ranks for F, P, and C enrichment scores - this is mapping to ECDF
    df['F_enrichment_norm'] = rankdata(df['F_enrichment'], method='min') / len(df)  # Normalized F enrichment
    df['P_enrichment_norm'] = rankdata(df['P_enrichment'], method='min') / len(df)  # Normalized P enrichment
    df['C_enrichment_norm'] = rankdata(df['C_enrichment'], method='min') / len(df)  # Normalized C enrichment

    df.to_csv(output_filepath, sep='\t', index=False)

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


''' This section is for data processing functions '''
# For get_go_terms and translate_go_terms there is an optimized version as well but both are required, the prior for add_go_to_tsv and the latter for make_enrichment_scores_tsv. Different scope of both functions.

def get_go_terms(goa_data, uniprot_id):
    ''' 
    This grabs GO terms for a given uniprot ID from the GOA dataframe. 
    This scope of this function is per uniprot ID, which is why get_go_terms_optimized exists as well. 
    '''

    filtered_data = goa_data[goa_data.iloc[:, 1] == uniprot_id]

    go_f = filtered_data[filtered_data.iloc[:, 8] == "F"]
    go_p = filtered_data[filtered_data.iloc[:, 8] == "P"]
    go_c = filtered_data[filtered_data.iloc[:, 8] == "C"]

    go_f_id = list(set(go_f[4].tolist()))
    go_p_id = list(set(go_p[4].tolist()))
    go_c_id = list(set(go_c[4].tolist()))

    go_dict = {"F": go_f_id, "P": go_p_id, "C": go_c_id}    

    return (go_dict)

def translate_go_terms(goa_dict, go_dict):
    #Translate GO IDs into the actual GO terms
    ''' 
    This grabs GO terms for the corresponding ID from the dataframes. 
    This scope of this function is per uniprot ID, which is why translate_go_terms exists as well. Both are needed. 
    '''
    goa_dict["F_lbl"] = []
    goa_dict["P_lbl"] = []
    goa_dict["C_lbl"] = []
    for key, value in goa_dict.items():
        if key == "F":
            for go_id in value:
                go_lbl = go_dict[go_id]
                goa_dict["F_lbl"].append(go_lbl)
        elif key == "P":
            for go_id in value:
                go_lbl = go_dict[go_id]
                goa_dict["P_lbl"].append(go_lbl)
        elif key == "C":
            for go_id in value:
                go_lbl = go_dict[go_id]
                goa_dict["C_lbl"].append(go_lbl)
    return goa_dict

def add_uniprot_ids(df, gene_dict):
    ''' This function adds a column of uniprot IDs based on the gene symbol in col 0'''
    df[2] = ''
    for index, row in df.iterrows():
        gene_name = row.iloc[0]
        uniprot_id = gene_dict[gene_name] if gene_name in gene_dict else uniprot_from_gene_name(gene_name)
        df.at[index, 2] = uniprot_id
    return df

def get_go_terms_optimized(goa_data):
    ''' 
    This grabs GO IDs for all uniprot IDs. 
    This scope of this function is for multiple uniprot IDs, which is why get_go_terms exists as well. Both are needed. 
    '''
    grouped = goa_data.groupby(goa_data.columns[1])  # Group by UniProt ID (column 1)
    uniprot_go_dict = {}
    for uniprot_id, group in grouped:
        go_f = group[group.iloc[:, 8] == "F"].iloc[:, 4].unique().tolist()
        go_p = group[group.iloc[:, 8] == "P"].iloc[:, 4].unique().tolist()
        go_c = group[group.iloc[:, 8] == "C"].iloc[:, 4].unique().tolist()
        uniprot_go_dict[uniprot_id] = {"F": go_f, "P": go_p, "C": go_c}
    return uniprot_go_dict

def translate_go_terms_optimized(uniprot_go_dict, go_json_data):
    ''' 
    This grabs GO terms for all uniprot IDs. 
    This scope of this function is for multiple uniprot IDs, which is why translate_go_terms exists as well. Both are needed. 
    '''
    for uniprot_id, go_dict in uniprot_go_dict.items():
        for category in ["F", "P", "C"]:
            go_ids = go_dict[category]
            go_labels = [go_json_data.get(go_id, "Unknown") for go_id in go_ids]
            go_dict[f"{category}_lbl"] = go_labels
    return uniprot_go_dict

def get_global_counts(uniprot_go_dict):
    '''
    This function takes the uniprot_go_dict outputted by uniprot_to_go_list_optimized and returns the global frequency of GO terms split by F, P and C.
    '''

    global_counts = {"F": {}, "P": {}, "C": {}}
    uniprot_count = len(uniprot_go_dict)
    for uniprot_id, go_dict in uniprot_go_dict.items():
        for go_lbl, go_list in go_dict.items():
            if go_lbl in ["F", "P", "C"]:
                for go_id in go_list:
                    if go_id in global_counts[go_lbl]:
                        global_counts[go_lbl][go_id] += 1
                    else:
                        global_counts[go_lbl][go_id] = 1

    # Normalise the counts by the number of genes
    for go_lbl in global_counts.keys():
        for go_id in global_counts[go_lbl].keys():
            global_counts[go_lbl][go_id] = global_counts[go_lbl][go_id] / uniprot_count

    return global_counts

def get_go_scaled_count(score_df, go_id_list, global_freqs, go_set):

    '''
    This function takes a GO ID, gets the score from the score_df.
    '''

    cumulative_score = 0
    for go_id in go_id_list:
        row = score_df[score_df.iloc[:, 0] == go_id]
        if not row.empty:
            scaled_count_value = row['Count'].iloc[0]
            background_freq = global_freqs[go_set][go_id]
            weighted_score = scaled_count_value / background_freq
        elif row.empty:
            weighted_score = 0
        cumulative_score += weighted_score

    return cumulative_score



''' This section is for main functions '''

def make_enrichment_scores_tsv(F_data, P_data, C_data, output_filepath, goa_filepath, go_json_filepath):
    # This needs to iterate through all genes in GO
    goa_data = preload_goa(goa_filepath)
    go_json_data = preprocess_json(go_json_filepath)
    uniprot_go_dict = get_go_terms_optimized(goa_data)
    uniprot_go_dict = translate_go_terms_optimized(uniprot_go_dict, go_json_data)
    global_freqs = get_global_counts(uniprot_go_dict)

    print("Calculating GO term similarity scores...")
    # Iterate through each uniprot_id in the dictionary and calculate the enrichment score for each of P, F, C

    for index, key in enumerate(uniprot_go_dict.keys()):  # Iterate through all uniprot IDs in GO
        for go_lbl, go_id_list in uniprot_go_dict[key].items(): # Iterate through all GO terms for the uniprot ID
            num_go_terms = len(go_id_list)
            if go_lbl == "F":
                score = get_go_scaled_count(F_data, go_id_list, global_freqs, "F")
                if num_go_terms > 0:
                    F_enrichment = score / num_go_terms
                else:
                    F_enrichment = 0    
            elif go_lbl == "P":
                score = get_go_scaled_count(P_data, go_id_list, global_freqs, "P")
                if num_go_terms > 0:
                    P_enrichment = score / num_go_terms
                else:
                    P_enrichment = 0
            elif go_lbl == "C":
                score = get_go_scaled_count(C_data, go_id_list, global_freqs, "C")
                if num_go_terms > 0:
                    C_enrichment = score / num_go_terms
                else:
                    C_enrichment = 0
        uniprot_go_dict[key]["F_enrichment"] = F_enrichment
        uniprot_go_dict[key]["P_enrichment"] = P_enrichment
        uniprot_go_dict[key]["C_enrichment"] = C_enrichment
    
    # Flatten the dictionary to a TSV
    flatten_dict_to_tsv(uniprot_go_dict, output_filepath)

    return(print(f"Saved enrichment scores to {output_filepath}"))
  
def add_go_to_tsv(goa_filepath, gene_proband_df, go_json_filepath, output_file):

    print("Calculating per-GO term weights...")

    # Iterate over the tsv file and add the GO terms to the last columns
    goa_data = preload_goa(goa_filepath)
    go_json_data = preprocess_json(go_json_filepath)
    
    # Iterate through each row in the DataFrame
    for index, row in gene_proband_df.iterrows():
        uniprot_id = row[2] 

        # Get the GO terms dictionary for the current uniprot_id
        goa_dict = get_go_terms(goa_data, uniprot_id)
        
        # Translate the GO terms into labels using the provided function
        translated_go_terms_dict = translate_go_terms(goa_dict, go_json_data)
        
        # Extract values for the keys "F", "P", "C", "F_lbl", "P_lbl", "C_lbl"
        gene_proband_df.at[index, 'F'] = str(translated_go_terms_dict["F"])
        gene_proband_df.at[index, 'P'] = str(translated_go_terms_dict["P"])
        gene_proband_df.at[index, 'C'] = str(translated_go_terms_dict["C"])
        gene_proband_df.at[index, 'F_lbl'] = str(translated_go_terms_dict["F_lbl"])
        gene_proband_df.at[index, 'P_lbl'] = str(translated_go_terms_dict["P_lbl"])
        gene_proband_df.at[index, 'C_lbl'] = str(translated_go_terms_dict["C_lbl"])

    F_counts = {}
    P_counts = {}
    C_counts = {}
    for index, row in gene_proband_df.iterrows():
        F = row['F']
        P = row['P']
        C = row['C']
        n_probands = row[1]
        F = F.replace("[", "").replace("]", "").replace("'", "").split(", ")
        P = P.replace("[", "").replace("]", "").replace("'", "").split(", ")
        C = C.replace("[", "").replace("]", "").replace("'", "").split(", ")
        ## This is when its weighted by the number of probands with the variant in that gene, make it +=1 for just per gene
        for go_id in F:
            if go_id in F_counts:
                F_counts[go_id] += n_probands
            else:
                F_counts[go_id] = n_probands
        for go_id in P:
            if go_id in P_counts:
                P_counts[go_id] += n_probands
            else:
                P_counts[go_id] = n_probands
        for go_id in C:
            if go_id in C_counts:
                C_counts[go_id] += n_probands
            else:
                C_counts[go_id] = n_probands
    

    ## Make the summed counts into a DataFrame
    F_counts_df = pd.DataFrame(list(F_counts.items()), columns = ['GO_ID', 'Count'])
    F_new_column_values = F_counts_df.iloc[:, 0].map(go_json_data)
    F_counts_df.insert(1, 'GO_Term', F_new_column_values)

    P_counts_df = pd.DataFrame(list(P_counts.items()), columns = ['GO_ID', 'Count'])
    P_new_column_values = P_counts_df.iloc[:, 0].map(go_json_data)
    P_counts_df.insert(1, 'GO_Term', P_new_column_values)

    C_counts_df = pd.DataFrame(list(C_counts.items()), columns = ['GO_ID', 'Count'])
    C_new_column_values = C_counts_df.iloc[:, 0].map(go_json_data)
    C_counts_df.insert(1, 'GO_Term', C_new_column_values)

    return F_counts_df, P_counts_df, C_counts_df


def main():
    # Set up argument parser
    parser = argparse.ArgumentParser(description="Process gnomAD data and convert a semicolon-delimited string into a dictionary.")
    parser.add_argument("--input", type=str, help="Path to genes_found_protein_only.tsv input file.")
    parser.add_argument("--output", type=str, help="Path to output.")
    parser.add_argument("--goa", type=str, default=str(data_dir / "goa_human.gaf.gz"), help="Path to the GO annotations file.")
    parser.add_argument("--go", type=str, default=str(data_dir / "go.json"), help="Path to the GO terms JSON file.")

    
    # Parse the arguments
    args = parser.parse_args()
    global gene_dict
    gene_proband_df = pd.read_csv(args.input, sep='\t', header=None)
    gene_proband_uniprot_df = add_uniprot_ids(gene_proband_df, gene_dict)
    F_counts_df, P_counts_df, C_counts_df = add_go_to_tsv(args.goa, gene_proband_uniprot_df, args.go, args.output)

    make_enrichment_scores_tsv(F_counts_df, P_counts_df, C_counts_df, args.output, args.goa, args.go)
 
if __name__ == "__main__":
    main()