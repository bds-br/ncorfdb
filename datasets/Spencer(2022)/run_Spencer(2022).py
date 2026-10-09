import pandas as pd
import os
import sys
import re
from Bio import SeqIO

# Adding the ../../util folder
project_root = os.path.abspath(os.path.join(os.path.dirname(__file__), '..', '..'))
if project_root not in sys.path:
    sys.path.insert(0, project_root)
from util.util import download_and_unzip

# --- Configuration ---
# Paths
path_dataset = 'dataset'
path_result = '../../metadata/'
#autor é o nome do diretório
autor=os.path.basename(os.path.dirname(os.path.abspath(__file__)))
os.makedirs(path_dataset, exist_ok=True)
os.makedirs(path_result, exist_ok=True)

from util.util import Logger
logger = Logger("logs/saida.log")
logger.log(f"Iniciando execução {autor}")

#Download do dataset original ZIP
#zip_url = 'https://www.science.org/doi/suppl/10.1126/science.ado6670/suppl_file/science.ado6670_data_s1_to_s4.zip'
#download_and_unzip(path_dataset, zip_url,'https://www.science.org/doi/10.1126/science.ado6670')

#Dataset file name

# Get a list of all files in the directory
files_in_directory = os.listdir(path_dataset)

# Filter for .txt files
txt_files = [f for f in files_in_directory if f.endswith('.txt')]

print(f"Found {len(txt_files)} .txt files in '{path_dataset}':")

# List of files identified as FASTA
fasta_files = ['SPENCER_Transcript_sequence.txt', 'SPENCER_ORF_sequence.txt', 'SPENCER_ORF_protein_sequence.txt']

# Iterate through each .txt file and load it into a DataFrame
for filename in txt_files:
    full_path = os.path.join(path_dataset, filename)

    # Generate DataFrame name from filename (e.g., 'SPENCER_Peptide_info.txt' -> 'df_SPENCER_Peptide_info')
    df_name = 'df_' + filename.replace('.txt', '')

    if filename in fasta_files:
        try:
            # Handle FASTA files: parse into header and sequence columns
            sequences = {}
            current_header = None
            with open(full_path, 'r') as f:
                for line in f:
                    line = line.strip()
                    if line.startswith('>'):
                        current_header = line[1:] # Remove '>'
                        sequences[current_header] = ''
                    elif current_header:
                        sequences[current_header] += line

            # Convert to DataFrame
            df = pd.DataFrame(list(sequences.items()), columns=['header', 'sequence'])
            globals()[df_name] = df # Assign the DataFrame to a dynamically named variable

            print(f"\nSuccessfully loaded FASTA file '{filename}' into DataFrame '{df_name}'. First 5 rows:")

        except Exception as e:
            print(f"\nError loading FASTA file '{filename}': {e}")
    else:
        try:
            # Handle regular tab-separated files
            df = pd.read_csv(full_path, sep='\t')
            globals()[df_name] = df # Assign the DataFrame to a dynamically named variable

            print(f"\nSuccessfully loaded tabular file '{filename}' into DataFrame '{df_name}'. First 5 rows:")
        except Exception as e:
            print(f"\nError loading tabular file '{filename}': {e}")

df_SPENCER_ORF_protein_sequence = df_SPENCER_ORF_protein_sequence.rename(columns={'header': 'orf_id'})
df_SPENCER_ORF_protein_sequence = df_SPENCER_ORF_protein_sequence.rename(columns={'sequence': 'aa_orf_sequence'})

df_SPENCER_ORF_sequence = df_SPENCER_ORF_sequence.rename(columns={'header': 'orf_id'})
df_SPENCER_ORF_sequence = df_SPENCER_ORF_sequence.rename(columns={'sequence': 'nt_orf_sequence'})

df_SPENCER_ORF_info = df_SPENCER_ORF_info.rename(columns={'associated_transcript_id': 'transcript_id'})


df_SPENCER_ORF_info = df_SPENCER_ORF_info[['orf_id', 'transcript_id', 'ORF_start', 'ORF_end', 'associated_peptide_id']]
df_SPENCER_Transcript_info = df_SPENCER_Transcript_info[['transcript_id', 'rnacentral_id','transcript_length(nt)','rna_type','chromosome','strand','start_position','end_position']]

# Perform merges using the pre-suffixed dataframes
df_spencer = pd.merge(df_SPENCER_ORF_info, df_SPENCER_ORF_protein_sequence, on='orf_id', how='outer')
df_spencer = pd.merge(df_spencer, df_SPENCER_ORF_sequence, on='orf_id', how='outer')
df_spencer = pd.merge(df_spencer, df_SPENCER_Transcript_info, on='transcript_id', how='outer')

# 1. Prepare df_spencer for exploding associated_peptide_id
# Select relevant columns and ensure orf_id is preserved for grouping later
df_temp_peptide_links = df_spencer[['orf_id', 'associated_peptide_id']].copy()

# Handle NaN values and split the string into a list of peptide IDs
# Using .fillna('') to treat NaN as empty strings before splitting
df_temp_peptide_links['associated_peptide_id'] = \
    df_temp_peptide_links['associated_peptide_id'].fillna('').astype(str).str.split(',')

# Explode the list of peptide IDs into separate rows
df_exploded_peptides = df_temp_peptide_links.explode('associated_peptide_id')

# Clean up any whitespace from the peptide IDs after splitting
df_exploded_peptides['associated_peptide_id'] = \
    df_exploded_peptides['associated_peptide_id'].str.strip()

# Remove rows where peptide_id is empty after splitting/cleaning
df_exploded_peptides = df_exploded_peptides[
    df_exploded_peptides['associated_peptide_id'] != ''
].copy()

# Rename the column to 'peptide_id' for merging with df_SPENCER_Peptide_info
df_exploded_peptides.rename(columns={'associated_peptide_id': 'peptide_id'}, inplace=True)

# 2. Select necessary columns from df_SPENCER_Peptide_info
peptide_info_cols = ['peptide_id', 'cancer_type', 'cancer_subtype', 'tissue_type', 'validation_method','immunogenicity','simultaneous_expression','expression_group']
df_peptide_details = df_SPENCER_Peptide_info[peptide_info_cols].copy()


standardized_evidence_map = {
    'MS': 'MS',
    'Ribo-seq': 'Ribo-seq',
    'Ribosome_profiling': 'Ribo-seq',
    'Ribosome profiling': 'Ribo-seq',
    'ribosome profiling': 'Ribo-seq',
    'NAN': '',
    'sORF.org_record': 'Databases',
    'SmProt_literiture_mining': 'Literature',
    'smprot_low_throughput': 'Databases',
    'Database': 'Databases',
    'Liquid_chromatography-tandem_mass_spectrometry_(LC-MS/MS)': 'MS',
    'aetsa': 'MS',
}

def get_evidence(value):
    if pd.isna(value):
        return ''

    # Converte para string e remove espaços/separadores extras
    value = str(value).strip()

    # Divide tanto por vírgula quanto por ;
    methods = [
        x.strip()
        for x in re.split(r'[;,]', value)
        if x.strip()
    ]

    evidences = []

    for method in methods:
        evidence = standardized_evidence_map.get(method, '')
        if evidence:
            evidences.append(evidence)

    # Remove duplicados mantendo a ordem
    evidences = list(dict.fromkeys(evidences))

    return ';'.join(evidences)


df_peptide_details['evidence'] = (
    df_peptide_details['validation_method']
    .apply(get_evidence)
)

# 3. Merge exploded peptide IDs with their details
df_merged_peptide_details = pd.merge(
    df_exploded_peptides,
    df_peptide_details,
    on='peptide_id',
    how='left' # Use left merge to keep all orf_id-peptide_id links
)


# 4. Aggregate the results back by orf_id
# For each orf_id, collect unique values from the peptide detail columns
# Use .dropna() before unique() to avoid aggregating NaN as a string
agg_funcs = {
    'cancer_type': lambda x: ';'.join(x.dropna().unique()),
    'cancer_subtype': lambda x: ';'.join(x.dropna().unique()),
    'tissue_type': lambda x: ';'.join(x.dropna().unique()),
    'validation_method': lambda x: ';'.join(x.dropna().unique()),
    'evidence': lambda x: ';'.join(x.dropna().unique()),
    'immunogenicity': lambda x: ';'.join(x.dropna().unique()),
    'simultaneous_expression': lambda x: ';'.join(x.dropna().unique()),
    'expression_group': lambda x: ';'.join(x.dropna().unique()),
}

df_aggregated_peptide_info = df_merged_peptide_details.groupby('orf_id').agg(agg_funcs)

# Clean up empty strings that resulted from aggregation (e.g., if a group had only NaNs)
for col in df_aggregated_peptide_info.columns:
    df_aggregated_peptide_info[col] = df_aggregated_peptide_info[col].apply(lambda x: x if x != '' else None)


# 5. Final merge into df_spencer
# Use left merge to add these new columns to the existing df_spencer
df_spencer = pd.merge(
    df_spencer,
    df_aggregated_peptide_info,
    on='orf_id',
    how='left'
)

df_spencer['Start'] = df_spencer['ORF_start'].astype(float) + df_spencer['start_position'].astype(float)
df_spencer['End'] = df_spencer['ORF_end'].astype(float) + df_spencer['end_position'].astype(float)

df_spencer = df_spencer.drop(columns=['ORF_start', 'start_position', 'ORF_end', 'end_position'])

pd_dataset=df_spencer

#include reference columns
pd_dataset["DOI"] = "https://doi.org/10.1093/nar/gkab822"
pd_dataset["paper_title"] = "SPENCER: a comprehensive database for small peptides encoded by noncoding RNAs in cancer patients"
pd_dataset["paper_link"] = "https://academic.oup.com/nar/article/50/D1/D1373/6376023"
pd_dataset["paper_citation"] = "Spencer (2022)"

rename_columns = {
    'rna_type': 'original_orf_type',
    'immunogenicity': 'gene_biotype',
    'chromosome': 'Chr',
    'strand': 'Strand',
    'transcript_length(nt)': 'nt_transcript_length',
    'nt_orf_sequence': 'nt_orf_sequence',
    'sequence': 'aa_orf_sequence',
    'associated_transcript_id': 'transcript_id',
    'description': 'coding_or_non_coding ',
    'rnacentral_id': 'rnacentral_id',
    'associated_gene_id': 'gene_id',
    'related_gene_name': 'gene_name',
    'cancer_type': 'disease_original',
    'cancer_subtype': 'disease_subtype',
    'tissue_type': 'tissue_or_cell',
    'expression_group': 'expression_group',
    'validation_method': 'original_evidence'
}

pd_dataset.rename(columns=rename_columns, inplace=True)
pd_dataset['disease'] = pd_dataset['disease_original'].copy()
#pd_dataset['original_evidence'] = pd_dataset['evidence'].copy()
pd_dataset['original_orf_type'] = pd_dataset['original_orf_type'].copy()

standardized_orf_type_map = {
    'lncRNA': 'LncRNA-ORF',
    'misc-RNA': 'ncRNA-ORF',
    'rRNA': 'ncRNA-ORF',
    'sRNA': 'ncRNA-ORF',
    'snRNA': 'ncRNA-ORF',
    'NAN': pd.NA,
}

pd_dataset['orf_type'] = pd_dataset['original_orf_type'].replace(standardized_orf_type_map)
pd_dataset['orf_type'] = pd_dataset['orf_type'].fillna('No ORF Type')


df_result=pd_dataset


def process_evidence(evidence_string):
    if pd.isna(evidence_string) or evidence_string == 'No Evidence':
        return 'No Evidence'

    # Divide por ';', remove espaços e itens vazios
    split_values = [
        item.strip()
        for item in str(evidence_string).split(';')
        if item.strip()
    ]

    # Remove duplicados e ordena
    split_values = sorted(set(split_values))

    return ';'.join(split_values)



# Convert the 'evidence' column to object type if it's categorical, to ensure string methods work
df_result['evidence'] = df_result['evidence'].astype(object).apply(process_evidence)

semicolon_columns = [
    'disease_original',
    'disease_subtype',
    'tissue_or_cell',
    'original_evidence',
    'evidence',
    'gene_biotype',
    'simultaneous_expression',
    'expression_group',
]

for col in semicolon_columns:
    if col in df_result.columns:
        df_result[col] = df_result[col].apply(
            lambda x: ';'.join(
                item.strip()
                for item in str(x).split(';')
                if item.strip()
            ) if pd.notna(x) else x
        )   

####################################################################################
## Standardize dataframe
####################################################################################
if 'nt_orf_sequence' in df_result.columns:
    df_result['start_codon'] = df_result['nt_orf_sequence'].apply(lambda x: str(x)[:3].upper() if pd.notna(x) and len(str(x)) >= 3 else pd.NA)
    df_result['start_codon'] = df_result['start_codon'].astype('category')

df_result['aa_orf_sequence'] = df_result['aa_orf_sequence'].astype(str).str.upper()
df_result['aa_orf_sequence'] = df_result['aa_orf_sequence'].astype(str).str.replace('*', '', regex=False)

if 'start_codon' in df_result.columns:
    df_result['start_codon'] = df_result['start_codon'].str.upper()

df_result['evidence'] = df_result['evidence'].replace('nan', 'No Evidence').astype(object).fillna('No Evidence').astype('category')

df_result['orf_type'] = df_result['orf_type'].replace('nan', 'No ORF Type').astype(object).fillna('No ORF Type').astype('category')

if 'orf_subtype' in df_result.columns:
    df_result['orf_subtype'] = df_result['orf_subtype'].astype(object).replace('nan', 'No Subtype').fillna('No Subtype')
else:
    df_result['orf_subtype']='No Subtype'

def get_anotation_score(evidence_string):
    if pd.isna(evidence_string) or evidence_string == 'No Evidence':
        return 'No Evidence'

    # Split the evidence string into individual evidences
    evidences = [e.strip() for e in evidence_string.split(';') if e.strip()]

    # Rule 1: Experimental
    experimental_keywords = ['MS', 'MS-HLA', 'CRISPR', 'Proteomics']
    if any(keyword in evidences for keyword in experimental_keywords):
        return 'Experimental'

    # Rule 2: Translational Evidence
    translational_keywords = ['Ribo-seq']
    if any(keyword in evidences for keyword in translational_keywords):
        return 'Translational Evidence'

    # Rule 3: Literature
    literature_keywords = ['Literature', 'Databases']
    if any(keyword in evidences for keyword in literature_keywords):
        return 'Literature'

    # Rule 4: Computational
    computational_keywords = ['Computer Predictions']
    if any(keyword in evidences for keyword in computational_keywords):
        return 'Computational'
    print(evidence_string)
    return evidence_string  # Fallback for any unclassified evidence

df_result['anotation_score'] = df_result['evidence'].apply(get_anotation_score)
df_result['anotation_score'] = df_result['anotation_score'].astype('category')

print("The 'anotation_score' column has been created.")


# Convert back to category after processing, if desired, to save memory
df_result['evidence'] = df_result['evidence'].astype('category')

print("The 'evidence' column has been processed, sorted, and updated.")

df_result['aa_orf_length'] = df_result['aa_orf_sequence'].apply(lambda x: len(str(x)) if pd.notna(x) else '')
if 'nt_orf_sequence' in df_result.columns:
    df_result['nt_transcript_length'] = df_result['nt_orf_sequence'].apply(lambda x: len(str(x)) if pd.notna(x) else '')
else:
    df_result['nt_transcript_length'] = ''



####################################################################################
## Salve dataframe
####################################################################################
output_filename = f"{autor}.txt"
output_path = os.path.join(path_result, output_filename)
print(f"Saving processed data to {output_path}...")
df_result.to_csv(output_path, sep=',', index=False)
print("Done.")
