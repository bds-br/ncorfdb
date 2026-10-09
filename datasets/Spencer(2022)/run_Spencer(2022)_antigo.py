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


logger.log(f"Abriando arquivos")

#Dataset file name
dataset='SPENCER_dataset.csv' 
dataset=os.path.join(path_dataset, dataset)

#read the file (excel, csv or txt)
pd_dataset = pd.read_csv(dataset, sep='\t',dtype=str)
pd_dataset["orf_type"]=pd_dataset["orf_subtype"]
pd_dataset["orf_subtype"]=pd_dataset["orf_subtype_category"]
pd_dataset["orf_type"] = pd_dataset["orf_type"].replace("lncRNA", "LncRNA-ORF")
del pd_dataset["orf_subtype_category"]

#include reference columns
pd_dataset["DOI"] = "https://doi.org/10.1093/nar/gkab822"
pd_dataset["paper_title"] = "SPENCER: a comprehensive database for small peptides encoded by noncoding RNAs in cancer patients"
pd_dataset["paper_link"] = "https://academic.oup.com/nar/article/50/D1/D1373/6376023"
pd_dataset["paper_citation"] = "Spencer (2022)"



pd_dataset.rename(columns={'immunogenicity': 'gene_biotype'}, inplace=True)


df_result=pd_dataset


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

def process_evidence(evidence_string):
    if pd.isna(evidence_string) or evidence_string == 'No Evidence':
        return 'No Evidence'

    # Split by semicolon, clean up whitespace, sort, and join back
    # Ensure each item is stripped of leading/trailing whitespace
    split_values = [item.strip() for item in str(evidence_string).split(';')]
    split_values = sorted(list(set(split_values))) # Use set to remove duplicates before sorting
    return ';'.join(split_values)

# Convert the 'evidence' column to object type if it's categorical, to ensure string methods work
df_result['evidence'] = df_result['evidence'].astype(object).apply(process_evidence)

# Convert back to category after processing, if desired, to save memory
df_result['evidence'] = df_result['evidence'].astype('category')

print("The 'evidence' column has been processed, sorted, and updated.")

df_result['aa_orf_length'] = df_result['aa_orf_sequence'].apply(lambda x: len(str(x)) if pd.notna(x) else '')
if 'nt_orf_sequence' in df_result.columns:
    df_result['nt_transcript_length'] = df_result['nt_orf_sequence'].apply(lambda x: len(str(x)) if pd.notna(x) else '')
else:
    df_result['nt_transcript_length'] = ''


df_result['gene_biotype'] = df_result['coding_or_non_coding']

df_result['original_orf_id'] = df_result['datasource_id']

df_result.drop(
    columns=[
        'tc_orf_sequence',
        'coding_or_non_coding',
        'datasource_id'
           ],
    inplace=True
)


##############
# Create the new column 'original_transcript_id' initialized with pd.NA
df_result['original_transcript_id'] = pd.NA

# Define the condition for transferring values
condition = (df_result['transcript_id'].notna())

# Transfer values from 'transcript_id' to 'original_transcript_id' based on the condition
df_result.loc[condition, 'original_transcript_id'] = df_result.loc[condition, 'transcript_id']

# Set the 'transcript_id' to pd.NA for the transferred values
df_result.loc[condition, 'transcript_id'] = pd.NA

print("Column 'original_transcript_id' created and values transferred successfully.")
print("Transcript_id values for 'Spencer (2022)' have been set to NaN where transferred.")

# Define the condition for transferring values that start with 'ENST' and are not NaN
condition_enst = (
    df_result['original_transcript_id'].notna() &
    df_result['original_transcript_id'].astype(str).str.startswith('ENST')
)

# Transfer values from 'original_transcript_id' to 'transcript_id' based on the condition
df_result.loc[condition_enst, 'transcript_id'] = df_result.loc[condition_enst, 'original_transcript_id']

df_result['transcript_id']=df_result['ensembl_transcript_id']

df_result.drop(
    columns=[
        'ensembl_transcript_id',
        'nt_orf_length'
           ],
    inplace=True
)


####################################################################################
## Salve dataframe
####################################################################################
output_filename = f"{autor}.txt"
output_path = os.path.join(path_result, output_filename)
print(f"Saving processed data to {output_path}...")
df_result.to_csv(output_path, sep=',', index=False)
print("Done.")
