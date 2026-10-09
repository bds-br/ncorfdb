import pandas as pd
import os
import sys
import re

# Adding the ../../util folder
project_root = os.path.abspath(os.path.join(os.path.dirname(__file__), '..', '..'))
if project_root not in sys.path:
    sys.path.insert(0, project_root)
from util.util import download_and_unzip

# --- Configuration ---
# Paths
path_dataset = 'dataset'
path_result = '../../metadata/'
#author is the name of the directory
autor=os.path.basename(os.path.dirname(os.path.abspath(__file__)))
os.makedirs(path_dataset, exist_ok=True)
os.makedirs(path_result, exist_ok=True)

#Download do dataset original ZIP
#zip_url = 'https://www.science.org/doi/suppl/10.1126/science.ado6670/suppl_file/science.ado6670_data_s1_to_s4.zip'
#download_and_unzip(path_dataset, zip_url,'https://www.science.org/doi/10.1126/science.ado6670')



#Dataset file name
dataset='LncRNA_basic_information.txt' 
dataset=os.path.join(path_dataset, dataset)
dataset_s2='Peptide_basic_information.txt' 
dataset_s2=os.path.join(path_dataset, dataset_s2)

#read the file (excel, csv or txt)
pd_dataset = pd.read_csv(dataset, sep='\t')
pd_dataset_s2 = pd.read_csv(dataset_s2, sep='\t')
#pd_dataset = pd.read_csv(dataset_path, sep=",")
#pd_dataset = pd.read_csv(dataset_path, sep="\t")

#filter only the species Homo sapiens in the file - standardized defined in line 6 column B, table strandardization and criteria of collected data - conversion 
pd_dataset = pd_dataset[pd_dataset["Species"] == "Homo sapiens"]

#filter only the species Homo sapiens in the file - standardized defined in line 6 column B, table strandardization and criteria of collected data - conversion
pd_dataset_s2 = pd_dataset_s2[pd_dataset_s2["Species"] == "Homo sapiens"]

#merge the files by adjusting the start and end - standardized defined in line 11, 12, 13, 17, 18, 20, 21, 22 and 23 column H, table ncORF_metada_info
key = 'LncRNA transcript ID'
for df, name in [(pd_dataset, 'pd_dataset'), (pd_dataset_s2, 'pd_dataset_s2')]:
    if key not in df.columns:
        raise KeyError(f"Column '{key}' not found in {name}.")
merged = pd.merge(
    pd_dataset,
    pd_dataset_s2,
    on=key,
    how='inner',
    suffixes=('_pd_dataset', '_pd_dataset_s2')
)
for col in ['Start', 'End', 'ORF tstart', 'ORF tend']:
    if col not in merged.columns:
        raise KeyError(f"Column '{col}' not found after merge.")
    merged[col] = pd.to_numeric(merged[col], errors='coerce')
merged['ORF tstart'] = merged['Start'] + merged['ORF tstart']
merged['ORF tend'] = merged['End'] + merged['ORF tend']
pd_dataset = merged[[  
    'ORF ID_pd_dataset_s2',
    key,
    'Species_pd_dataset', 'Chr',
    'ORF tstart', 'ORF tend', 'Strand',
    'Transcript name_pd_dataset_s2', 'Transcript biotype_pd_dataset_s2',
    'Gene id_pd_dataset_s2', 'Gene name_pd_dataset_s2', 'Gene biotype_pd_dataset_s2',
    'ORF AA sequence', 'ORF NT sequence',
    'Evidences'
]].rename(columns={
    'ORF ID_pd_dataset_s2': 'ORF ID',
    'Species_pd_dataset': 'Species',
    'Transcript name_pd_dataset_s2': 'Transcript name',
    'Transcript biotype_pd_dataset_s2': 'Transcript biotype',
    'Gene id_pd_dataset_s2': 'Gene id',
    'Gene name_pd_dataset_s2': 'Gene name',
    'Gene biotype_pd_dataset_s2': 'Gene biotype'
})

#delete the chr from the chromosome lines
pd_dataset["Chr"] = pd_dataset["Chr"].str.replace("^chr", "", regex=True)

#aa and nt size counting - standardized defined in line 15 and 16 column H, table ncORF_metada_info
pd_dataset["nt_transcript_length"] = pd_dataset["ORF NT sequence"].str.len()
pd_dataset["aa_orf_length"] = pd_dataset["ORF AA sequence"].str.len()

#duplication of column ORFs
pd_dataset['orf_type'] = "LncRNA-ORF"

#padronization of the column evidence - standardized defined in line 36 and 37 column H, table ncORF_metada_info
pred_siglas = {"CPAT", "CPC2", "m6A", "CNCI", "Pfam", "IRES", "MC"}
def normalize_evidences(text):

    if pd.isna(text):
        return "No Evidence"
    
    t = str(text).strip()

    if t.lower() == "nan" or t == "" or t=="none":
        return "No Evidence"
    
    if not isinstance(text, str):
        return ""
    t = text.strip()
    if re.search(r"\bMS\b", t, flags=re.IGNORECASE) and re.search(r"\bHLA\b", t, flags=re.IGNORECASE):
        t = re.sub(r"\bMS\b.*\bHLA\b|\bHLA\b.*\bMS\b", "MS-HLA", t, flags=re.IGNORECASE)
    out = []
    if re.search(r"\bRibo(?:-seq)?\b", t, flags=re.IGNORECASE):
        out.append("Ribo-seq")
    if any(re.search(rf"\b{sig}\b", t, flags=re.IGNORECASE) for sig in pred_siglas):
        out.append("Computer Predictions")
    if re.search(r"\bMS-HLA\b", t, flags=re.IGNORECASE):
        out.append("MS-HLA")
    elif re.search(r"\bMS\b", t, flags=re.IGNORECASE):
        out.append("MS")
    elif re.search(r"\bHLA\b", t, flags=re.IGNORECASE):
        out.append("HLA")

    return "; ".join(out)
pd_dataset["evidences_norm"] = pd_dataset["Evidences"].apply(normalize_evidences)

#Remove the number from the front of the evidence
pd_dataset["Evidences"] = pd_dataset["Evidences"].str.replace(r"^\d+:", "", regex=True)

#columns ORF ID 
if 'ORF ID' in pd_dataset.columns:
    pd_dataset['ORF ID'] = pd_dataset['ORF ID'].str.split('::').str[0]
else:
    raise ValueError("Coluna 'ORF ID' não encontrada no DataFrame.") 


#column transcript name e gene name - null
colunas_para_limpar = ['Gene name', 'Transcript name']
for coluna in colunas_para_limpar:
    if coluna in pd_dataset.columns:
        pd_dataset[coluna] = pd_dataset[coluna].apply(
            lambda x: '' if '-' in str(x) or '_' in str(x) else x
        )

#delete columns that will not be used
delete = ['Species']
pd_dataset = pd_dataset.drop(columns=delete)

#Rename columns for unification - standardized defined in table ncORF_metada_info
pd_dataset_dict = {
    'ORF ID': 'data_source',
    'LncRNA transcript ID': 'transcript_id',
    'ORF tstart': 'Start',
    'ORF tend': 'End',
    'Transcript name': 'transcript_name',
    'Transcript biotype': 'original_orf_type',
    'Gene id': 'gene_id',
    'Gene name': 'gene_name',
    'Gene biotype': 'gene_biotype',
    'ORF AA sequence': 'aa_orf_sequence',
    'ORF NT sequence': 'nt_orf_sequence',
    'Evidences': 'original_evidence',
    'evidences_norm': 'evidence'
}
pd_dataset = pd_dataset.rename(columns=pd_dataset_dict)


#include reference columns - standardized defined in table ncORF_metada_info
pd_dataset['original_genome_version'] = 'GRCh38'
pd_dataset["original_sequence"] = "aa;nt"
pd_dataset["DOI"] = "https://doi.org/10.1093/nar/gkae905"
pd_dataset["paper_title"] = "LncPepAtlas: a comprehensive resource for exploring the translational landscape of long non-coding RNAs"
pd_dataset["paper_link"] = "https://academic.oup.com/nar/article/53/D1/D468/7831081?login=true"
pd_dataset["paper_citation"] = "Lncpepatlas (2024)"

#creating our orf_name
#(2) author
#(2) year
#().....
orf_reference='lncpepatlasdb24orf'
pd_dataset["orf_name"] = orf_reference + "_" + (pd_dataset.reset_index().index + 1).astype(str)

df_result = pd_dataset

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
####################################################################################
## Salve dataframe
####################################################################################
output_filename = f"{autor}.txt"
output_path = os.path.join(path_result, output_filename)
print(f"Saving processed data to {output_path}...")
df_result.to_csv(output_path, sep=',', index=False)
print("Done.")



