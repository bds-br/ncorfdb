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
#author is the name of the directory
autor=os.path.basename(os.path.dirname(os.path.abspath(__file__)))
os.makedirs(path_dataset, exist_ok=True)
os.makedirs(path_result, exist_ok=True)

#Download do dataset original ZIP
#zip_url = 'https://www.science.org/doi/suppl/10.1126/science.ado6670/suppl_file/science.ado6670_data_s1_to_s4.zip'
#download_and_unzip(path_dataset, zip_url,'https://www.science.org/doi/10.1126/science.ado6670')



#Dataset file name
dataset='meta-dataInformation.txt' 
dataset=os.path.join(path_dataset, dataset)
dataset_s2='PrimaryInformation.txt' 
dataset_s2=os.path.join(path_dataset, dataset_s2)
dataset_s3='interaction_HLA.txt' 
dataset_s3=os.path.join(path_dataset, dataset_s3)
dataset_s4 = "sequence.fasta"
dataset_s4=os.path.join(path_dataset, dataset_s4)

#read the file (excel, csv or txt)
pd_dataset = pd.read_csv(dataset, sep='\t')
pd_dataset_s2 = pd.read_csv(dataset_s2, sep='\t')
pd_dataset_s3 = pd.read_csv(dataset_s3, sep='\t')
pd_dataset_s4 = pd.read_csv(dataset_s4, sep="\t")
#pd_dataset = pd.read_csv(dataset_path, sep=",")
#pd_dataset = pd.read_csv(dataset_path, sep="\t")


#rename one of the columns in the s3 dataset - standardized defined in line 10 column G, table ncORF_metadata_info
pd_dataset_s3 = pd_dataset_s3.rename(columns={"Microprotein": "microprotein_id"})

#add mass and Allele columns - standardized defined in line 36 and 37 column G, table ncORF_metadata_info
df_mass = (
    pd_dataset_s2[["microprotein_id", "mass"]]
    .dropna(subset=["mass"])                
    .drop_duplicates(subset="microprotein_id")  
)
df_allele = (
    pd_dataset_s3[["microprotein_id", "Allele"]]
    .dropna(subset=["Allele"])
    .groupby("microprotein_id", as_index=False)
    .agg({"Allele": lambda x: ";".join(sorted(set(map(str, x))))})
)
pd_dataset = pd_dataset.merge(df_mass, on="microprotein_id", how="left")
pd_dataset = pd_dataset.merge(df_allele, on="microprotein_id", how="left")
def get_evidence(row):
    tags = []
    if pd.notna(row.get("mass")):
        tags.append("MS")
    if pd.notna(row.get("Allele")):
        tags.append("HLA")
    return ";".join(tags)

pd_dataset["evidence"] = pd_dataset.apply(get_evidence, axis=1)
pd_dataset["original_evidence"] = pd_dataset["evidence"]


#add sequence fasta of the aa - standardized defined in line 18 column G, table ncORF_metadata_info
def parse_fasta_from_dataframe(df_s4: pd.DataFrame) -> dict:
    lines = []
    for _, row in df_s4.iterrows():
        line = " ".join([str(x) for x in row if pd.notna(x)]).strip()
        line = re.sub(r"^\d+\s*", "", line)
        lines.append(line)

    fasta_dict = {}
    current_id = None
    current_seq = []

    for line in lines:
        if line.startswith(">"):
            if current_id is not None:
                fasta_dict[current_id] = "".join(current_seq)
            current_id = line[1:].strip()
            current_seq = []
        else:
            current_seq.append(re.sub(r'[^A-Za-z]', '', line))
    if current_id and current_seq:
        fasta_dict[current_id] = "".join(current_seq)

    return fasta_dict

fasta_data = parse_fasta_from_dataframe(pd_dataset_s4)
pd_dataset["aa_orf_sequence"] = pd_dataset["microprotein_id"].map(fasta_data)
pd_dataset.at[0, "aa_orf_sequence"] = "MLNSGRLCELLVSSGRAAVS"
pd_dataset.loc[8071, 'length'] = 19
pd_dataset.loc[8573, 'length'] = 12
pd_dataset.loc[35597, 'length'] = 45

#delete columns that will not be used
cols_to_drop = ['mass', 'Allele']
pd_dataset = pd_dataset.drop(columns=[c for c in cols_to_drop if c in pd_dataset.columns],
                             errors='ignore')

#creation of the orf_biotype column by the geneType column - standardized defined in line 23 column G, table ncORF_metadata_info
pd_dataset['orf_biotype'] = pd_dataset['geneType']

ncRNA_biotypes = [
    'misc-RNA',
    'sRNA',
    'circRNA',
    'rRNA',
    'snRNA']

nc_mask = pd_dataset['orf_biotype'].isin(ncRNA_biotypes)
pd_dataset.loc[nc_mask, 'orf_type'] = 'ncRNA-ORF'
pd_dataset.loc[nc_mask, 'orf_subtype'] = pd_dataset.loc[nc_mask, 'orf_biotype']
utr_mask = pd_dataset['orf_biotype'] == 'Untranslated regions(UTR)'
pd_dataset.loc[utr_mask, 'orf_type'] = 'uORF'
utr_mask = pd_dataset['orf_biotype'] == 'lncRNA'
pd_dataset.loc[utr_mask, 'orf_type'] = 'LncRNA-ORF'
 
#Rename columns for unification - standardized defined in column G, table ncORF_metadata_info
pd_dataset_dict = {
    'length': 'aa_orf_length',
    'orf_biotype': 'original_orf_type',
    'microprotein_id': 'data_source',
    'gene': 'gene_name',
    'geneType': 'gene_biotype',
}
pd_dataset = pd_dataset.rename(columns=pd_dataset_dict)

#include reference columns - standardized defined in column G, table ncORF_metadata_info
pd_dataset["disease"] = "Cancer" #collected in the paper
pd_dataset["original_evidence"] = "MS-HLA"
pd_dataset["evidence"] = "MS-HLA"
pd_dataset["original_sequence"] = "aa"
pd_dataset["DOI"] = "https://doi.org/10.1016/j.compbiomed.2024.108660"
pd_dataset["paper_title"] = "MicroProteinDB: A database to provide knowledge on sequences, structures and function of ncRNA-derived microproteins"
pd_dataset["paper_link"] = "https://www.sciencedirect.com/science/article/pii/S0010482524007455?via%3Dihub"
pd_dataset["paper_citation"] = "MicroProteinDB (2024)"

#creating our orf_name
#(2) author
#(2) year
#().....
orf_reference='microproteindb24orf'
pd_dataset["orf_name"] = orf_reference + "_" + (pd_dataset.reset_index().index + 1).astype(str)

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
####################################################################################
## Salve dataframe
####################################################################################
output_filename = f"{autor}.txt"
output_path = os.path.join(path_result, output_filename)
print(f"Saving processed data to {output_path}...")
df_result.to_csv(output_path, sep=',', index=False)
print("Done.")
