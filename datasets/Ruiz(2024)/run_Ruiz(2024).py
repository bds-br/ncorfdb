import pandas as pd
import os
import sys
import re

# Adding the ../../util folder
project_root = os.path.abspath(os.path.join(os.path.dirname("file"), '..', '..'))
if project_root not in sys.path:
    sys.path.insert(0, project_root)
from util.util import download_and_unzip 

# --- Configuration ---
# Paths
path_dataset = 'dataset'
path_result = '../../metadata/'
# author is the name of the directory
author = os.path.basename(os.path.dirname(os.path.abspath(__file__)))
os.makedirs(path_dataset, exist_ok=True)
os.makedirs(path_result, exist_ok=True)

ruiz_44161_2024_544_MOESM3_ESM_xlsm_path = "44161_2024_544_MOESM3_ESM.xlsx"
ruiz_44161_2024_544_MOESM3_ESM_xlsm_path = os.path.join(path_dataset, ruiz_44161_2024_544_MOESM3_ESM_xlsm_path)
ruiz_s6 = pd.read_excel(ruiz_44161_2024_544_MOESM3_ESM_xlsm_path, sheet_name="Supplementary Table 6", header=1)

"""Heart tissue/cell (standardized based in line 35, column E, table ncORF_metadata_info)"""

ruiz_s6["tissue"] = "Heart"

"""Add paper information"""

#standardized defined in line 38,40,39 and 41, column E, respectively, table ncORF_metadata_info
ruiz_s6["DOI"] = "https://doi.org/10.1038/s44161-024-00544-7"
ruiz_s6["paper_link"] = "https://www.nature.com/articles/s44161-024-00544-7"
ruiz_s6["paper_title"] = "Evolution of translational control and the emergence of genes and open reading frames in human and non-human primate heart"
ruiz_s6["paper_citation"] = "Ruiz-Orera_et_al (2024)"

"""Add an ORF name (Unique ID) (standardized defined in line 6, column E, respectively, table ncORF_metadata_info)"""

ruiz_s6["orf_name"] = "ro24riboseqorf" + (ruiz_s6.reset_index().index + 1).astype(str)

#standardized defined in line 10,16 and 18, column I, table ncORF_metadata_info
ruiz_s6 = ruiz_s6.rename(columns={'orf': 'orf_id', 'length': 'aa_orf_length', 'sequence': 'aa_orf_sequence'})
filtered_ruiz = ruiz_s6[ruiz_s6["species"] == "human"]
del filtered_ruiz["species"]
filtered_ruiz.info()

coordinates = filtered_ruiz["orf_id"].str.extract(
    r"(?P<prefix>P\d+)_(?P<Chr>[^:]+):(?P<Start>\d+)_(?P<End>\d+):(?P<Strand>[+-]):(?P<frame>\d+):(?P<length>\d+)"
)

del coordinates["prefix"]
del coordinates["frame"]
del coordinates["length"]

filtered_ruiz_coordinates = pd.concat([coordinates, filtered_ruiz], axis=1)
filtered_ruiz_coordinates

#standardized defined in line 5, column I, table ncORF_metadata_info
orf_biotype_mapping_ruiz = {
   #old_value: new_value
    "doORF"     :"doORF",
    "dORF"      :"dORF",
    "intORF"    :"intORF",
    "ncRNA-ORF" :"ncRNA-ORF",
    "lncRNA-ORF":"LncRNA-ORF",
    "LncRNA":"LncRNA-ORF",
    "pseudogene":"Pseudo-ORF",
    "uoORF"     :"uoORF",
    "uORF"      :"uORF"
}

filtered_ruiz_coordinates["orf_biotype_unified"] = filtered_ruiz_coordinates["orf_biotype"].map(orf_biotype_mapping_ruiz)

"""Explain unified column"""

filtered_ruiz_coordinates

"""Add evidence and disease"""

#standardized defined in line 36, column I, table ncORF_metadata_info
filtered_ruiz_coordinates["evidence"] = 'Ribo-seq'

ruiz_s7 = pd.read_excel(ruiz_44161_2024_544_MOESM3_ESM_xlsm_path, sheet_name="Supplementary Table 7", header=1)

del ruiz_s7["category"]
ruiz_s7

filtered_ruiz_coordinates = pd.merge(filtered_ruiz_coordinates, ruiz_s7, how='left', on='gene_id')

filtered_ruiz_coordinates['ClinVar description'].unique()

"""Adding sequence type in original dataset (standardized based in line 3, column E, table ncORF_metadata_info)"""

import pandas as pd
import re

# Fuction to detect type of sequence
def detect_sequence_type(sequence):
    nucleotide_pattern = re.compile(r'^[ACGTUacgtu]+$')
    aa_one_letter = re.compile(r'^[ACDEFGHIKLMNPQRSTVWY]+$', re.IGNORECASE)
    aa_three_letters = re.compile(r'^([A-Za-z]{3})+$')

    if pd.isna(sequence):
        return 'unknown'
    elif nucleotide_pattern.match(sequence):
        return 'nt'
    elif aa_one_letter.match(sequence):
        return 'aa'
    elif aa_three_letters.match(sequence):
        return 'aa'
    else:
        return 'unknown'

# Aply function to column 'aa_orf_sequence'
filtered_ruiz_coordinates['data_type'] = filtered_ruiz_coordinates['aa_orf_sequence'].apply(
    lambda x: 'aa' if pd.notna(x) else 'unknown'
)

# filtered_ruiz_coordinates['sequence_type'] = 'aminoacid'

filtered_ruiz_coordinates.to_csv('filtered_ruiz_coordinates_classified', index=False)

"""Padronized collumns (standardized based in line 5,11, 12, 13, 14, 21, 7, 16, 18, 31, 36, 38,40,39 and 41, column E, table ncORF_metadata_info)"""

import pandas as pd

column_mapping = {
    'orf_biotype': 'original_orf_biotype',
    'Chr': 'Chr',
    'Start': 'Start',
    'End': 'End',
    'Strand': 'Strand',
    'gene_id': 'gene_id',
    'orf_biotype_unified': 'orf_biotype',
    'aa_orf_length': 'aa_orf_length',
    'aa_orf_sequence': 'aa_orf_sequence',
    'age': 'age',
    'tissue': 'tissue',
    'evidence': 'evidence',
    'DOI': 'DOI',
    'paper_link': 'paper_link',
    'paper_title': 'paper_title',
    'paper_citation': 'paper_citation',
    'data_type': 'original_sequence'
}

filtered_ruiz_coordinates = filtered_ruiz_coordinates.rename(columns=column_mapping)

##Removing columns
columns_to_drop = ['ClinVar description']

filtered_ruiz_coordinates = filtered_ruiz_coordinates.drop(columns_to_drop, axis=1)

filtered_ruiz_coordinates["Species"] = "Homo sapiens"

orf_reference='ro24riboseqorf'
filtered_ruiz_coordinates["orf_name"] = orf_reference + "_" + (filtered_ruiz_coordinates.reset_index().index + 1).astype(str)

columns_to_drop = ['orf_biotype']
filtered_ruiz_coordinates = filtered_ruiz_coordinates.drop(columns_to_drop, axis=1)

filtered_ruiz_coordinates['orf_type'] = filtered_ruiz_coordinates['original_orf_biotype']
filtered_ruiz_coordinates['orf_type'] = filtered_ruiz_coordinates['orf_type'].replace({
    "doORF"     :"doORF",
    "dORF"      :"dORF",
    "intORF"    :"intORF",
    "ncRNA-ORF" :"ncRNA-ORF",
    "lncRNA-ORF":"LncRNA-ORF",
    "LncRNA":"LncRNA-ORF",
    "pseudogene":"Pseudo-ORF",
    "uoORF"     :"uoORF",
    "uORF"      :"uORF"
})
filtered_ruiz_coordinates['orf_subtype'] = 'No Subtype'
columns_to_drop = ['species_specific']
filtered_ruiz_coordinates = filtered_ruiz_coordinates.drop(columns_to_drop, axis=1)

"""##creating original_evidence column to standardize (defined in line 36, column I, table ncORF_metadata_info)"""

# creating the new column orf_type
filtered_ruiz_coordinates['original_evidence'] = filtered_ruiz_coordinates['evidence']

print(filtered_ruiz_coordinates.columns.tolist())

"""#renaming column tissue do tissue_or_cell (standardized defined in line 35, column I, table ncORF_metadata_info)"""

filtered_ruiz_coordinates = filtered_ruiz_coordinates.rename(columns={'tissue': 'tissue_or_cell'})
print(filtered_ruiz_coordinates.columns.tolist())

#standardized defined in line 5, column I, table ncORF_metadata_info)
filtered_ruiz_coordinates = filtered_ruiz_coordinates.rename(columns={'original_orf_biotype': 'original_orf_type'})

#standardized defined in line 10, column I, table ncORF_metadata_info)
filtered_ruiz_coordinates = filtered_ruiz_coordinates.rename(columns={'orf_id': 'original_orf_id'})

filtered_ruiz_coordinates = filtered_ruiz_coordinates.drop(columns=['Species'])

"""#Standardizing orf_type"""

print(filtered_ruiz_coordinates['orf_type'].value_counts().head(10))

filtered_ruiz_coordinates['orf_type'] = filtered_ruiz_coordinates['orf_type'].replace(
    'Processed transcript',
    'Processed Transcript'
)
filtered_ruiz_coordinates['orf_type'] = filtered_ruiz_coordinates['orf_type'].replace(
    'processed transcript',
    'Processed Transcript'
)

#checking the results
print(filtered_ruiz_coordinates['orf_type'].value_counts().head(10))

#Including original_genome_version column (standardized defined in line 53, column E, table ncORF_metadata_info)
filtered_ruiz_coordinates["original_genome_version"] = "GRCh38.p13"

df_result=filtered_ruiz_coordinates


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
output_filename = f"{author}.txt"
output_path = os.path.join(path_result, output_filename)
print(f"Saving processed data to {output_path}...")
df_result.to_csv(output_path, sep=',', index=False)
print("Done.")