import pandas as pd
import os
import sys
import re
from Bio import SeqIO

# Adding the folder ../../util
project_root = os.path.abspath(os.path.join(os.path.dirname(__file__), '..', '..'))
if project_root not in sys.path:
    sys.path.insert(0, project_root)
from util.util import download_and_unzip

# --- Configuration ---
# Paths
path_dataset = 'dataset'
path_result = '../../metadata/'
#author is the name of directory
autor=os.path.basename(os.path.dirname(os.path.abspath(__file__)))
os.makedirs(path_dataset, exist_ok=True)
os.makedirs(path_result, exist_ok=True)

# Download of the original dataset ZIP
#zip_url = 'https://www.science.org/doi/suppl/10.1126/science.ado6670/suppl_file/science.ado6670_data_s1_to_s4.zip'
#download_and_unzip(path_dataset, zip_url,'https://www.science.org/doi/10.1126/science.ado6670')

# Mapping column names to sample types (standardized defined in line 10 and preparation for standardized tissue_or_cell column in line 35, column F, table ncORF_metadata_info, tab name_correspondence)

tissue_cell_name_mapping_hofman = {'Unnamed: 0': 'original_orf_id',
                                   'Autopsy_1': 'Medulloblastoma tissue',
                                   'Autopsy_2': 'Medulloblastoma tissue',
                                   'Autopsy_3': 'Medulloblastoma tissue',
                                   'Autopsy_4': 'Medulloblastoma tissue',
                                   'Autopsy_5': 'Medulloblastoma tissue',
                                   'CHLA-01-MED': 'CHLA-01-MED medulloblastoma cell line',
                                   'CHLA-01-MEDR': 'CHLA-01-MEDR medulloblastoma cell line',
                                   'CHLA-259': 'CHLA-259 medulloblastoma cell line',
                                   'D283MED': 'D283MED medulloblastoma cell line',
                                   'D341': 'D341 medulloblastoma cell line',
                                   'D384': 'D384 medulloblastoma cell line',
                                   'D425': 'D425 medulloblastoma cell line',
                                   'D458': 'D458 medulloblastoma cell line',
                                   'DAOY': 'DAOY medulloblastoma cell line',
                                   'Med2112': 'Med2112 medulloblastoma cell line',
                                   'Med411': 'Med411 medulloblastoma cell line',
                                   'ONS76': 'ONS76 medulloblastoma cell line',
                                   'Tissue_1': 'Medulloblastoma tissue',
                                   'Tissue_2': 'Medulloblastoma tissue',
                                   'Tissue_3': 'Medulloblastoma tissue',
                                   'Tissue_4': 'Medulloblastoma tissue',
                                   'R256': 'R256 medulloblastoma cell line',
                                   'R262': 'R262 medulloblastoma cell line',
                                   'Tissue_5': 'PNET tissue',
                                   'Tissue_6': 'PNET tissue',
                                   'Tissue_7': 'Medulloblastoma tissue',
                                   'Tissue_8': 'Medulloblastoma tissue',
                                   'Tissue_9': 'Medulloblastoma tissue',
                                   'Tissue_10': 'Medulloblastoma tissue',
                                   'Tissue_11': 'Medulloblastoma tissue',
                                   'Tissue_12': 'Medulloblastoma tissue',
                                   'Tissue_13': 'Medulloblastoma tissue',
                                   'Tissue_14': 'Medulloblastoma tissue',
                                   'Tissue_15': 'Medulloblastoma tissue',
                                   'Tissue_16': 'Medulloblastoma tissue',
                                   'Tissue_17': 'Medulloblastoma tissue',
                                   'Tissue_18': 'Medulloblastoma tissue',
                                   'Tissue_19': 'Medulloblastoma tissue',
                                   'Tissue_20': 'Medulloblastoma tissue',
                                   'SUMB002': 'SUMB002 medulloblastoma cell line',
                                   'UW228': 'UW228 medulloblastoma cell line'}

# Dataset file name
hofman_tissue_ppm = 'S1_Riboseq_PPM_ORFlvl_all.csv'
hofman_tissue_ppm=os.path.join(path_dataset, hofman_tissue_ppm)

# Reading the file (excel, csv, txt)
hofman_tissue_ppm = pd.read_csv(hofman_tissue_ppm, sep=",",dtype=str)

# Applying threshold to PPM data
ppm_threshold = 1 #According to the paper (See Star Methods)
# Get only the numeric columns
cols_to_threshold = hofman_tissue_ppm.columns.difference(['Unnamed: 0'])
# Apply threshold

# Converting columns to numeric, turning non-numeric values into NaN
hofman_tissue_ppm[cols_to_threshold] = hofman_tissue_ppm[cols_to_threshold].apply(pd.to_numeric, errors='coerce')

# Replacing NaN with 0 (or another suitable value)
hofman_tissue_ppm[cols_to_threshold] = hofman_tissue_ppm[cols_to_threshold].fillna(0)

hofman_tissue_ppm[cols_to_threshold] = (hofman_tissue_ppm[cols_to_threshold] >= ppm_threshold).astype(int)

# Renaming columns
hofman_sample_source_renamed = hofman_tissue_ppm.rename(columns=tissue_cell_name_mapping_hofman)
hofman_sample_source_renamed

# Group columns by new name and aggregate using logical OR (max works for 0/1)
# Exclude identifier column if present
id_col = 'original_orf_id'

# Separate the identifier column
if id_col in hofman_sample_source_renamed.columns:
    id_series = hofman_sample_source_renamed[[id_col]]
    data_only = hofman_sample_source_renamed.drop(columns=[id_col])
else:
    id_series = None
    data_only = hofman_sample_source_renamed

# Group by column names and take max (OR logic for binary 0/1)
hofman_sample_source_renamed_grouped = data_only.T.groupby(level=0).max().T


# Reattach ID column if it was present
if id_series is not None:
    hofman_sample_source_final = pd.concat([id_series, hofman_sample_source_renamed_grouped], axis=1)
else:
    df_final = hofman_sample_source_renamed_grouped
hofman_sample_source_final

# Condensing the information into two columns: tissue and cell_line (preparation for standardized tissue_or_cell column defined in line 35,  column F, table ncORF_metadata_info, tab name_correspondence)
tissue_columns_hofman = ['Medulloblastoma tissue', 'PNET tissue']

cell_line_columns_hofman = ['CHLA-01-MEDR medulloblastoma cell line',
                            'CHLA-259 medulloblastoma cell line',
                            'D283MED medulloblastoma cell line',
                            'D341 medulloblastoma cell line',
                            'D384 medulloblastoma cell line',
                            'D458 medulloblastoma cell line', 
			    'DAOY medulloblastoma cell line',
                            'Med2112 medulloblastoma cell line',
                            'Med411 medulloblastoma cell line',
                            'ONS76 medulloblastoma cell line',
                            'R256 medulloblastoma cell line',
                            'R262 medulloblastoma cell line',
                            'SUMB002 medulloblastoma cell line',
                            'UW228 medulloblastoma cell line']

# Creates the 'tissue' column by concatenating the names of tissue columns where the value is 1
hofman_sample_source_final['tissue'] = hofman_sample_source_final.apply(lambda row: ';'.join([col for col in tissue_columns_hofman if row[col] == 1]), axis=1)
# Drop the original columns if you want
hofman_sample_source_final = hofman_sample_source_final.drop(tissue_columns_hofman, axis=1)
hofman_sample_source_final

# Creates the 'cell_type' column by concatenating the names of tissue columns where the value is 1
hofman_sample_source_final['cell_type'] = hofman_sample_source_final.apply(lambda row: ';'.join([col for col in cell_line_columns_hofman if row[col] == 1]), axis=1)
# Drop the original columns if you want
hofman_sample_source_final = hofman_sample_source_final.drop(cell_line_columns_hofman, axis=1)
hofman_sample_source_final

# Dataset file name
hofman_s1p = 'mmc2.xlsx'
hofman_s1p=os.path.join(path_dataset, hofman_s1p)

# Reading the file (excel, csv, txt)
hofman_s1p = pd.read_excel(hofman_s1p, sheet_name="Table S1P", header=2)

# Renaming columns for unification (standardized defined in line 11, 12, 13, 14, 19, 21, 18, 16, 4, 5, 24 and 10, respectively,  column F, table ncORF_metadata_info, tab name_correspondence)
hofman_s1p_renamed = hofman_s1p.rename(columns={'chrm': 'Chr', 'starts': 'Start', 'ends': 'End',
                                        'strand': 'Strand', 'trans': 'transcript_id',
                                        'gene': 'gene_id', 'pep': 'aa_orf_sequence', 'orf_length': 'nt_transcript_length', 'phaseI_id': 'original_orf_name', 'orf_biotype': 'original_orf_type', 'all_trans': 'all_transcripts', 'orf_id': 'original_orf_id'})

# Creating aa_orf_length column based on nt_transcript_length and aa_orf_sequence columns (standardized defined in line 16,  column F, table ncORF_metadata_info, tab name_correspondence)
hofman_s1p_renamed["aa_orf_length"] = (
    pd.to_numeric(hofman_s1p_renamed["nt_transcript_length"], errors="coerce") / 3
).astype("Int64")

# Normalization of orf_biotype → orf_type / orf_subtype  (standardized defined in line 7 and 8, column F, table ncORF_metadata_info, tab name_correspondence)
hofman_s1p_renamed['orf_type'] = hofman_s1p_renamed['original_orf_type']
hofman_s1p_renamed['orf_subtype'] = pd.NA

# lncRNA → becomes Processed transcript, with subtype lncRNA (standardized defined in line 7 and 8, column F, table ncORF_metadata_info, tab name_correspondence)
mask_lnc = hofman_s1p_renamed['original_orf_type'].astype(str).str.strip().str.casefold() == 'lncrna'
hofman_s1p_renamed.loc[mask_lnc, 'orf_type'] = 'LncRNA-ORF'

# Including disease column (standardized defined in line 32, column F, table ncORF_metadata_info, tab name_correspondence)
hofman_s1p_renamed["disease"] = 'Cancer'

# Including disease_subtype column (standardized defined in line 33, column F, table ncORF_metadata_info, tab name_correspondence)
hofman_s1p_renamed["disease_subtype"] = 'Medulloblastoma'

# Including disease_original column (standardized defined in line 34, column F, table ncORF_metadata_info, tab name_correspondence)
hofman_s1p_renamed["disease_original"] = 'Medulloblastoma'

# Including Original sequence column (standardized defined in line 3, column F, table ncORF_metadata_info, tab name_correspondence)
hofman_s1p_renamed["original_sequence"] = "aa"

# Including original_genome_version column (standardized defined in line 53, column F, table ncORF_metadata_info, tab name_correspondence)
hofman_s1p_renamed["original_genome_version"] = "GRCh38.p13"

# Including reference columns (standardized defined in line 38, 40, 39 and 41, respectively, column F, table ncORF_metadata_info, tab name_correspondence)
hofman_s1p_renamed["DOI"] = 'https://doi.org/10.1016/j.molcel.2023.12.003'
hofman_s1p_renamed["paper_title"] = 'Translation of non-canonical open reading frames as a cancer cell survival mechanism in childhood medulloblastoma'
hofman_s1p_renamed["paper_link"] = 'https://www.sciencedirect.com/science/article/pii/S1097276523010225'
hofman_s1p_renamed["paper_citation"] = "Hofman_et_al (2024)"

# Creating orf_name (standardized defined in line 6, column F, table ncORF_metadata_info, tab name_correspondence)
hofman_s1p_renamed["orf_name"] = "hf24riboseqorf" + (hofman_s1p_renamed.reset_index().index + 1).astype(str)

# Performing a left merge and filters ORFs that did not match any tissue/cell line
pd_dataset = pd.merge(hofman_s1p_renamed, hofman_sample_source_final, how='left', on='original_orf_id')

# Checking which ORFs were left without tissue
pd_dataset[pd_dataset['tissue'].isna()]

# Combine tissue and cell_type into tissue_or_cell (standardized defined in line 35, column F, table ncORF_metadata_info, tab name_correspondence)
def _join_tissue_cell(row):
    vals = [x for x in [row.get('tissue'), row.get('cell_type')] if pd.notna(x) and str(x).strip() != ""]
    return ";".join(vals) if vals else pd.NA

pd_dataset["tissue_or_cell"] = pd_dataset.apply(_join_tissue_cell, axis=1)


# Deleting columns that will not be used
del pd_dataset['all_orf_names']
del pd_dataset['n_variants']
del pd_dataset['version']
del pd_dataset['ORFeome3']
del pd_dataset['gencode']
del pd_dataset['pseudogene_ov']
del pd_dataset['CDS_ov']
del pd_dataset['CDS_as_ov']
del pd_dataset['seq_variants']
del pd_dataset['orf_names']
del pd_dataset['n_datasets']
del pd_dataset['tissue']
del pd_dataset['cell_type']


mask = pd_dataset['tissue_or_cell'].notna() & (pd_dataset['tissue_or_cell'].astype(str).str.strip() != "")
pd_dataset['evidence'] = pd.NA
pd_dataset.loc[mask, 'evidence'] = 'Ribo-seq'
pd_dataset['original_evidence'] = pd.NA
pd_dataset.loc[mask, 'original_evidence'] = 'Ribo-seq'

df_result=pd_dataset

df_result.loc[
    df_result['aa_orf_sequence'] == ':2',
    'aa_orf_sequence'
] = 'MGAGFSTQKALNFFLFKKS*'


df_result.drop(
    columns=[
        'phaseI_biotype'
           ],
    inplace=True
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

