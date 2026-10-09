import pandas as pd
import os
import sys
import re
import numpy as np

project_root = os.path.abspath(os.path.join(os.path.dirname(__file__), '..', '..'))
if project_root not in sys.path:
    sys.path.insert(0, project_root)
from util.util import download_and_unzip

path_dataset = 'dataset'
path_result = '../../metadata/'
autor=os.path.basename(os.path.dirname(os.path.abspath(__file__)))
os.makedirs(path_dataset, exist_ok=True)
os.makedirs(path_result, exist_ok=True)

bed_file_to_read = os.path.join(path_dataset,'Ribo-seq_ORFs.comprehensive.bed')

try:
    common_bed_column_names = ['chrom', 'chromStart', 'chromEnd', 'name', 'score', 'strand']
    df_comprehensive_bed = pd.read_csv(bed_file_to_read, sep='\t', header=None, index_col=False)
    num_actual_cols = df_comprehensive_bed.shape[1]

    if num_actual_cols >= len(common_bed_column_names):
        new_names_primary = common_bed_column_names[:]
        if num_actual_cols > len(common_bed_column_names):
            for i in range(len(common_bed_column_names), num_actual_cols):
                new_names_primary.append(f'col_{i+1}')
        df_comprehensive_bed.columns = new_names_primary
    else:
        df_comprehensive_bed.columns = [f'col_{i+1}' for i in range(num_actual_cols)]

    df_comprehensive_bed[['id', 'gene', 'tipo']] = df_comprehensive_bed['name'].str.split(':', n=2, expand=True)

except Exception as e:
    print(f"Error reading BED file '{bed_file_to_read}': {e}")
    try:
        df_comprehensive_bed = pd.read_csv(bed_file_to_read, sep='\t', header=None)
    except Exception as e_raw:
        print(f"Secondary error reading BED file '{bed_file_to_read}': {e_raw}")



excel_file_path = os.path.join(path_dataset, 'Supplementary_Tables_NAR_20260130.xlsx')

try:
    dfs_from_excel = pd.read_excel(excel_file_path, sheet_name=None)
except Exception as e:
    print(f"Error reading Excel file '{excel_file_path}': {e}")

df_result = df_comprehensive_bed[['id']].copy()
df_result.rename(columns={'id': 'original_orf_id'}, inplace=True)

df_supplementary_s2 = dfs_from_excel['Supplementary Table S2']
df_supplementary_s2['tissue_or_cell'] = [set() for _ in range(len(df_supplementary_s2))]

"""Calviello_etal_2016"""

for i in df_supplementary_s2.index:
    if df_supplementary_s2.loc[i, 'Calviello_etal_2016'] == 1:
        df_supplementary_s2.loc[i, 'tissue_or_cell'].add('HEK293')


"""Raj_etal_2016"""

for i in df_supplementary_s2.index:
    if df_supplementary_s2.loc[i, 'Raj_etal_2016'] == 1:
        df_supplementary_s2.loc[i, 'tissue_or_cell'].add('HapMap lymphoblastoid cell line')

"""VanHeesch_etal_2019"""

for i in df_supplementary_s2.index:
    if df_supplementary_s2.loc[i, 'VanHeesch_etal_2019'] == 1:
        df_supplementary_s2.loc[i, 'tissue_or_cell'].add('Heart')


"""Gaertner_etal_2020"""

for i in df_supplementary_s2.index:
    if df_supplementary_s2.loc[i, 'Gaertner_etal_2020'] == 1:
        df_supplementary_s2.loc[i, 'tissue_or_cell'].add('hESC-derived pancreatic progenitors')


"""Martinez_etal_2020"""

for i in df_supplementary_s2.index:
    if df_supplementary_s2.loc[i, 'Martinez_etal_2020'] == 1:
        df_supplementary_s2.loc[i, 'tissue_or_cell'].update(['293T cell line', 'HeLa S3 cell line', 'K562 cell line'])

"""Ji_etal_2015"""

for i in df_supplementary_s2.index:
    if df_supplementary_s2.loc[i, 'Ji_etal_2015'] == 1:
        df_supplementary_s2.loc[i, 'tissue_or_cell'].update(['MCF10A-ER-Src cell line', "EH cells", "EL cells", "ELR cells"])

"""Chen_etal_2020"""

for i in df_supplementary_s2.index:
    if df_supplementary_s2.loc[i, 'Chen_etal_2020'] == 1:
        df_supplementary_s2.loc[i, 'tissue_or_cell'].update(['iPSC', 'iPSC-CM cells'])



"""Sandmann_etal_2023"""

for i in df_supplementary_s2.index:
    if df_supplementary_s2.loc[i, 'Sandmann_etal_2023'] == 1:
        df_supplementary_s2.loc[i, 'tissue_or_cell'].add('Heart')


"""Chothani_etal_2022"""

for i in df_supplementary_s2.index:
    if df_supplementary_s2.loc[i, 'Chothani_etal_2022'] == 1:
        items = [
    'Cardiac fibroblasts',
    'Aortic endothelial cells',
    'Coronary artery endothelial cells',
    'Vascular endothelial cells',
    'Embryonic stem cells',
    'Hepatocytes',
    'Heart tissue',
    'Brain tissue',
    'Fat tissue Subcutaneous/Visceral',
    'Skeletal muscle tissue',
    'Kidney tissue',
    'Vascular smooth muscle cells'
]

        for item in items:
          df_supplementary_s2.loc[i, 'tissue_or_cell'].add(item)

from collections import Counter
import itertools

all_tissue_cells = list(itertools.chain.from_iterable(df_supplementary_s2['tissue_or_cell'].dropna()))
tissue_cell_counts = Counter(all_tissue_cells)
df_tissue_cell_counts = pd.DataFrame(tissue_cell_counts.items(), columns=['Tissue/Cell Type', 'Count'])
df_tissue_cell_counts = df_tissue_cell_counts.sort_values(by='Count', ascending=False).reset_index(drop=True)
df_result = df_comprehensive_bed[['id']].copy()
df_result.rename(columns={'id': 'original_orf_id'}, inplace=True)

df_s2_for_merge = df_supplementary_s2[['releasev45_id', 'primary_set','starts (0-based)','ends (0-based)','chrm','strand', 'transcript','gene_id','gene_name','orf_type','gene_biotype','initiation_codon','all_trans','all_genes','all_gene_names','sequence_aa','sequence_nt','tissue_or_cell']].copy()
df_result = df_result.merge(df_s2_for_merge,
                            left_on='original_orf_id',
                            right_on='releasev45_id',
                            how='left')
df_result.drop(columns=['releasev45_id'], inplace=True)


df_result.rename(columns={'starts (0-based)': 'Start'}, inplace=True)
df_result.rename(columns={'ends (0-based)': 'End'}, inplace=True)
df_result.rename(columns={'chrm': 'Chr'}, inplace=True)
df_result.rename(columns={'strand': 'Strand'}, inplace=True)
df_result.rename(columns={'transcript': 'transcript_id'}, inplace=True)
df_result.rename(columns={'orf_type': 'original_orf_type'}, inplace=True)
df_result.rename(columns={'initiation_codon': 'start_codon'}, inplace=True)
df_result.rename(columns={'sequence_aa': 'aa_orf_sequence'}, inplace=True)
df_result.rename(columns={'sequence_nt': 'nt_orf_sequence'}, inplace=True)
df_result.rename(columns={'all_trans': 'all_transcripts'}, inplace=True)


# standardize orf type
orf_type_stdz = {
    'lncRNA-ORF': ('LncRNA-ORF', np.nan),
    'PT': ('PT', np.nan),
    'uORF': ('uORF', np.nan),
    'dORF': ('dORF', np.nan),
    'uoORF': ('uoORF', np.nan),
    'doORF': ('doORF', np.nan),
    'intORF': ('intORF', np.nan)
}

df_result[['orf_type', 'orf_subtype']] = df_result['original_orf_type'].map(orf_type_stdz).apply(pd.Series)

df_result['tissue_or_cell'] = df_result['tissue_or_cell'].apply(lambda x: '; '.join(sorted(list(x))) if isinstance(x, set) else '')


df_result['evidence'] = "Ribo-seq"
df_result['original_evidence'] = "Ribo-seq"
df_result['paper_title'] = "An expanded reference catalog of translated open reading frames for biomedical research"
df_result['paper_link'] = "https://academic.oup.com/nar/article/54/6/gkag234/8539537"
df_result['paper_citation'] = "Chothani_et_al (2026)"
df_result['DOI'] = "https://doi.org/10.1093/nar/gkag234"

orf_reference='tr26riboseqorf'
df_result["orf_name"] = orf_reference + "_" + (df_result.reset_index().index + 1).astype(str)

if 'Supplementary Table S4' in dfs_from_excel:
    df_supplementary_s4 = dfs_from_excel['Supplementary Table S4'].copy()
    columns_pif_cif_dropoff = df_supplementary_s4[['id','PIF_HBP','CIF_HBP','DROPOFF_HBP','PIF_RIBOCRYPT','CIF_RIBOCRYPT','DROPOFF_RIBOCRYPT']].copy()
    df_result = df_result.merge(
        columns_pif_cif_dropoff,
        left_on='original_orf_id',
        right_on='id',
        how='left'
    ).drop(columns='id')

    df_result.rename(columns={
    'PIF_HBP': 'pif_hbp',
    'CIF_HBP': 'cif_hbp',
    'DROPOFF_HBP': 'dropoff_hbp',
    'PIF_RIBOCRYPT': 'pif_ribocrypt',
    'CIF_RIBOCRYPT': 'cif_ribocrypt',
    'DROPOFF_RIBOCRYPT': 'dropoff_ribocrypt'
}, inplace=True)

    columns_to_drop = df_supplementary_s4.columns[1:9].tolist()
    df_supplementary_s4.drop(columns=columns_to_drop, inplace=True)


else:
    print("Erro: 'Supplementary Table S4' not found.")

import warnings

def format_column_name_for_replacement(col_name):
    if '_' in col_name:
        col_name_trimmed = col_name.rsplit('_', 1)[0]
    else:
        col_name_trimmed = col_name
    col_name_final = col_name_trimmed.replace('_', ' ')
    return col_name_final

columns_to_process = df_supplementary_s4.columns[1:]

with warnings.catch_warnings():
    warnings.filterwarnings('ignore', message='Setting an item of incompatible dtype is deprecated and will raise an error in a future version of pandas. Value.*has dtype incompatible with float64, please explicitly cast to a compatible dtype first.')
    for col in columns_to_process:
        formatted_name = format_column_name_for_replacement(col)
        df_supplementary_s4[col] = pd.to_numeric(df_supplementary_s4[col], errors='coerce')
        df_supplementary_s4.loc[df_supplementary_s4[col] < 1, col] = np.nan
        df_supplementary_s4.loc[df_supplementary_s4[col] >= 1, col] = formatted_name

df_supplementary_s4['tissue_or_cell'] = df_supplementary_s4.iloc[:, 1:].apply(
    lambda row: '; '.join(row.dropna().astype(str)), axis=1
)

df_s4_for_map = df_supplementary_s4[['id', 'tissue_or_cell']].copy()
tissue_or_cell_map = df_s4_for_map.set_index('id')['tissue_or_cell']
df_result['tissue_or_cell'] = df_result['original_orf_id'].map(tissue_or_cell_map)

df_result['original_sequence']='aa;nt'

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
    evidences = [e.strip() for e in evidence_string.split(';') if e.strip()]
    experimental_keywords = ['MS', 'MS-HLA', 'CRISPR', 'Proteomics']
    if any(keyword in evidences for keyword in experimental_keywords):
        return 'Experimental'
    translational_keywords = ['Ribo-seq']
    if any(keyword in evidences for keyword in translational_keywords):
        return 'Translational Evidence'
    literature_keywords = ['Literature', 'Databases']
    if any(keyword in evidences for keyword in literature_keywords):
        return 'Literature'
    computational_keywords = ['Computer Predictions']
    if any(keyword in evidences for keyword in computational_keywords):
        return 'Computational'
    return evidence_string

df_result['anotation_score'] = df_result['evidence'].apply(get_anotation_score)
df_result['anotation_score'] = df_result['anotation_score'].astype('category')

def process_evidence(evidence_string):
    if pd.isna(evidence_string) or evidence_string == 'No Evidence':
        return 'No Evidence'
    split_values = [item.strip() for item in str(evidence_string).split(';')]
    split_values = sorted(list(set(split_values)))
    return ';'.join(split_values)

df_result['evidence'] = df_result['evidence'].astype(object).apply(process_evidence)
df_result['evidence'] = df_result['evidence'].astype('category')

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
