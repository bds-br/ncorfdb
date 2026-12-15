import pandas as pd
import os
import sys
import re
from datetime import datetime


# Adding the folder ../../util
project_root = os.path.abspath(os.path.join(os.path.dirname("file")))
if project_root not in sys.path:
    sys.path.insert(0, project_root)

# --- Configuration ---
# Paths
path_dataset = 'dataset'
path_result = '../../metadata/'
# Kore is the directory name
kore = os.path.basename(os.path.dirname(os.path.abspath(__file__)))
os.makedirs(path_dataset, exist_ok=True)
os.makedirs(path_result, exist_ok=True)


kore_s4_xlsm_path = "Table S4.xlsx"
kore_s4_xlsm_path = os.path.join(path_dataset, kore_s4_xlsm_path)
kore_s4 = pd.ExcelFile(kore_s4_xlsm_path)

kore_s4_index = pd.read_excel(kore_s4_xlsm_path, sheet_name="Supplementary table 4.1 ", header=3)
kore_s4_dataset_presence = pd.read_excel(kore_s4_xlsm_path, sheet_name="Supplementary table 4.3", header=1)

"""Index contains the information of which cell lines were used in each dataset

Presence contains 0 or 1 depending on whether the sORF was present in the dataset.

We need to find a way to connect the presence tab to the cell line used.

However, the name of the datasets are slightly different in both.
"""

del kore_s4_index["Dataset index"]
del kore_s4_index["GEO ID"]
del kore_s4_index["Cell types "]
del kore_s4_index["Number of samples"]
del kore_s4_index["Authors"]

kore_s4_index

kore_s4_dataset_presence.columns = kore_s4_dataset_presence.columns.astype(str)

kore_s4_dataset_presence.columns

"""Some column names do not match the index, so names should be corrected."""

kore_s4_dataset_presence_renamed = kore_s4_dataset_presence.rename(columns={'20703300_s5':'20703300',
                                                                            '22367541_s5':'22367541',
                                                                            '2430102_s5':'24301020',
                                                                            '25079319_s5':'25079319',
                                                                            '25159147_22836135_s2':'25159147_22836135',
                                                                            '25263593':'25263593',
                                                                            '25273840_s1':'25273840',
                                                                            '25366541_s5':'25366541',
                                                                            '25378630_s5':'25378630',
                                                                            '25621764_s3':'25621764',
                                                                            '25657249':'25657249',
                                                                            '25719440':'25719440',
                                                                            '26046440':'26046440',
                                                                            '26297486':'26297486',
                                                                            '26338483':'26338483',
                                                                            '26399832':'26399832',
                                                                            '26538417':'26538417',
                                                                            '26595770':'26595770',
                                                                            '26599541_s5':'26599541',
                                                                            '26729373':'26729373',
                                                                            '26878238':'26878238',
                                                                            '26898226':'26898226',
                                                                            '26926465':'26926465',
                                                                            '27052171':'27052171',
                                                                            '27058758':'27058758',
                                                                            '27259150':'27259150',
                                                                            '27525483':'27525483',
                                                                            '27613579_s5':'27613579',
                                                                            '27681415':'27681415',
                                                                            '28106072':'28106072',
                                                                            '28108655_s5':'28108655',
                                                                            '28274951':'28274951',
                                                                            '28323820':'28323820',
                                                                            '28460002_s5':'28460002',
                                                                            '28510592_s5':'28510592',
                                                                            '28520920_s4':'28520920',
                                                                            '28578850_25989971':'28578850_25989971',
                                                                            '28825667':'28825667',
                                                                            '29141229':'29141229',
                                                                            '29170441_s5':'29170441',
                                                                            '29321322':'29321322',
                                                                            '29529302':'29529302',
                                                                            '31155234':'31155234'})
kore_s4_dataset_presence_renamed

kore_s4_dataset_presence_renamed.columns

kore_s4_dataset_presence_renamed

"""Padronizando as colunas"""

kore_s4_index.info()

kore_s4_index["Cell lines used"].unique()

kore_s4_index["Disease\n (From ATCC resource)"].unique()

kore_s4_index["Tissue"].unique()

#standardized based on line 35, column I, table ncORF_metadata_info)
kore_cell_name_conversion = {'HeLa cells'                            : 'HeLa',
                             'PC3 Cell'                              : 'PC3',
                             'Human Foreskin Fibroblast Cell'        : 'Human foreskin fibroblast',
                             'BJ cells'                              : 'BJ',
                             'BJ Primary Fibroblast Cell,Cybrid Cell': 'BJ Primary Fibroblast;Cybrid cell', #Replacing , for ;
                             'KOPT-K1 cells'                         : 'KOPT-K1 cell line',
                             'HEK293 Cell'                           : 'HEK293',
                             'HEK293,U2OS Cell'                      : 'HEK293;U2OS cell line', #Replacing , for ; and also changing name
                             'MDA-MB-231 Cell'                       : 'MDA-MB-231 cell line',
                             'EBV-transformed lymphoblastoid cells'  : 'EBV-transformed lymphoblastoid cells',
                             'HeLa Cell'                             : 'HeLa',
                             'Lymphoblastoid Cell'                   : 'Lymphoblastoid cell line',
                             'U2OS Cell'                             : 'U2OS',
                             'Embryonic Stem Cell'                   : 'Embryonic stem cell',
                             'CHL-1 Cell'                            : 'CHL-1 cell line',
                             'Fibroblast Cell'                       : 'Fibroblast cell line',
                             'RBS Cell'                              : 'RBS cell line',
                             'PC3 Cell,SUM1315 Cell,MCF10A Cell,Tumor Tissu,MCF7 Cell,T47D Cell,MDA-MB-231 Cell,' :'PC3;SUM1315;MCF10A;Tumor tissue;MCF7;T47D;MDA-MB-231',
                             'HeLa/HBE/A549/H1299 cells'             : 'HeLa/HBE/A549/H1299',
                             'ESC Cell'                              : 'ESC cell line',
                             'CN34-parental cells'                   : 'CN34-parental cell line',
                             'A549 Cell'                             : 'A549',
                             'Human Platelets'                       : 'Human Platelets',
                             'HAP1 Cell (human near-haploid cell line)': 'HAP1 cell line',
                             'MCF10A cells'                          :'MCF10A',
                             'Huh7 cells( hepatocyte derived cellular carcinoma cell line)':'Huh7',
                             'HeLa S3 cells'                         : 'HeLa S3',
                             'CFBE cells'                            : 'CFBE',
                             'HAP-1 cell (human near-haploid cell line)':'HAP-1',
                             'MM1.S myeloma cells'                   : 'MM1.S myeloma',
                             'A549'                                  : 'A549',
                             'hES cells'                             : 'hES',
                             'HEK293 cells'                          : 'HEK293',
                             'ER,cytosol,Total cell lysate'          : None,
                             'CD19+ B cells/HEK293 cells'            : 'CD19+ B cells;HEK293',
                             'Human cardiac tissue'                  : 'Heart tissue'}

#standardized based on line 35, column I, table ncORF_metadata_info)
kore_tissue_conversion = {'Uterus; Cervix': 'Uterus; Cervix',
                          'Prostate': 'Prostate',
                          'Fibroblast': 'Fibroblast',
                          'Kidney; Embryo': 'Kidney; Embryo',
                          'Heart': 'Heart',
                          'Lung': 'Lung',
                          'Skin': 'Skin',
                          'Liver': 'Liver',
                          'Breast; Mammary gland': 'Breast; Mammary gland',
                          'Bone': 'Bone',
                          'Prostate;Breast; Mammary gland':'Prostate;Breast; Mammary gland',
                          'Uterus; Cervix;human bronchial epithelial cell line;Non-small cell lung cancer':'Uterus; Cervix;human bronchial epithelial cell line;Non-small cell lung cancer',
                          'Hepatoma and HCV':'Hepatoma and HCV',
                          'Peripheral blood':'Peripheral blood',
                          'Blastocyst-stage embryos':'Blastocyst-stage embryos',
                          '-': None}

#standardized based on line 34, column I, table ncORF_metadata_info)
kore_disease_conversion = {'Cervical carcinoma': 'Cervical carcinoma',
                           'Adenocarcinoma; Grade IV)': 'Adenocarcinoma',
                           '-': None,
                           'Skin; Foreskin': 'Skin;Foreskin',
                           'Acute lymphoblastic leukemia': 'Acute lymphoblastic leukemia',
                           'Adenocarcinoma': 'Adenocarcinoma',
                           'Osteosarcoma':'Osteosarcoma',
                           'Melanoma':'Melanoma',
                           'Cervical carcinoma;espiratory epithelial diseases ': 'Cervical carcinoma;Respiratory epithelial diseases',
                           'Lung cancer': 'Lung cancer',
                           'Derived chronic myelogenous leukemia (CML) cell line KBM-7' :'Derived chronic myelogenous leukemia (CML) cell line KBM-7',
                           'Fibrocystic Disease' :'Fibrocystic Disease',
                           'Hepatoma and HCV':'Hepatoma and HCV',
                           'Immunoglobulin A Lambda Myeloma': 'Immunoglobulin A Lambda Myeloma'}

#Rename values according to dictionaries
kore_s4_index["Cell lines used"] = kore_s4_index["Cell lines used"].map(kore_cell_name_conversion)
kore_s4_index["Disease\n (From ATCC resource)"] = kore_s4_index["Disease\n (From ATCC resource)"].map(kore_disease_conversion)
kore_s4_index["Tissue"] = kore_s4_index["Tissue"].map(kore_tissue_conversion)

kore_s4_index

#standardized based on line 42, column I, table ncORF_metadata_info
#Convert PMID to string
kore_s4_index['PMID ID'] = kore_s4_index['PMID ID'].astype(str)

# Melt wide dataset presence into long format
orf_datasets_long = kore_s4_dataset_presence_renamed.melt(id_vars=['PID'],
                                        var_name='dataset',
                                        value_name='present')

orf_datasets_long = orf_datasets_long[orf_datasets_long['present'] == 1]

orf_datasets_long["present"].unique()

orf_with_info = orf_datasets_long.merge(
    kore_s4_index,
    left_on='dataset',
    right_on='PMID ID',
    how='left'
)

orf_with_info

def clean_and_combine(series):
    all_items = set()
    for text in series.dropna():
        for item in text.split(';'):
            item = item.strip().lower()
            if item and item != '-':
                all_items.add(item)
    return ';'.join(sorted(all_items))


agg = orf_with_info.groupby('PID').agg({
    'Cell lines used': clean_and_combine,
    'Disease\n (From ATCC resource)': clean_and_combine,
    'Tissue': clean_and_combine
    }).reset_index()

agg

kore_s6_path = "Table S6.xlsx"

kore_s6_path = os.path.join(path_dataset, kore_s6_path)
kore_s6 = pd.read_excel(kore_s6_path, header=3)

def restore_gene_symbol(value):
    if isinstance(value, (pd.Timestamp, datetime)):
        return f"{value.strftime('%b').upper()} {value.day}"
    return value

kore_s6['Gene'] = kore_s6['Gene'].map(restore_gene_symbol).astype('string')

kore_s6

#standardized based on line 22,19,18,16,5 and 36, column I, table ncORF_metadata_info)
kore_renamed = kore_s6.rename(columns={'Gene': 'gene_name', 'Transcripts': 'transcript_id',
                                       'Protein sequence': 'aa_orf_sequence', 'Protein length': 'aa_orf_length',
                                       'ORF biotype': 'original_orf_type', 'Genomic coordinate': 'genomic_coordinates',
                                       'Evidence': 'evidence'})

kore_renamed = kore_renamed.drop(columns=['P01', 'P02','P03', 'P04', 'P05','P06', 'P07',
                                          'P08', 'P09','P10', 'P11','P12', 'P13','P14',
                                          'P15', 'P16', 'P17'])

kore_renamed.info()


kore_renamed['evidence'] = kore_renamed['evidence'].str.replace('|', ';')

kore_renamed['evidence'] = kore_renamed['evidence'].str.replace('Proteomics', 'MS')

kore_renamed

kore_s6_tissue = pd.merge(kore_renamed, agg, how='left', left_on='Protein accession', right_on='PID')
kore_s6_tissue

#standardized defined in line 34, column I, table ncORF_metadata_info
kore_s6_tissue_renamed = kore_s6_tissue.rename(columns={"Disease\n (From ATCC resource)": "disease_original",
                                                        "Cell lines used": "cell_type",
                                                        "Tissue": "tissue"})
#
kore_s6_tissue_renamed

"""Padronizing columns"""

for col in kore_s6_tissue_renamed:
    print(f"- {col}")

# Renaming columns with the same padronized name
import pandas as pd

# Combine columns and check if they are present
def combine_columns(df, new_col, source_cols, separator="; "):
    existing_cols = [col for col in source_cols if col in df.columns]
    if existing_cols:
        df[new_col] = df[existing_cols].apply(
            lambda x: separator.join(str(val) for val in x if pd.notna(val)), axis=1)
        df.drop(existing_cols, axis=1, inplace=True)
    return df

# 1. functional_information (standardized based on the line 46,column I, table ncORF_metadata_info))
functional_cols = [
    'Total peptide count', 'Total PSMs', 'InterPro description', 'InterPro ID',
    'Domain annotation', 'netGPI-1.1 Glycosylphosphatidylinositol (GPI) anchor prediction',
    'TMHMM 2.0 Prediction of transmembrane helices in protein (Significance (> 18) | No. of predicted transmembrane helices)',
    'TargetP-2.0 localization prediction', 'Median IUPred score',
    'Percentage disorder content (Residues with IUPred >= 0.5 / Total residues)*100',
    'MS score', 'TE score', 'Ampep Score', 'Number of members in Family',
    'n_datasets', 'ORFeome3', 'gencode', 'pseudogene_ov', 'CDS_ov', 'CDS_as_ov'
]
kore_s6_tissue_renamed = combine_columns(kore_s6_tissue_renamed, 'functional_information', functional_cols)

# 2. conservation (standardized based on line 43, column I, table ncORF_metadata_info)
conservation_cols = [
    '% Conservation (Fraction of ORF region covered by postions with positive conservation score)',
    'Average phylop conservation score of nucleotides in sORF',
    'Is conserved?', 'AAcons_rn6', 'AAcons_mm10'
]
kore_s6_tissue_renamed = combine_columns(kore_s6_tissue_renamed, 'conservation', conservation_cols)

# 3. signal_peptide (standardized based on line 44, column I, table ncORF_metadata_info)
signal_cols = [
    'DeepTMHMM Transmembrane protein prediction',
    'SignalP-6.0 Prediction of signal peptides (Cleavage site)',
    'Transmembrane Domains'
]
kore_s6_tissue_renamed = combine_columns(kore_s6_tissue_renamed, 'signal_peptide', signal_cols)

# 6. orf_id (standardized based on line 10, column I, table ncORF_metadata_info)
orf_name_cols = ['orf_name', 'all_orf_names']
kore_s6_tissue_renamed = combine_columns(kore_s6_tissue_renamed, 'orf_id', orf_name_cols, separator="|")

# 7. gene_biotype (standardized based on line 23, column I, table ncORF_metadata_info)
gene_biotype_cols = ['gene_biotype', 'all_gene_biotypes']
kore_s6_tissue_renamed = combine_columns(kore_s6_tissue_renamed, 'gene_biotype', gene_biotype_cols, separator="|")

# Rename not combined columns (standardized based on line 11, 12, 13, 14, 18, 16, 17, 45, 42, 34, 38, 39, 40, 41, 24, 25, 26 and 35, column I, table ncORF_metadata_info)
simple_renames = {
    'Protein accession': 'protein_id',
    'Chr': 'Chr',
    'Start': 'Start',
    'End': 'End',
    'Strand': 'Strand',
    'aa_orf_sequence': 'aa_orf_sequence',
    'aa_orf_length': 'aa_orf_length',
    'nt_orf_sequence': 'nt_orf_sequence',
    'Kozak': 'Kozak',
    'Overall confidence': 'overall_confidence',
    'Dataset detected (N = 45)': 'dataset',
    'disease': 'disease',
    'DOI': 'DOI',
    'paper_link': 'paper_link',
    'paper_title': 'paper_title',
    'paper_citation': 'paper_citation',
    'all_transcripts': 'all_transcripts',
    'all_genes': 'all_genes',
    'all_gene_names': 'all_gene_names',
    'representative_organism': 'representative_organism',
    'start_codon': 'start_codon',
    'Samples/Tissues detected': 'tissue',
    'Cell lines used': 'cell_type',
}

final_renames = {old: new for old, new in simple_renames.items() if old in kore_s6_tissue_renamed.columns}
kore_s6_tissue_renamed = kore_s6_tissue_renamed.rename(columns=final_renames)

# Final check
print("Final columns:", kore_s6_tissue_renamed.columns.tolist())

##Removing columns
columns_to_drop = [
    'PID',
    'cluster ID',
    'High-efficiency TIS motif',
    'Proteomics confidence',
    'Ribo-seq confidence',
    'Samples detected (N = 637)',
    'OpenProt Id',
    'Domain: start - end',
    'included_ORF_isoforms',
    'included_ORF_isoforms_ov90',
    'main_isoform',
    'phaseI_id',
    'phaseI_biotype',
    'iorf_id',
    'Median TPM expression  (Expressed samples)',
    'Dataset deteted (N = 45)'
]

# Filtring only the present in DataFrame columns
existing_columns_to_drop = [col for col in columns_to_drop if col in kore_s6_tissue_renamed.columns]

kore_s6_tissue_renamed = kore_s6_tissue_renamed.drop(existing_columns_to_drop, axis=1)

# Checking final columns
print(" Final columns from DataFrame:")
print(kore_s6_tissue_renamed.columns.tolist())

kore_s6_tissue_renamed

# Adding reference columns in DataFrame
#standardized defined in line 3, column I, table ncORF_metadata_info
kore_s6_tissue_renamed["original_sequence"] = "aa;nt"
kore_s6_tissue_renamed["Species"] = "Homo sapiens"
#standardized defined in line 38,40,39 and 21 column I, respectively, table ncORF_metadata_info
kore_s6_tissue_renamed["DOI"] = "https://doi.org/10.1093/gpbjnl/qzaf004"
kore_s6_tissue_renamed["paper_title"] = "Identification of Small Open Reading Frame-encoded Proteins in the Human Genome"
kore_s6_tissue_renamed["paper_link"] = "https://academic.oup.com/gpb/article/23/1/qzaf004/8005233"
kore_s6_tissue_renamed["paper_citation"] = "Kore_et_al (2025)"

#standardized defined in line 6, column I, table ncORF_metadata_info
autor_year = "kore25"  # Pattern: first part of last name + year
kore_s6_tissue_renamed["orf_name"] = autor_year + "_orf" + (kore_s6_tissue_renamed.reset_index().index + 1).astype(str)


# Results
print("\nColumns added/updated:")
print(kore_s6_tissue_renamed[["orf_name", "original_sequence", "Species", "DOI", "paper_citation"]].head(2))

"""##Checking data"""



#standardized defined in line 46, column I, table ncORF_metadata_info
#changing name of columns
kore_s6_tissue_renamed = kore_s6_tissue_renamed.rename(columns={'Peptide': 'functional_information'})
print(kore_s6_tissue_renamed.columns)

print(kore_s6_tissue_renamed.columns.tolist())

# Checking the exact name of TMHMM column
#standardized defined in line 46, column I, table ncORF_metadata_info
print("available columns:")
for col in kore_s6_tissue_renamed.columns:
    if 'TMHMM' in col:
        print(f"Collumn TMHMM found: '{col}'")


tmhmm_col_name = 'TMHMM 2.0 Prediction of transmembrane helices in protein \n(Significance (> 18) | No. of predicted transmembrane helices)'

#adding it in functional
func_info_str = kore_s6_tissue_renamed['functional_information'].astype(str).replace('nan', '')
tmhmm_str = kore_s6_tissue_renamed[tmhmm_col_name].astype(str).replace('nan', '')

# Combining
combined = []
for func, tmhmm in zip(func_info_str, tmhmm_str):
    if func and tmhmm:
        combined.append(f"{func} | TMHMM: {tmhmm}")
    elif func:
        combined.append(func)
    elif tmhmm:
        combined.append(f"TMHMM: {tmhmm}")
    else:
        combined.append(np.nan)

kore_s6_tissue_renamed['functional_information'] = combined

print(kore_s6_tissue_renamed[['functional_information', tmhmm_col_name]].head(10))

print(kore_s6_tissue_renamed.columns.tolist())

"""##getting chr, start and (standardized defined in line 11, 12 and 13, column I, table ncORF_metadata_info)

"""

# Checking the data format in the column 'genomic_coordinates' to get infos for 'chr', 'start' and 'end' columns
print("Examples from 'genomic_coordinate' column:")
print(kore_s6_tissue_renamed['genomic_coordinates'].head(10).values)

# Check common patterns
sample_value = kore_s6_tissue_renamed['genomic_coordinates'].iloc[0] if not kore_s6_tissue_renamed['genomic_coordinates'].isna().all() else "N/A"
print(f"\nFormat example: {sample_value}")

#extracting informations
kore_s6_tissue_renamed['Chr'] = kore_s6_tissue_renamed['genomic_coordinates'].str.extract(r'(chr[0-9XYM]+)')
kore_s6_tissue_renamed['Start'] = kore_s6_tissue_renamed['genomic_coordinates'].str.extract(r':(\d+)-')
kore_s6_tissue_renamed['End'] = kore_s6_tissue_renamed['genomic_coordinates'].str.extract(r'-(\d+)')

# Convert start and end to numeric integers
kore_s6_tissue_renamed['Start'] = pd.to_numeric(kore_s6_tissue_renamed['Start'], errors='coerce').astype('Int64')
kore_s6_tissue_renamed['End'] = pd.to_numeric(kore_s6_tissue_renamed['End'], errors='coerce').astype('Int64')

# Verify the extraction
print("Extraction results:")
print(f"Chr: {kore_s6_tissue_renamed['Chr'].notna().sum()} values extracted")
print(f"Start: {kore_s6_tissue_renamed['Start'].notna().sum()} values extracted")
print(f"End: {kore_s6_tissue_renamed['End'].notna().sum()} values extracted")

# Show examples of extracted data
print("Sample of extracted genomic coordinates:")
sample_data = kore_s6_tissue_renamed[['genomic_coordinates', 'Chr', 'Start', 'End']].head(10)
print(sample_data)

# Check data types
print("\nData types:")
print(f"Chr: {kore_s6_tissue_renamed['Chr'].dtype}")
print(f"Start: {kore_s6_tissue_renamed['Start'].dtype}")
print(f"End: {kore_s6_tissue_renamed['End'].dtype}")

# Extract just the chromosome number (remove 'chr' prefix)
kore_s6_tissue_renamed['Chr'] = kore_s6_tissue_renamed['Chr'].astype(str).str.replace('chr', '', regex=False)
print("Chromosome numbers extracted successfully!")

kore_s6_tissue_renamed

print(kore_s6_tissue_renamed.columns.tolist())

columns_to_drop = ['genomic_coordinates','TMHMM 2.0 Prediction of transmembrane helices in protein \n(Significance (> 18) | No. of predicted transmembrane helices)','protein_id']
kore_s6_tissue_renamed = kore_s6_tissue_renamed.drop(columns_to_drop, axis=1)

print(kore_s6_tissue_renamed.columns.tolist())

print(kore_s6_tissue_renamed[['functional_information']])

#removing duplicated column
print("Colunas atuais:")
current_cols = kore_s6_tissue_renamed.columns.tolist()
for i, col in enumerate(current_cols):
    print(f"{i}: {col}")

# Rename duplicated column
new_column_names = []
functional_info_count = 0

for col in current_cols:
    if col == 'functional_information':
        functional_info_count += 1
        if functional_info_count == 1:
            new_column_names.append('functional_information_1')
        else:
            new_column_names.append('functional_information_2')
    else:
        new_column_names.append(col)

kore_s6_tissue_renamed.columns = new_column_names

print("\nColumns after renaming:")
for i, col in enumerate(kore_s6_tissue_renamed.columns):
    print(f"{i}: {col}")

# remove the second
kore_s6_tissue_renamed = kore_s6_tissue_renamed.drop(columns=['functional_information_2'])

print("\nColumns after removal:")
print(kore_s6_tissue_renamed.columns.tolist())

#rename for padronized back name again
kore_s6_tissue_renamed = kore_s6_tissue_renamed.rename(columns={'functional_information_1': 'functional_information'})

"""##adding orf_type and subtype column (standardized defined in line 7, 8 and 9, column I, table ncORF_metadata_info)

"""


# creating the new column orf_type
kore_s6_tissue_renamed['original_orf_type'] = kore_renamed['original_orf_type']
kore_s6_tissue_renamed['orf_type'] = kore_s6_tissue_renamed['original_orf_type']


# changing biotypes padronized
kore_s6_tissue_renamed['orf_type'] = kore_s6_tissue_renamed['orf_type'].replace({
    'Intergenic-lncRNA': 'LncRNA-ORF',
    'Gene overlapping-lncRNA': 'LncRNA-ORF',
    'Antisense-lncRNA': 'LncRNA-ORF',
    'Pseudogene': 'Pseudo-ORF',
    "5'UTR": 'uORF',
    "3'UTR": 'dORF',
    "3'UTR-CDS_overlap": 'doORF',
    "5'UTR-CDS_overlap": 'uoORF',
    'TEC': 'ncORF'
})

#  checking the results
print("Values after changes:")
print(kore_s6_tissue_renamed['orf_type'].value_counts())

# Creating column orf_subtype
kore_s6_tissue_renamed['orf_subtype'] = 'No Subtype'

mask = kore_s6_tissue_renamed['original_orf_type'].isin([
    'Intergenic-lncRNA'
])

kore_s6_tissue_renamed.loc[mask, 'orf_subtype'] = 'LincRNA-ORF'

mask = kore_s6_tissue_renamed['original_orf_type'].isin([
    'Antisense-lncRNA'
])

kore_s6_tissue_renamed.loc[mask, 'orf_subtype'] = 'Antisense-ORF'

print("Unique value:")
print(kore_s6_tissue_renamed['orf_subtype'].value_counts())


"""##fixing padronizing in disease and tissue"""

print("unique values:")
print(kore_s6_tissue_renamed['disease_original'].value_counts())

print(kore_s6_tissue_renamed[['disease_original']].value_counts())

#padronizing name of desease and creating a new columns (based in line 32, 33, 34, column I, table ncORF_metadata_info)
import re

# Dictionary for disease
disease_patterns = {
    'cancer': [
        r'adenocarcinoma', r'carcinoma', r'leukemia', r'lymphoma', r'melanoma',
        r'sarcoma', r'myeloma', r'glioma', r'blastoma', r'cancer'
    ]
}

def classify_disease_real_names(disease_string):
    if pd.isna(disease_string):
        return '', ''

    diseases = str(disease_string).split(';')
    cancer_types = []
    other_diseases = []

    for disease in diseases:
        disease = disease.strip()
        is_cancer = False

        # Verificar se é câncer
        for pattern in disease_patterns['cancer']:
            if re.search(pattern, disease, re.IGNORECASE):
                cancer_types.append(disease)
                is_cancer = True
                break

        # if not cancer, keep in other_diseases
        if not is_cancer:
            other_diseases.append(disease)

    #main classification
    if cancer_types:
        disease_category = 'cancer'
        subtypes = '; '.join(cancer_types)
    elif other_diseases:
        disease_category = '; '.join(other_diseases)
        subtypes = '; '.join(other_diseases)
    else:
        disease_category = ''
        subtypes = ''

    return disease_category, subtypes

# Apply classification
classification = kore_s6_tissue_renamed['disease_original'].apply(classify_disease_real_names)
kore_s6_tissue_renamed['disease'] = classification.apply(lambda x: x[0])
kore_s6_tissue_renamed['disease_subtype'] = classification.apply(lambda x: x[1])

print(kore_s6_tissue_renamed[['disease']].value_counts())

# padronizing disease names
mask = kore_s6_tissue_renamed['disease'].str.contains('fibrocystic disease', case=False, na=False)
kore_s6_tissue_renamed.loc[mask, 'disease'] = 'fibrocystic disease'

# checking the results
print("unique values after replacement:")
print(kore_s6_tissue_renamed['disease'].value_counts().head(10))

print(kore_s6_tissue_renamed[['disease_subtype']].value_counts())

print(kore_s6_tissue_renamed[['tissue']])

#removing duplicated column
print("Colunas atuais:")
current_cols = kore_s6_tissue_renamed.columns.tolist()
for i, col in enumerate(current_cols):
    print(f"{i}: {col}")

# Rename duplicated column
new_column_names = []
functional_info_count = 0

for col in current_cols:
    if col == 'tissue':
        functional_info_count += 1
        if functional_info_count == 1:
            new_column_names.append('tissue_1')
        else:
            new_column_names.append('tissue_2')
    else:
        new_column_names.append(col)

kore_s6_tissue_renamed.columns = new_column_names

print("\nColumns after renaming:")
for i, col in enumerate(kore_s6_tissue_renamed.columns):
    print(f"{i}: {col}")

# remove the second
kore_s6_tissue_renamed = kore_s6_tissue_renamed.drop(columns=['tissue_1'])

print("\nColumns after removal:")
print(kore_s6_tissue_renamed.columns.tolist())

#rename for padronized back name again
kore_s6_tissue_renamed = kore_s6_tissue_renamed.rename(columns={'tissue_2': 'tissue'})

print(kore_s6_tissue_renamed.columns.tolist())

#removing not necessary columns
kore_s6_tissue_renamed = kore_s6_tissue_renamed.drop(columns=['overall_confidence'])

kore_s6_tissue_renamed

"""##creating original_evidence column to standardize (defined in line 36, column I, table ncORF_metadata_info)

"""

# evidence column merged
kore_s6_tissue_renamed['evidence_combined'] = (
    kore_s6_tissue_renamed['evidence']
    .combine_first(kore_s6_tissue_renamed['Evidence from published studies'])
)

#rename and remove the old column if you want
kore_s6_tissue_renamed = kore_s6_tissue_renamed.drop('evidence', axis=1)
kore_s6_tissue_renamed = kore_s6_tissue_renamed.rename(columns={'evidence_combined': 'evidence'})

kore_s6_tissue_renamed['original_evidence'] = kore_s6_tissue_renamed['evidence']

print(kore_s6_tissue_renamed.columns.tolist())

kore_s6_tissue_renamed = kore_s6_tissue_renamed.drop(columns=['Evidence from published studies'])

print(kore_s6_tissue_renamed.columns.tolist())

print(kore_s6_tissue_renamed['evidence'].value_counts().head(10))

"""#merging tissue and cell_type column (standardized defined in line 35, column I, table ncORF_metadata_info)

"""

kore_s6_tissue_renamed['tissue_or_cell'] = kore_s6_tissue_renamed['tissue'] + '; ' + kore_s6_tissue_renamed['cell_type']

#checking the results
print("first lines of new column:")
print(kore_s6_tissue_renamed[['tissue', 'cell_type', 'tissue_or_cell']].head(10))


kore_s6_tissue_renamed = kore_s6_tissue_renamed.drop(columns=['Species','tissue','cell_type'])

print(kore_s6_tissue_renamed.columns.tolist())

print(kore_s6_tissue_renamed[['original_orf_type']].head(10))

"""#Standadizing orf_type column"""

print(kore_s6_tissue_renamed['orf_type'].value_counts().head(10))

kore_s6_tissue_renamed['orf_type'] = kore_s6_tissue_renamed['orf_type'].replace(
    'processed transcript',
    'Processed Transcript'
)

#checking the results
print(kore_s6_tissue_renamed['orf_type'].value_counts().head(10))

# Including original_genome_version column (standardized defined in line 53, column I, table ncORF_metadata_info)
kore_s6_tissue_renamed["original_genome_version"] = "GRCh38.p13"

df_result=kore_s6_tissue_renamed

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
output_filename = f"{kore}.txt"
output_path = os.path.join(path_result, output_filename)
print(f"Saving processed data to {output_path}...")
df_result.to_csv(output_path, sep=',', index=False)
print("Done.")

