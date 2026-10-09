import pandas as pd
import os
import sys
import re
import numpy as np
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

#Download do dataset original ZIP
#zip_url = 'https://www.science.org/doi/suppl/10.1126/science.ado6670/suppl_file/science.ado6670_data_s1_to_s4.zip'
#download_and_unzip(path_dataset, zip_url,'https://www.science.org/doi/10.1126/science.ado6670')



#Dataset file name
dataset='MetamORF_Hsapiens_12+5.bed' 
dataset=os.path.join(path_dataset, dataset)
dataset_s2='MetamORF_Hsapiens_nt.fasta' 
dataset_s2=os.path.join(path_dataset, dataset_s2)
dataset_s3='MetamORF_Hsapiens_aa.fasta' 
dataset_s3=os.path.join(path_dataset, dataset_s3)

#read the file (excel, csv or txt)
pd_dataset = pd.read_csv(dataset, sep='\t', header=None)
#pd_dataset = pd.read_csv(dataset_path, sep=",")
#pd_dataset = pd.read_csv(dataset_path, sep="\t")


#add header to columns
pd_dataset.columns = ['chrom', 'chromStart', 'chromEnd', 'name', 'score', 'strand', 'thickStart', 'thickEnd', 'itemRgb', 'blockCount', 'blockSizes', 'ensembl_transcript_ids', 'transcript_biotypes', 'cell_types', 'orf_annotations', 'kozak_contexts']

#add the aa and nt sequences using fasta in the bed file  - standardized defined in line 17 and 18 column B table ncORF_metada_info
nt_dict = {}
biotype_dict = {}
for rec in SeqIO.parse(dataset_s2, "fasta"):
    parts = rec.id.split('|')
    if len(parts) >= 2:
        orf_id = parts[1]
        biotype_dict[orf_id] = parts[0]
        nt_dict[orf_id] = str(rec.seq)
aa_dict = {
    rec.id.split('|')[1]: str(rec.seq)
    for rec in SeqIO.parse(dataset_s3, "fasta")
    if '|' in rec.id
}
pd_dataset['orf_biotype']      = pd_dataset['name'].map(biotype_dict)
pd_dataset['orf_sequence_nt']  = pd_dataset['name'].map(nt_dict)
pd_dataset['orf_sequence_aa']  = pd_dataset['name'].map(aa_dict)

#delete the chr from the chromosome lines
pd_dataset["chrom"] = pd_dataset["chrom"].str.replace("^chr", "", regex=True)

#aa and nt size counting - standardized defined in line 15 and 16 column B table ncORF_metada_info
pd_dataset["aa_orf_length"] = pd_dataset["orf_sequence_aa"].str.len()

#columns ensembl_transcript_ids - standardized defined in line 19 column B table ncORF_metada_info
if 'ensembl_transcript_ids' in pd_dataset.columns:
    def limpar_transcript(valor):
        if pd.isna(valor):
            return valor  
        valor = str(valor).strip()
        if valor == "0 UNKNOWN_TRANSCRIPT":
            return ""  
        if valor.startswith("0 "):
            return valor[2:]  
        return valor  
    pd_dataset['ensembl_transcript_ids'] = pd_dataset['ensembl_transcript_ids'].apply(limpar_transcript)

def clean_ensembl_cell(val):
    if pd.isna(val):
        return ""  
    s = str(val).strip()
    if not s:
        return ""
    s_upper = s.upper()
    idx_enst = s_upper.find("ENST")
    idx_unk  = s_upper.find("UNKNOWN_TRANSCRIPT")
    idxs = [i for i in (idx_enst, idx_unk) if i != -1]
    if idxs:
        s = s[min(idxs):]
    tokens = [t for t in s.replace(" ", "").split(",") if t]
    tokens = [t for t in tokens if t.upper() != "UNKNOWN_TRANSCRIPT"]
    for t in tokens:
        if re.fullmatch(r"ENST\d+(?:\.\d+)?", t):
            return t + ","
    return ""
pd_dataset["ensembl_transcript_ids"] = pd_dataset["ensembl_transcript_ids"].apply(clean_ensembl_cell)
pd_dataset["ensembl_transcript_ids"] = (
    pd_dataset["ensembl_transcript_ids"]
    .astype(str)          
    .str.rstrip(",")    
)

#columns orf_annotation, kozak_contexts and transcripts_biotypes - standardized defined in line 5, 45 and 23 column B table ncORF_metada_info
columns_to_clear = ['orf_annotations', 'kozak_contexts', 'transcript_biotypes']
prohibited_characters = ['-', '_', '.']
for coluna in columns_to_clear:
    if coluna in pd_dataset.columns:
        pd_dataset[coluna] = pd_dataset[coluna].apply(
            lambda x: '' if any(c in str(x) for c in prohibited_characters) else x
        )

#columns orf_annotations and cell_types ; - standardized defined in line 5 and 35 column B table ncORF_metada_info
columns_to_replace = ['orf_annotations', 'cell_types']
for coluna in columns_to_replace:
    if coluna in pd_dataset.columns:
        pd_dataset[coluna] = pd_dataset[coluna].astype(str).apply(
            lambda x: x.replace(',', ';') if pd.notna(x) else x
        )

#delete columns that will not be used
delete = ['score', 'thickStart', 'thickEnd', 'itemRgb', 'blockCount', 'blockSizes','orf_biotype']
pd_dataset = pd_dataset.drop(columns=delete)

#Rename columns for unification - standardized defined in table ncORF_metada_info, column B
pd_dataset_dict = {
    'chrom': 'Chr',
    'chromStart': 'Start',
    'chromEnd': 'End',
    'name': 'original_orf_id',
    'strand': 'Strand',
    'ensembl_transcript_ids': 'transcript_id',
    'transcript_biotypes': 'transcript_biotype',
    'cell_types': 'tissue_or_cell',
    'kozak_contexts': 'Kozak',
    'orf_sequence_nt': 'nt_orf_sequence',
    'orf_sequence_aa': 'aa_orf_sequence',
    'orf_annotations': 'original_orf_type'
}
pd_dataset = pd_dataset.rename(columns=pd_dataset_dict)

#removed * in the finish of sequence 
pd_dataset['aa_orf_sequence'] = pd_dataset['aa_orf_sequence'].astype(str).str.replace('*', '', regex=False)
pd_dataset['aa_orf_length'] = pd_dataset['aa_orf_sequence'].apply(
    lambda x: len(x) if pd.notna(x) and x.lower() != 'nan' and x != '' else np.nan
)

def define_orf_type(original_orf_type):


    if original_orf_type is None:
        return "ncORF"

    if isinstance(original_orf_type, str):
        import re
        tipos = set(
            x.strip()
            for x in re.split(r"[;,|]", original_orf_type)
            if x.strip()
        )
    else:
        tipos = set(original_orf_type)

    # 1º
    if "Overlapping" in tipos:
        if "Downstream" in tipos:
            return "doORF"
        if "Upstream" in tipos:
            return "uoORF"

    # 2º
    if "Downstream" in tipos:
        return "dORF"

    # 3º
    if "Upstream" in tipos:
        return "uORF"

    # 4º
    if "Pseudogene" in tipos:
        return "Pseudo-ORF"

    # 5º
    if "ncRNA" in tipos:
        return "PT"

    # 6º
    if "CDS" in tipos:
        return "intORF"

    # 7º
    if "InCDS" in tipos:
        return "intORF"

    # 8º
    if "NewCDS" in tipos:
        return "intORF"

    # 9º
    if "Intergenic" in tipos:
        return "LncRNA-ORF"

    # 10º
    if "ncRNA" in tipos:
        return "PT"

    # 11º
    if "sORF" in tipos:
        return "ncORF"

    # 12º
    if "Intronic" in tipos:
        return "ncORF"

    # 13º
    if "Alternative" in tipos:
        return "ncORF"

    # 14º-16º
    if "NMD" in tipos:
        return "ncORF"

    if "NSD" in tipos:
        return "ncORF"

    return "ncORF"

pd_dataset["orf_type"] = pd_dataset["original_orf_type"].apply(define_orf_type)

#include reference columns - standardized defined in table ncORF_metada_info, column B
pd_dataset['original_genome_version'] = 'GRCh38'
pd_dataset["evidence"] = "Ribo-seq"
pd_dataset["original_evidence"] = "Ribo-seq"
pd_dataset["original_sequence"] = "aa;nt"
pd_dataset["DOI"] = "https://doi.org/10.1093/database/baab032"
pd_dataset["paper_title"] = "MetamORF: a repository of unique short open reading frames identified by both experimental and computational approaches for gene and metagene analyses"
pd_dataset["paper_link"] = "https://academic.oup.com/database/article/doi/10.1093/database/baab032/6307706#supplementary-data"
pd_dataset["paper_citation"] = "MetamORF (2021)"

#creating our orf_name
#(2) author
#(2) year
#().....
orf_reference='metamorfdb21orf'
pd_dataset["orf_name"] = orf_reference + "_" + (pd_dataset.reset_index().index + 1).astype(str)



df_result=pd_dataset


########################################################################################################################################################################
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



