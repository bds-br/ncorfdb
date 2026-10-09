import pandas as pd
import os
import sys
import re
import gzip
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

print("Open Files")
#Dataset file name
dataset='SmProt2_human_Ribo.txt' 
dataset=os.path.join(path_dataset, dataset)
dataset_s2='SmProt2_human_RiboResults.txt' 
dataset_s2=os.path.join(path_dataset, dataset_s2)
dataset_s3='SmProt2_human_Ribo.fa' 
dataset_s3=os.path.join(path_dataset, dataset_s3)
dataset_s4='SmProt2_circRNAtranslationSet.txt' 
dataset_s4=os.path.join(path_dataset, dataset_s4)
dataset_s5='SmProt2_DiseaseSpecificPEP.txt' 
dataset_s5=os.path.join(path_dataset, dataset_s5)
dataset_s6='SmProt2_KnownDatabase.annotation.txt' 
dataset_s6=os.path.join(path_dataset, dataset_s6)
dataset_s7='SmProt2_LiteratureMining.annotation.txt' 
dataset_s7=os.path.join(path_dataset, dataset_s7)

#read the file (excel, csv or txt)
pd_dataset = pd.read_csv(dataset, sep='\t', dtype=str)
pd_dataset_s2 = pd.read_csv(dataset_s2, sep='\t', dtype=str)
pd_dataset_s3 = pd.read_csv(dataset_s3, sep='\t')
pd_dataset_s4 = pd.read_csv(dataset_s4, sep='\t')
pd_dataset_s5 = pd.read_csv(dataset_s5, sep='\t')
pd_dataset_s6 = pd.read_csv(dataset_s6, sep='\t')
pd_dataset_s7 = pd.read_csv(dataset_s7, sep='\t', dtype=str)
#pd_dataset = pd.read_csv(dataset_path, sep=",")
#pd_dataset = pd.read_csv(dataset_path, sep="\t")

print("Merge table")
#merge in tab
def open_fasta_auto(path):
    """Abre FASTA .gz ou normal automaticamente."""
    if path.endswith(".gz"):
        return gzip.open(path, "rt")
    else:
        return open(path, "r")
with open_fasta_auto(dataset_s3) as handle:
    seqs = list(SeqIO.parse(handle, "fasta"))
df_main = pd_dataset.copy()
df_results = pd_dataset_s2.copy()

df_main["ID"] = df_main["SmProtID"].astype(str)
df_results["ID"] = df_results["RiboID"].astype(str)

df_merged = df_main.merge(df_results, on="ID", how="left")
if "SmProtID" in df_merged.columns and "ID_new" in pd_dataset_s4.columns:
    df_merged["SmProtID"] = df_merged["SmProtID"].astype(str)
    pd_dataset_s4["ID_new"] = pd_dataset_s4["ID_new"].astype(str)

    df_merged = df_merged.merge(
        pd_dataset_s4,
        how="left",
        left_on="SmProtID",
        right_on="ID_new",
        suffixes=("", "_circRNA")
    )
    df_merged = df_merged.drop(columns=["ID_new"])
possible_keys_s5 = ["smPEP_ID", "smPEPID", "smPEPId"]
key_s5 = None
for k in possible_keys_s5:
    if k in pd_dataset_s5.columns:
        key_s5 = k
        break

if key_s5 is not None and key_s5 in df_merged.columns:
    df_merged[key_s5] = df_merged[key_s5].astype(str)
    pd_dataset_s5[key_s5] = pd_dataset_s5[key_s5].astype(str)

    df_merged = df_merged.merge(
        pd_dataset_s5,
        how="left",
        on=key_s5,
        suffixes=("", "_DiseasePEP")
    )
    
#column AAseq - standardized defined in line 18 column C, table ncORF_metadata_info
if 'AAseq' in df_merged.columns:
    def limpar_aa(seq):
        if pd.isna(seq):
            return seq
        seq = str(seq).strip()
        if '(GA)n' in seq:
            return ''
        if seq.endswith('*'):
            return seq[:-1]
        return seq
    df_merged['AAseq'] = df_merged['AAseq'].apply(limpar_aa)

df_merged["CellORTissue"] = df_merged["CellORTissue"].str.replace(",", ";")

#delete the chr from the chromosome lines
df_merged["Chr"] = df_merged["Chr"].str.replace("^chr", "", regex=True)


#duplication of column ORFs 
df_merged['orf_type'] = df_merged['orfType']



#delete columns that will not be used
delete = ['ORFID', 'liftOver', 'startcodon', 'synonyms', 'function', 'geneSymbol', 'EnsemblGene', 'EnsemblID', 'RefseqID','NONCODEGene', 'NONCODEID', 'Blocks', 'ID', 'RiboID', 'smPEP_ID', 'GeneSymbol', 'StartOnTrans', 'StopOnTrans', 'TISType', 'TISCounts', 'TISPvalue', 'RiboPvalue', 'smPEP_ID_circRNA', 'Organism', 'Sequence', 'transcript', 'gene', 'geneType', 'chr', 'start', 'end', 'strand', 'PEP_length', 'Datasource']
df_merged = df_merged.drop(columns=delete)



print("Include reference columns")
#include reference columns - standardized defined in column C, table ncORF_metadata_info

#df_merged["evidence"] = "MS-HLA"

df_merged["evidence"] = "Ribo-seq"
df_merged["original_evidence"] = "Ribo-seq"

df_result=df_merged

# ============================================================
# Evidence - Literature Mining
# ============================================================

print("Evidence Literature")

# ------------------------------------------------------------
# 1. Carrega arquivo
# ------------------------------------------------------------

SmProt2_LiteratureMining = os.path.join(
    path_dataset,
    "SmProt2_LiteratureMining.txt"
)

df_lit = pd.read_csv(
    SmProt2_LiteratureMining,
    sep="\t",
    dtype=str
)


# ------------------------------------------------------------
# 2. Somente Species = human
# ------------------------------------------------------------

df_lit = df_lit[
    df_lit["Species"]
    .astype("string")
    .str.strip()
    .str.lower()
    .eq("human")
].copy()


# ------------------------------------------------------------
# 3. Padroniza IDs
# ------------------------------------------------------------

df_lit["SmProtID"] = (
    df_lit["SmProtID"]
    .astype("string")
    .str.strip()
)

df_result["SmProtID"] = (
    df_result["SmProtID"]
    .astype("string")
    .str.strip()
)

df_result["evidence"] = (
    df_result["evidence"]
    .astype("string")
)



# ------------------------------------------------------------
# 4. Remove IDs vazios e duplicados do Literature
# ------------------------------------------------------------

df_lit = df_lit[
    df_lit["SmProtID"].notna()
    & df_lit["SmProtID"].ne("")
].copy()

# Se houver vários registros do mesmo SmProtID,
# mantém o primeiro.
df_lit = df_lit.drop_duplicates(
    subset="SmProtID",
    keep="first"
)


# ------------------------------------------------------------
# 5. Somente colunas existentes no df_result
# ------------------------------------------------------------

common_columns = [
    col
    for col in df_lit.columns
    if col in df_result.columns
    and col not in ["SmProtID", "evidence"]
]

# ------------------------------------------------------------
# 6. Prepara tabela Literature para o merge
# ------------------------------------------------------------

df_lit_merge = df_lit[
    ["SmProtID"] + common_columns
].copy()

df_lit_merge = df_lit_merge.rename(
    columns={"SmProtID": "SmProtID"}
)


# ------------------------------------------------------------
# 7. IDs que já existem e IDs novos
# ------------------------------------------------------------

existing_ids = df_result["SmProtID"]

mask_existing = df_lit_merge["SmProtID"].isin(existing_ids)

df_lit_existing = df_lit_merge[mask_existing].copy()

df_lit_new = df_lit_merge[~mask_existing].copy()


# ============================================================
# 8. Atualiza registros EXISTENTES
# ============================================================

if not df_lit_existing.empty:

    # Índice temporário para facilitar o alinhamento
    df_lit_existing = df_lit_existing.set_index(
        "SmProtID"
    )

    df_result_indexed = df_result.set_index(
        "SmProtID"
    )

    # Preenche SOMENTE valores vazios
    for col in common_columns:

        source = df_lit_existing[col]

        # Alinha pelo SmProtID
        source = source.reindex(
            df_result_indexed.index
        )

        empty = (
            df_result_indexed[col].isna()
            | df_result_indexed[col].astype("string").str.strip().eq("")
        )

        df_result_indexed.loc[empty, col] = source[empty]

    df_result = df_result_indexed.reset_index()


# ============================================================
# 9. Adiciona Literature na evidence
# ============================================================

# IDs encontrados no LiteratureMining
literature_ids = set(
    df_lit_merge["SmProtID"].dropna()
)

mask_literature = df_result["SmProtID"].isin(
    literature_ids
)

evidence = (
    df_result["evidence"]
    .fillna("")
    .astype("string")
)

# Vazio -> Literature
mask_empty = mask_literature & evidence.str.strip().eq("")

evidence.loc[mask_empty] = "Literature"

# Não vazio e ainda não contém Literature
mask_add = (
    mask_literature
    & ~evidence.str.split(";").apply(
        lambda x: "Literature" in x
    )
    & evidence.str.strip().ne("")
)

evidence.loc[mask_add] = (
    evidence.loc[mask_add] + ";Literature"
)

df_result["evidence"] = evidence


# ============================================================
# 10. Adiciona NOVOS SmProtIDs
# ============================================================

if not df_lit_new.empty:

    # Cria DataFrame somente com as colunas do df_result
    new_rows = pd.DataFrame(
        pd.NA,
        index=df_lit_new.index,
        columns=df_result.columns
    )

    # Chave
    new_rows["SmProtID"] = (
        df_lit_new["SmProtID"].values
    )

    # Copia somente colunas comuns
    for col in common_columns:
        new_rows[col] = df_lit_new[col].values

    # Evidence
    new_rows["evidence"] = "Literature"
    new_rows["original_evidence"] = "Literature"

    # Adiciona de uma vez
    df_result = pd.concat(
        [df_result, new_rows],
        ignore_index=True
    )


# ------------------------------------------------------------
# Resultado final
# ------------------------------------------------------------

print(
    f"Literature Mining: {len(df_lit)} IDs human processados."
)

print(
    f"Novos IDs adicionados: {len(df_lit_new)}"
)


# ============================================================
# Evidence - Known Database
# ============================================================

print("Evidence Databases")

# ------------------------------------------------------------
# 1. Carrega arquivo
# ------------------------------------------------------------

SmProt2_KnownDatabase = os.path.join(
    path_dataset,
    "SmProt2_KnownDatabase.txt"
)

df_db = pd.read_csv(
    SmProt2_KnownDatabase,
    sep="\t",
    dtype=str
)


# ------------------------------------------------------------
# 2. Somente Species = human
# ------------------------------------------------------------

df_db = df_db[
    df_db["Species"]
    .astype("string")
    .str.strip()
    .str.lower()
    .eq("human")
].copy()


# ------------------------------------------------------------
# 3. Padroniza IDs
# ------------------------------------------------------------

df_db["SmProtID"] = (
    df_db["SmProtID"]
    .astype("string")
    .str.strip()
)

df_result["SmProtID"] = (
    df_result["SmProtID"]
    .astype("string")
    .str.strip()
)

df_result["evidence"] = (
    df_result["evidence"]
    .astype("string")
)


# ------------------------------------------------------------
# 4. Remove SmProtID vazio
# ------------------------------------------------------------

df_db = df_db[
    df_db["SmProtID"].notna()
    & df_db["SmProtID"].ne("")
].copy()


# ------------------------------------------------------------
# 5. Remove duplicatas de SmProtID
# ------------------------------------------------------------

df_db = df_db.drop_duplicates(
    subset="SmProtID",
    keep="first"
)


# ------------------------------------------------------------
# 6. Somente colunas existentes no df_result
# ------------------------------------------------------------

common_columns = [
    col
    for col in df_db.columns
    if col in df_result.columns
    and col not in [
        "SmProtID",
        "evidence"
    ]
]


# ------------------------------------------------------------
# 7. Prepara tabela do KnownDatabase
# ------------------------------------------------------------

df_db_update = df_db[
    ["SmProtID"] + common_columns
].copy()

df_db_update = df_db_update.rename(
    columns={
        "SmProtID": "SmProtID"
    }
)


# ------------------------------------------------------------
# 8. Trata strings vazias como NA
# ------------------------------------------------------------

df_result[common_columns] = (
    df_result[common_columns]
    .replace(r"^\s*$", pd.NA, regex=True)
)

df_db_update[common_columns] = (
    df_db_update[common_columns]
    .replace(r"^\s*$", pd.NA, regex=True)
)


# ============================================================
# 9. IDs que JÁ EXISTEM no df_result
# ============================================================

existing_ids = set(
    df_result["SmProtID"].dropna()
)

mask_existing = df_db_update["SmProtID"].isin(
    existing_ids
)

df_db_existing = df_db_update.loc[
    mask_existing
].copy()


# ============================================================
# 10. IDs NOVOS
# ============================================================

df_db_new = df_db_update.loc[
    ~mask_existing
].copy()


# ============================================================
# 11. Atualiza registros existentes
# ============================================================

if not df_db_existing.empty:

    # Índice para atualização vetorizada
    df_result = df_result.set_index(
        "SmProtID"
    )

    df_db_existing = df_db_existing.set_index(
        "SmProtID"
    )

    # --------------------------------------------------------
    # update(overwrite=False):
    # só preenche onde df_result está vazio
    # --------------------------------------------------------

    df_result.update(
        df_db_existing[common_columns],
        overwrite=False
    )

    df_result = df_result.reset_index()


# ============================================================
# 12. Adiciona Databases à evidence
# ============================================================

database_ids = set(
    df_db_update["SmProtID"].dropna()
)

mask_database = df_result[
    "SmProtID"
].isin(database_ids)

evidence = (
    df_result["evidence"]
    .fillna("")
    .astype("string")
)

# Evidence vazia
mask_empty = (
    mask_database
    & evidence.str.strip().eq("")
)

evidence.loc[mask_empty] = "Databases"


# Evidence já preenchida, mas sem Databases
mask_add = (
    mask_database
    & evidence.str.strip().ne("")
    & ~evidence.str.contains(
        r"(^|;)Databases(;|$)",
        regex=True,
        na=False
    )
)

evidence.loc[mask_add] = (
    evidence.loc[mask_add] + ";Databases"
)

df_result["evidence"] = evidence


# ============================================================
# 13. Adiciona IDs novos de uma vez
# ============================================================

if not df_db_new.empty:

    # Cria novas linhas com exatamente as colunas
    # existentes em df_result
    new_rows = pd.DataFrame(
        pd.NA,
        index=df_db_new.index,
        columns=df_result.columns
    )

    # ID
    new_rows["SmProtID"] = (
        df_db_new["SmProtID"].values
    )

    # Dados compartilhados
    for col in common_columns:
        new_rows[col] = df_db_new[col].values

    # Evidence
    new_rows["evidence"] = "Databases"
    new_rows["original_evidence"] = "Databases"

    # Adiciona tudo de uma vez
    df_result = pd.concat(
        [df_result, new_rows],
        ignore_index=True
    )


# ------------------------------------------------------------
# Resultado
# ------------------------------------------------------------

print(
    f"KnownDatabase: {len(df_db)} IDs human processados."
)

print(
    f"Novos IDs adicionados: {len(df_db_new)}"
)

#orf_type NAN - sORF
df_result['orf_type'] = 'ncORF'
# Excluir registros com sequências AA estranhas
df_result = df_result[~df_result["SmProtID"].isin(["SPROHSA393222", "SPROHSA395864", "SPROHSA395865","SPROHSA396983","SPROHSA412636","SPROHSA412637"])].reset_index(drop=True)


#Rename columns for unification - standardized defined in column C, table ncORF_metadata_info
df_result_dict = {
    'orfType': 'original_orf_type',
    'PMID': 'source',
    'SmProtID': 'original_orf_id',
    'GeneID': 'gene_id',
    'TranscriptID': 'transcript_id',
    'GeneType': 'gene_biotype',
    'CellORTissue': 'tissue_or_cell',
    'FuncDiscription': 'expression_group',
    'RNAseq': 'nt_orf_sequence',
    'AAseq': 'aa_orf_sequence',
    'Length': 'aa_orf_length',
    'Stop': 'End',
    'StartCodon': 'start_codon',
    'PhyloCSF_Mean': 'conservation'
}
df_result = df_result.rename(columns=df_result_dict)




#df_merged["original_evidence"] = "MS-HLA"
df_result['original_genome_version'] = 'GRCh38'
df_result["original_sequence"] = "aa;nt"
df_result["DOI"] = "https://doi.org/10.1016/j.gpb.2021.09.002"
df_result["paper_title"] = "SmProt: A Reliable Repository with Comprehensive Annotation of Small Proteins Identified from Ribosome Profiling"
df_result["paper_link"] = "https://academic.oup.com/gpb/article/19/4/602/7230393?login=false"
df_result["paper_citation"] = "SmProt (2021)"

#creating our orf_name
#(2) author
#(2) year
#().....
orf_reference='smprotdb21orf'
df_result["orf_name"] = orf_reference + "_" + (df_result.reset_index().index + 1).astype(str)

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
