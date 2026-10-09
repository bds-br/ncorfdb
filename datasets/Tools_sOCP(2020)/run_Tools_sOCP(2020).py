import pandas as pd
import os
import sys
# Adding the ../../util folder
project_root = os.path.abspath(os.path.join(os.path.dirname(__file__), '..', '..'))
if project_root not in sys.path:
    sys.path.insert(0, project_root)
from util.util import download_and_unzip, read_fasta_to_dataframe

# --- Configuration ---
# Paths
path_dataset = 'dataset'
path_result = '../../metadata/'
# author is the name of the directory
autor=os.path.basename(os.path.dirname(os.path.abspath(__file__)))
os.makedirs(path_dataset, exist_ok=True)
os.makedirs(path_result, exist_ok=True)

# Download original ZIP dataset
#zip_url = 'https://www.science.org/doi/suppl/10.1126/science.ado6670/suppl_file/science.ado6670_data_s1_to_s4.zip'
#download_and_unzip(path_dataset, zip_url,'https://www.science.org/doi/10.1126/science.ado6670')

# Dataset filename
dataset='sOCP_human_testing_positivo.txt' 
dataset_path=os.path.join(path_dataset, dataset)
pd_dataset = read_fasta_to_dataframe(dataset_path)
pd_dataset['ferramenta'] = 'sOCP'
pd_dataset['coding'] = 'Coding'

dataset='sOCP_human_testing_negativo.txt' 
dataset_path=os.path.join(path_dataset, dataset)
pd_dataset_2 = read_fasta_to_dataframe(dataset_path)
pd_dataset_2['ferramenta'] = 'sOCP'
pd_dataset_2['coding'] = 'Non-coding'

# Combine datasets
pd_dataset = pd.concat([pd_dataset, pd_dataset_2], axis=0, ignore_index=True)

# Add columns derived from the sequence
pd_dataset['aa_orf_length'] = pd_dataset['nt_orf_sequence'].str.len() // 3
pd_dataset['start_codon'] = pd_dataset['nt_orf_sequence'].str[:3]
# The 'orf_biotype' column would need to be extracted from the FASTA header if the information is present there.

# Add reference columns
pd_dataset["DOI"] = 'https://doi.org/10.1093/bib/bbae147'
pd_dataset["paper_title"] = 'sOCP: a framework predicting smORF coding potential based on TIS and in-frame features and effectively applied in the human genome'
pd_dataset["paper_link"] = 'https://pmc.ncbi.nlm.nih.gov/articles/PMC11006793/'
pd_dataset["paper_citation"] = autor

# Creating our orf_name
# (2) author / tool
# (2) year
# ().....
orf_reference='socp20tools'
pd_dataset["orf_name"] = orf_reference + "_" + (pd_dataset.reset_index().index + 1).astype(str)

# Save the dataset to the path_result directory
output_filename = f"{autor}.txt"
output_path = os.path.join(path_result, output_filename)
print(f"Saving processed data to {output_path}...")
pd_dataset.to_csv(output_path, sep=',', index=False)
print("Done.")
