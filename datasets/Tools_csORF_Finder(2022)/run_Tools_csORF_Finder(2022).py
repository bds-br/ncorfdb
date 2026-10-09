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
dataset='H.sapiens_CDS-csORFs_testp.txt' 
dataset_path=os.path.join(path_dataset, dataset)
pd_dataset = read_fasta_to_dataframe(dataset_path)
pd_dataset['ferramenta'] = 'csORF-finder_CDS'
pd_dataset['coding'] = 'Coding'
pd_dataset["paper_citation"] = 'csORF-finder_CDS'


dataset='H.sapiens_CDS-ncsORFs_testn.txt' 
dataset_path=os.path.join(path_dataset, dataset)
pd_dataset_2 = read_fasta_to_dataframe(dataset_path)
pd_dataset_2['ferramenta'] = 'csORF-finder_CDS'
pd_dataset_2['coding'] = 'Non-coding'
pd_dataset_2["paper_citation"] = 'csORF-finder_CDS'

dataset='H.sapiens_ncRNA-csORFs_testp.txt' 
dataset_path=os.path.join(path_dataset, dataset)
pd_dataset_3 = read_fasta_to_dataframe(dataset_path)
pd_dataset_3['ferramenta'] = 'csORF-finder_ncRNA'
pd_dataset_3['coding'] = 'Coding'
pd_dataset_3["paper_citation"] = 'csORF-finder_ncRNA'

dataset='H.sapiens_ncRNA-ncsORFs_testn.txt' 
dataset_path=os.path.join(path_dataset, dataset)
pd_dataset_4 = read_fasta_to_dataframe(dataset_path)
pd_dataset_4['ferramenta'] = 'csORF-finder_ncRNA'
pd_dataset_4['coding'] = 'Non-coding'
pd_dataset_4["paper_citation"] = 'csORF-finder_ncRNA'

dataset='H.sapiens_nonCDS-csORFs_testp.txt' 
dataset_path=os.path.join(path_dataset, dataset)
pd_dataset_5 = read_fasta_to_dataframe(dataset_path)
pd_dataset_5['ferramenta'] = 'csORF-finder_nonCDS'
pd_dataset_5['coding'] = 'Coding'
pd_dataset_5["paper_citation"] = 'csORF-finder_nonCDS'

dataset='H.sapiens_nonCDS-ncsORFs_testn.txt' 
dataset_path=os.path.join(path_dataset, dataset)
pd_dataset_6 = read_fasta_to_dataframe(dataset_path)
pd_dataset_6['ferramenta'] = 'csORF-finder_nonCDS'
pd_dataset_6['coding'] = 'Non-coding'
pd_dataset_6["paper_citation"] = 'csORF-finder_nonCDS'

# Combine datasets
pd_dataset = pd.concat([pd_dataset, pd_dataset_2, pd_dataset_3,pd_dataset_4,pd_dataset_5,pd_dataset_6], axis=0, ignore_index=True)

# Add columns derived from the sequence
pd_dataset['aa_orf_length'] = pd_dataset['nt_orf_sequence'].str.len() // 3
pd_dataset['start_codon'] = pd_dataset['nt_orf_sequence'].str[:3]
# The 'orf_biotype' column would need to be extracted from the FASTA header if the information is present there.

# Add reference columns
pd_dataset["DOI"] = 'https://doi.org/10.1093/bib/bbac392'
pd_dataset["paper_title"] = 'csORF-finder: an effective ensemble learning framework for accurate identification of multi-species coding short open reading frames'
pd_dataset["paper_link"] = 'https://academic.oup.com/bib/article/23/6/bbac392/6696144'
#pd_dataset["paper_citation"] = autor

# Creating our orf_name
# (2) author
# (2) year
# ().....
orf_reference='csorf_finder22tools'
pd_dataset["orf_name"] = orf_reference + "_" + (pd_dataset.reset_index().index + 1).astype(str)

# Save the dataset to the path_result directory
output_filename = f"{autor}.txt"
output_path = os.path.join(path_result, output_filename)
print(f"Saving processed data to {output_path}...")
pd_dataset.to_csv(output_path, sep=',', index=False)
print("Done.")
