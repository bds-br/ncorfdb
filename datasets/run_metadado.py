import json
import os
import sys
import pandas as pd
import subprocess
import argparse

# add the path for util.py
sys.path.append(os.path.abspath(os.path.join(os.path.dirname(__file__), "../util")))

from util import Logger

# initialize the logger
logger = Logger("logs/saida.log")
logger.log("Starting execution of run_metadado.py")

#Global Variable
config = None

def run_dataset_script(dataset_dir, base_path,create_dataset):
    """Executes the 'run_*.py' script for a given dataset directory."""
    script_name = f"run_{os.path.basename(dataset_dir)}.py"
    script_path = os.path.join(base_path, dataset_dir, script_name)
    
    if not os.path.exists(script_path):
        logger.log(f"WARNING: Script {script_path} not found. Skipping.")
        exit()
        return False

    logger.log(f"Executing script for dataset: {dataset_dir}...")
    try:
        # Executes the script from its own directory so that relative paths work
        logger.log(f"Executing script {script_name}...")
        if(create_dataset=='yes'):
            working_dir = os.path.join(base_path, dataset_dir)
            result = subprocess.run(
                [sys.executable, script_path], 
                cwd=working_dir, 
                text=True, # Decode output as text
                encoding='utf-8', # Specify encoding
                capture_output=True  # optional, captures stdout/stderr
            )
            logger.log(f"Script {script_name} executed successfully.")
            # logger.log(result.stdout) # Uncomment to see the script's output
        else:
            logger.log(f"Script {script_name} was NOT executed because create_dataset is set to 'no'.")
        return True
    except subprocess.CalledProcessError as e:
        logger.log(f"ERROR executing {script_name}:")
        logger.log(f"STDOUT: {e.stdout}")
        logger.log(f"STDERR: {e.stderr}")
        return False

def combine_metadata(dataset_names, metadata_path):
    """Combines the generated metadata files into a single DataFrame."""
    all_dfs = []
    logger.log("\nCombining metadata files...")
    for name in dataset_names:
        file_path = os.path.join(metadata_path, f"{name}.txt")
        if os.path.exists(file_path):
            logger.log(f"Reading {file_path}...")
            try:
                df = pd.read_csv(file_path, sep=',',dtype=str)
                all_dfs.append(df)
            except Exception as e:
                logger.log(f"ERROR reading {file_path}: {e}")
        else:
            logger.log(f"WARNING: Metadata file {file_path} not found.")
    
    if not all_dfs:
        logger.log("No DataFrames to combine. Exiting.")
        return None

    combined_df = pd.concat(all_dfs, ignore_index=True)
    logger.log(f"Total of {len(combined_df)} records combined.")
    return combined_df


def assign_orf_names(df, prefix="hsa-ncorfdb"):
    """Assigns sequential IDs to the orf_name field in the combined DataFrame."""
    if df is None or df.empty:
        return df

    df = df.copy()
    df.reset_index(drop=True, inplace=True)
    df["orf_name"] = df.index.to_series().apply(lambda idx: f"{prefix}-{idx + 1:05d}")
    return df


def save_combined_files(df, metadata_path, experiment_name, create_negative_dataset):
    """Saves the combined DataFrame as TXT and FASTA."""
    if df is None or df.empty:
        logger.log("Empty DataFrame. No files will be saved.")
        return


    # Your list of columns in the desired order
    ordered_columns = [
        "primary_set", "original_sequence", "original_orf_name", "original_orf_type",
        "orf_name", "orf_type", "orf_subtype", "orf_subtype_category", "datasource_id",
        "Chr", "Start", "End", "Strand", "nt_transcript_length", "aa_orf_length",
        "nt_orf_sequence", "aa_orf_sequence", "transcript_id", 
        "gene_id", "gene_name", "gene_biotype", "all_transcripts", "all_genes",
        "all_gene_names", "PIF", "Uniformity", "Dropoff", "PPM", "age",
        "disease_original", "disease", "disease_subtype", "tissue_or_cell",
        "evidence", "original_evidence", "DOI", "paper_link", "paper_title",
        "paper_citation", "source", "conservation", "signal_peptide", "Kozak",
        "functional_information", "start_codon", "immunogenicity",
        "simultaneous_expression", "rnacentral_id",
        "expression_group"
    ]

    # Assuming your DataFrame is df
    # If any column from the list does not exist in the DataFrame, it will be ignored
    existing_cols = [col for col in ordered_columns if col in df.columns]

    # Get the remaining columns that are not in the list
    remaining_cols = [col for col in df.columns if col not in existing_cols]

    # Reorder, keeping the others at the end
    df = df[existing_cols + remaining_cols]

    # Save TXT file
    if(config.get('sample').lower()=='yes'):
        sample_cols = config.get('sample_columns')
        sample_amount = int(config.get('sample_amount'))

        small_groups = (
            df.groupby(sample_cols)
            .size()
            .reset_index(name='count')
            .query('count < @sample_amount')
        )

        print(f'Datasets with quantities less than {sample_amount} samples of {sample_cols}' )
        print(small_groups)
        output_txt_path = os.path.join(metadata_path, f"{experiment_name}.txt")
        logger.log(f"Saving Sample metadata file to: {output_txt_path}")
        df_sampled = df.groupby(config.get('sample_columns')).apply(lambda g: g.sample(int(config.get('sample_amount')), replace=True)).reset_index(drop=True)
        df_sampled.to_csv(output_txt_path, sep=',', index=False)

        output_txt_path_complete = os.path.join(metadata_path, f"{experiment_name}_complete.txt")
        logger.log(f"Saving complete combined metadata file to: {output_txt_path_complete}")
        df.to_csv(output_txt_path_complete, sep=',', index=False)
        df=df_sampled
        
    else:
        output_txt_path = os.path.join(metadata_path, f"{experiment_name}.txt")
        logger.log(f"Saving complete combined metadata file to: {output_txt_path}")
        df.to_csv(output_txt_path, sep=',', index=False)

    print("Generating Non-codings:")
    if(create_negative_dataset=="yes"):
        resultado=subprocess.run(
            f"python 3.run_create_negative.py -i {output_txt_path} -o {output_txt_path} -d orf_name -s nt_orf_sequence",
            shell=True,
            check=True,
            text=True
        )
        if(config.get('sample').lower()=='yes'):
            resultado=subprocess.run(
            f"python 3.run_create_negative.py -i {output_txt_path_complete} -o {output_txt_path_complete} -d orf_name -s nt_orf_sequence",
            shell=True,
            check=True,
            text=True
        )
    else:
        print("NOT GENERATING NEGATIVES!!!")

    #open csv file with all data
    df = pd.read_csv(output_txt_path, sep=',',dtype=str)

    # Save FASTA file
    output_fasta_path = os.path.join(metadata_path, f"{experiment_name}.fasta")
    logger.log(f"Saving combined FASTA file to: {output_fasta_path}")
    
    if 'orf_name' not in df.columns or 'nt_orf_sequence' not in df.columns:
        logger.log("ERROR: 'orf_name' and/or 'nt_orf_sequence' columns not found. Cannot generate FASTA file.")
        return

    with open(output_fasta_path, 'w', encoding='utf-8') as f:
        for _, row in df.iterrows():
            orf_name = row['orf_name']
            sequence = str(row['nt_orf_sequence']).upper()
            if pd.notna(orf_name) and pd.notna(sequence):
                f.write(f">{orf_name}\n")
                f.write(f"{sequence}\n")
    
    logger.log("Final files generated successfully.")

def main():
    global config
    parser = argparse.ArgumentParser(description="Executes an experiment by combining multiple datasets.")
    parser.add_argument("-i", "--input", required=True, help="Path to the JSON configuration file.")
    parser.add_argument("-c", "--create_dataset", required=True, help="Generate datasets (yes/no)")
    parser.add_argument("-n", "--create_negative_dataset", required=True, help="Generate negative datasets (yes/no)")
    args = parser.parse_args()
    args.create_dataset=args.create_dataset.lower()
    if not os.path.exists(args.input):
        logger.log(f"ERROR: Configuration file not found at '{args.input}'")
        sys.exit(1)

    with open(args.input, 'r', encoding='utf-8') as f:
        config = json.load(f)

    experiment_name = config.get("experiment_name")
    dataset_names = config.get("datasets")
    create_negative_dataset = config.get("create_negative_dataset","Yes")
    create_negative_dataset=create_negative_dataset.lower()

    if not experiment_name or not dataset_names:
        logger.log("ERROR: The JSON file must contain 'experiment_name' and a 'datasets' list.")
        sys.exit(1)

    base_path = os.path.dirname(os.path.abspath(__file__))
    metadata_path = os.path.abspath(os.path.join(base_path,'..', 'metadata'))
    os.makedirs(metadata_path, exist_ok=True)

    successful_datasets = [name for name in dataset_names if run_dataset_script(name, base_path,args.create_dataset)]

    if successful_datasets:
        combined_df = combine_metadata(successful_datasets, metadata_path)
        combined_df = assign_orf_names(combined_df)
        save_combined_files(combined_df, metadata_path, experiment_name, create_negative_dataset)

if __name__ == "__main__":
    main()