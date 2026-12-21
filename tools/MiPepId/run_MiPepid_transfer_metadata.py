# -*- coding: utf-8 -*-

import csv
import argparse
import ast  # safer than eval()
import os
from Bio import SeqIO
import pandas as pd

# Command-line arguments

parser = argparse.ArgumentParser(description="Fix CSV and add header.")
parser.add_argument("-i", "--input", required=True, help="Path to the input CSV file.")
parser.add_argument(
"-e", "--experiment_name",
required=True,
help="Name of the experiment to be processed (e.g., 'combined_tools_v1')."
)
parser.add_argument(
"-f", "--fasta_name",
required=True,
help="Name of the processed FASTA file"
)
args = parser.parse_args()

# Current file name

name_file = os.path.basename(__file__)  # e.g., run_something.py

# Remove "run_" from the beginning and ".py" from the end

name_tool = name_file.replace("run_", "").replace("_transfer_metadata.py", "")

arquivo_entrada = os.path.join(args.input)
arquivo_saida = os.path.join('..','..','metadata',args.experiment_name, f'{args.experiment_name}_{name_tool}.txt')

found = 0
not_found = 0

# Dictionary to store only the longest sequence for each ORF

best_orfs = {}

with open(arquivo_entrada, "r", encoding="utf-8") as infile:
    reader = csv.reader(infile, delimiter=",")

    # Skip the header
    next(reader, None)

    for row in reader:
        if not row or len(row) < 7:
            continue

        orf_name = row[2]
        nt_orf_sequence = row[1]
        classification = row[5]
        value = row[6]


        print("ORF name:", orf_name)
        print("NT sequence:", nt_orf_sequence)
        print("Classification:", classification)
        print("Value:", value)
        print("-" * 80)
        # Convert the sequence to a number for comparison
        try:
            nt_orf_sequence_num = len(nt_orf_sequence)
        except ValueError:
            continue

        # If the ORF does not exist yet or this sequence is longer,
        # replace the stored row
        if (
            orf_name not in best_orfs
            or nt_orf_sequence_num > best_orfs[orf_name]["nt_orf_sequence_num"]
        ):
            best_orfs[orf_name] = {
                "orf_name": orf_name,
                "nt_orf_sequence": nt_orf_sequence,
                "nt_orf_sequence_num": nt_orf_sequence_num,
                "classification": classification,
                "value": value
            }

# Now write only the longest sequence for each ORF

with open(arquivo_saida, "w", newline="", encoding="utf-8") as outfile:
    writer = csv.writer(outfile, delimiter=",")

    # Header
    writer.writerow(["orf_name", "nt_orf_sequence", "result", "value"])

    for data in best_orfs.values():

        orf_name = data["orf_name"]
        nt_orf_sequence = data["nt_orf_sequence"]
        classification = data["classification"]
        value = data["value"]

        # Standardize the text
        if classification.lower() == "coding":
            classification = "Coding"
        elif classification.lower() == "noncoding":
            classification = "Non-coding"

        writer.writerow([
            orf_name,
            nt_orf_sequence,
            classification,
            value
        ])

print(f'Found = {found}')
print(f'Not found = {not_found}')