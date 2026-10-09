
from Bio import SeqIO
from Bio.SeqRecord import SeqRecord
import pandas as pd
import os
import argparse


def filter_fasta_for_sORFPredictor(input_fasta_path, output_fasta_path):

    fasta_sequences = SeqIO.parse(open(input_fasta_path), 'fasta')
    all_sequences = list(fasta_sequences)
    print(f"Number of sequences before filtering: {len(all_sequences)}")



    filtered_records = []
    eliminated = []  # To store the eliminated sequences and the reason
    count_size = 0

    count_approved = 0
    for record in all_sequences:
        seq = str(record.seq)
        reason = ""
        seq_cds=seq

        if (len(seq_cds) % 3 != 0 or len(seq_cds) <= 9):
            count_size += 1
            if (len(seq_cds) % 3 != 0):
                reason = "Invalid size: not divisible by 3"
            else:
                reason = "Invalid size: smaller than 9 nt"
            eliminated.append({'reason': reason,'id': record.id, 'seq': seq_cds})
            continue

        filtered_records.append(SeqRecord(record.seq.__class__(seq_cds), id=record.id, description=record.description))
        count_approved += 1

    print(f"Filtered by invalid size: {count_size}")

    print(f"Approved sequences: {count_approved}")

    print(f"Number of sequences after filtering: {len(filtered_records)}")
    if os.path.exists(output_fasta_path):
        os.remove(output_fasta_path)
    with open(output_fasta_path, 'w') as output_handle:
        SeqIO.write(filtered_records, output_handle, "fasta")

    print(f"Filtered sequences saved to {output_fasta_path}")



def main():
    parser = argparse.ArgumentParser(description="Runs a filter on FASTA sequences to run in sORFPredictor.")
    parser.add_argument("-i", "--input", required=True, help="Original FASTA.")
    parser.add_argument("-o", "--output", required=True, help="Filtered FASTA.")
    args = parser.parse_args()
    
    filter_fasta_for_sORFPredictor(args.input, args.output)


if __name__ == "__main__":
    main()
