
from Bio import SeqIO
from Bio.SeqRecord import SeqRecord
import pandas as pd
import os
import argparse


def filter_fasta_for_deepcpp(input_fasta_path, output_fasta_path):

    fasta_sequences = SeqIO.parse(open(input_fasta_path), 'fasta')
    all_sequences = list(fasta_sequences)
    print(f"Number of sequences before filtering: {len(all_sequences)}")

    filtered_records = []
    eliminated = []  # To store the eliminated sequences and the reason
    count_approved = 0
    count_invalid_bases = 0
    for record in all_sequences:
        seq = str(record.seq)
        reason = ""

        # Eliminate sequence with characters other than ACGT
        valid_bases = set("ACGT")
        if not set(seq).issubset(valid_bases):
            count_invalid_bases += 1
            reason = "Sequence contains invalid bases (other than A, C, G, or T)"
            eliminated.append({'reason': reason, 'id': record.id, 'seq': seq})
            continue

        filtered_records.append(SeqRecord(record.seq.__class__(seq), id=record.id, description=record.description))
        count_approved += 1

    print(f"Filtered by invalid (ACGT) bases: {count_invalid_bases}")

    print(f"Approved sequences: {count_approved}")

    print(f"Number of sequences after filtering: {len(filtered_records)}")
    if os.path.exists(output_fasta_path):
        os.remove(output_fasta_path)
    with open(output_fasta_path, 'w') as output_handle:
        SeqIO.write(filtered_records, output_handle, "fasta")

    print(f"Filtered sequences saved to {output_fasta_path}")



def main():
    parser = argparse.ArgumentParser(description="Runs a filter on FASTA sequences to run in DeepCPP.")
    parser.add_argument("-i", "--input", required=True, help="Original FASTA.")
    parser.add_argument("-o", "--output", required=True, help="Filtered FASTA.")
    args = parser.parse_args()
    
    filter_fasta_for_deepcpp(args.input, args.output)


if __name__ == "__main__":
    main()
