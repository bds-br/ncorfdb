
from Bio import SeqIO
from Bio.SeqRecord import SeqRecord
import pandas as pd
import os
import argparse


def filter_fasta_for_sOCP(input_fasta_path, output_fasta_path):

    fasta_sequences = SeqIO.parse(open(input_fasta_path), 'fasta')
    all_sequences = list(fasta_sequences)
    print(f"Number of sequences before filtering: {len(all_sequences)}")

    # Loads valid hexamers from the hexamer.tsv file in the same directory as this script
    hexamer_path = os.path.join(os.path.dirname(__file__), 'hexamer.tsv')
    valid_hexamers = set()
    if os.path.exists(hexamer_path):
        with open(hexamer_path, 'r') as hf:
            for line in hf:
                line = line.strip()
                if not line:
                    continue
                parts = line.split()
                hexv = parts[0].upper()
                if len(hexv) == 6:
                    valid_hexamers.add(hexv)
        print(f"Loaded {len(valid_hexamers)} valid hexamers from {hexamer_path}")
    else:
        print(f"hexamer.tsv not found at {hexamer_path}; hexamer filter will be skipped")

    filtered_records = []
    eliminated = []  # To store the eliminated sequences and the reason
    count_approved = 0
    count_short_seq = 0
    count_codons = 0
    count_stop_middle = 0
    count_multiplos_tga = 0
    count_invalid_hex = 0
    for record in all_sequences:
        seq = str(record.seq)
        reason = ""


        # ✅ Eliminate sequence with 6 or fewer nucleotides
        if len(seq) <= 6:
            count_short_seq += 1
            reason = "Sequence too short (<= 6 nucleotides)"
            eliminated.append({'reason': reason, 'id': record.id, 'seq': seq})
            continue

        stop_codons = ['TAA', 'TAG', 'TGA']
        # ✅ Eliminate sequence that has a stop codon in the middle (before the end)
        if any(seq[i:i+3] in stop_codons for i in range(0, len(seq)-3, 3)):
            count_stop_middle += 1
            reason = "Contains 'TAA', 'TAG', or 'TGA' in the middle of the sequence"
            eliminated.append({'reason': reason, 'id': record.id, 'seq': seq})
            continue

        filtered_records.append(SeqRecord(record.seq.__class__(seq), id=record.id, description=record.description))
        count_approved += 1

    
    print(f"Filtered by length <= 6 nt: {count_short_seq}")
    print(f"Filtered by 'TAA', 'TAG', 'TGA' in the middle of the sequence: {count_stop_middle}")

    print(f"Approved sequences: {count_approved}")

    print(f"Number of sequences after filtering: {len(filtered_records)}")
    if os.path.exists(output_fasta_path):
        os.remove(output_fasta_path)
    with open(output_fasta_path, 'w') as output_handle:
        SeqIO.write(filtered_records, output_handle, "fasta")

    print(f"Filtered sequences saved to {output_fasta_path}")



def main():
    parser = argparse.ArgumentParser(description="Runs a filter on FASTA sequences to run in sOCP.")
    parser.add_argument("-i", "--input", required=True, help="Original FASTA.")
    parser.add_argument("-o", "--output", required=True, help="Filtered FASTA.")
    args = parser.parse_args()
    
    filter_fasta_for_sOCP(args.input, args.output)


if __name__ == "__main__":
    main()
