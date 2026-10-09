# -*- coding: utf-8 -*-
import argparse
import os
import random
import pandas as pd

def check_for_duplicate_sequences(df, id_col="id", seq_col="sequence", coding_col="coding"):
    """
    Checks if there are negative sequences identical to positive ones.

    Parameters:
        df (pd.DataFrame): DataFrame with id_col, seq_col, and coding_col.
        id_col (str): Name of the ID column.
        seq_col (str): Name of the sequence column.
        coding_col (str): Name of the column indicating 'Coding' or 'Non-coding'.

    Returns:
        pd.DataFrame: DataFrame with duplicate sequences (if they exist).
    """

    # Separate positives and negatives
    df_pos = df[df[coding_col].str.lower() == "coding"]
    df_neg = df[df[coding_col].str.lower() == "non-coding"]

    # Merge to find identical sequences between the two groups
    duplicates = pd.merge(df_pos, df_neg, on=seq_col, suffixes=('_pos', '_neg'))

    if not duplicates.empty:
        print(f"⚠️ Found {len(duplicates)} negative sequences identical to positive ones!")
        print(duplicates[[f"{id_col}_pos", f"{id_col}_neg", seq_col]])
    else:
        print("✅ No negative sequence is identical to a positive one.")

    return duplicates

import random
import pandas as pd

def shuffle_nt_in_file(df, seq_col, id_col):
    """
    Generates shuffled versions of nucleotide sequences (negatives),
    keeping the first and last codon and avoiding stop codons in the middle.
    Returns a DataFrame containing only the id_col, seq_col, and coding columns.
    """
    shuffled_data = []
    total = len(df)
    skipped_non_triplet = 0
    skipped_short_size=9
    skipped_short = 0
    skipped_repetitive = 0
    print(f"\n🔀 Starting to shuffle {total} sequences from the '{seq_col}' column...")

    for idx, row in df.iterrows():
        seq_id = str(row[id_col])
        seq_str = str(row[seq_col]).upper()
        error_filter=False
        # Filter only sequences that are multiples of 3 and have a minimum length
        if len(seq_str) % 3 != 0:
            skipped_non_triplet += 1
            error_filter=True
        if len(seq_str) < skipped_short_size:
            skipped_short += 1
            error_filter=True

        first_codon = seq_str[:3]
        last_codon = seq_str[-3:]
        middle_nts = list(seq_str[3:-3])

        # Eliminate if the middle has only one repeated letter
        if len(set(middle_nts)) == 1:
            skipped_repetitive += 1
            error_filter=True

        if(error_filter):
            line = random.choice(shuffled_data)
            seq_val = line[seq_col]
            seq_str=seq_val
            middle_nts = list(seq_str[3:-3])

        # Shuffle until it's different from the original sequence
        original_middle = ''.join(middle_nts)
        while True:
            random.shuffle(middle_nts)
            shuffled_middle = ''.join(middle_nts)
            if shuffled_middle != original_middle:
                break

        # Avoid stop codons in the middle
        for i in range(0, len(middle_nts), 3):
            codon = ''.join(middle_nts[i:i+3])
            while codon in ['TAA', 'TAG', 'TGA']:
                codon_nts = middle_nts[i:i+3]
                while True:
                    random.shuffle(codon_nts)
                    new_codon = ''.join(codon_nts)
                    if new_codon not in ['TAA', 'TAG', 'TGA']:
                        break
                middle_nts[i:i+3] = list(new_codon)
                codon = ''.join(middle_nts[i:i+3])

        shuffled_seq = first_codon + ''.join(middle_nts) + last_codon
        shuffled_id = f"{seq_id}_negative"

        shuffled_data.append({
            id_col: shuffled_id,
            seq_col: shuffled_seq,
            "coding": "Non-coding"
        })

    shuffled_df = pd.DataFrame(shuffled_data)
    total_negative=len(shuffled_df)
    # --- Final report ---
    print("\n📊 Summary of the shuffle process:")
    print(f" • Total sequences in original df: {total}")
    print(f" • Total sequences in negative df: {total_negative}")
    print(f" • Successfully shuffled sequences: {len(shuffled_df)}")
    print(f" • Skipped because not a multiple of 3: {skipped_non_triplet}")
    print(f" • Skipped for being too short (<{skipped_short_size} nt): {skipped_short}")
    print(f" • Skipped for being repetitive: {skipped_repetitive}")

    total_skipped = skipped_non_triplet + skipped_short + skipped_repetitive
    if total_skipped > 0:
        print(f" ⚠️ Total of {total_skipped} sequences discarded.")

    print(f" ✅ Finished! {len(shuffled_df)} negative sequences generated.\n")

    return shuffled_df



def generate_negative_dataset(input_csv, seq_col, id_col, output_csv):
    """
    Reads the input CSV, generates negative sequences, and saves everything to a new CSV file.
    The negatives have only id_col, seq_col, and coding filled; the other columns are empty.
    """
    print(f"Reading CSV: {input_csv}")
    df = pd.read_csv(input_csv)

    # Add "coding" column with "Coding" value for the original data
    df["coding"] = "Coding"

    # Generate negative data
    shuffled_df = shuffle_nt_in_file(df, seq_col, id_col)

    # Ensure the negatives have all the columns of the original dataset
    for col in df.columns:
        if col not in shuffled_df.columns:
            shuffled_df[col] = ""

    # Reorder columns according to the original dataset
    shuffled_df = shuffled_df[df.columns]

    # Join original + negatives
    combined_df = pd.concat([df, shuffled_df], ignore_index=True)

    # Save final result
    os.makedirs(os.path.dirname(output_csv), exist_ok=True)
    combined_df.to_csv(output_csv, index=False)

    print(f"Final file saved at: {output_csv}")
    print(f"Total sequences: {len(combined_df)} ({len(df)} positive, {len(shuffled_df)} negative)")


    check_for_duplicate_sequences(df, id_col, seq_col, coding_col="coding")

    return combined_df


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description="Generate a dataset with negative sequences from a CSV file")
    parser.add_argument("-i", "--input", required=True, help="Path to the input CSV file")
    parser.add_argument("-s", "--seq_col", required=True, help="Name of the column with nucleotide sequences")
    parser.add_argument("-d", "--id_col", required=True, help="Name of the column with sequence IDs")
    parser.add_argument("-o", "--output", required=True, help="Path to the output CSV file")
    args = parser.parse_args()

    generate_negative_dataset(args.input, args.seq_col, args.id_col, args.output)
