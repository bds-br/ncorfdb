# -*- coding: latin-1 -*-

import argparse
import pandas as pd
from upsetplot import UpSet, from_memberships
import matplotlib.pyplot as plt
import os
import matplotlib.colors as mcolors
import numpy as np



def resolve_paths(experiment_name):
    base_dir = os.path.abspath(os.path.dirname(__file__))
    input_path = os.path.join(base_dir,'..', 'result',experiment_name, f'{experiment_name}.txt')

    output_dir = os.path.join(base_dir,'..', 'result', experiment_name)
    os.makedirs(output_dir, exist_ok=True)
    return input_path, output_dir


def main():
    parser = argparse.ArgumentParser(description="Generates an UpSet plot from a CSV (,) with distinct colors per paper_citation")
    parser.add_argument('-i', '--input', required=True, help='Comma-separated CSV file')
    args = parser.parse_args()
    input_path, output_dir=resolve_paths(args.input)
    # Read the CSV
    df = pd.read_csv(input_path, sep=',', dtype=str)

    # Check if the columns exist
    if 'paper_citation' not in df.columns or 'aa_orf_sequence' not in df.columns:
        raise ValueError("The CSV file must contain the columns 'paper_citation' and 'aa_orf_sequence'.")

    # Group unique values by paper_citation
    grouped = df.groupby('paper_citation')['aa_orf_sequence'].apply(set)

    # Create a list of sets (for the UpSet plot)
    seq_to_papers = {}
    for paper, seqs in grouped.items():
        for seq in seqs:
            seq_to_papers.setdefault(seq, set()).add(paper)

    memberships = [list(papers) for papers in seq_to_papers.values()]
    data = from_memberships(memberships)

    unique_papers = grouped.index.tolist()

    # Generate distinct colors — very different
    cmap = plt.get_cmap('tab20', len(unique_papers))  # 20 well-separated colors
    paper_colors = {paper: cmap(i) for i, paper in enumerate(unique_papers)}


    data = from_memberships(memberships)

    # Convert to DataFrame for custom sorting
    df = data.to_frame("count")

    # Compute the degree (number of active sets) for each intersection
    df["degree"] = [sum(idx) for idx in df.index]

    # Sort exclusive intersections (degree == 1) by descending count
    exclusive = (
        df[df["degree"] == 1]
        .sort_values("count", ascending=False)
    )

    # Sort all other intersections (degree > 1) by descending count
    intersections = (
        df[df["degree"] > 1]
        .sort_values("count", ascending=False)
    )

    # Concatenate the two groups:
    #   1. Exclusive intersections
    #   2. Shared intersections
    data = pd.concat([exclusive, intersections])["count"]

    # Create UpSet plot
    upset = UpSet(
    data,
    subset_size="count",
    show_counts=True,
    sort_by="input"  # Preserve the custom ordering
    )

    # Plot the graph
    fig = upset.plot()

    # Color each bar of each set with its distinct color
    bars = fig["intersections"].patches
    for patch, active in zip(bars, upset.intersections.index):
        # Apply the color of the first active paper in the combination
        active_papers = [p for p, a in zip(unique_papers, active) if a]
        if active_papers:
            patch.set_facecolor(paper_colors[active_papers[0]])
        else:
            patch.set_facecolor('grey')

    # Adjust font sizes
    plt.xticks(fontsize=6)
    plt.yticks(fontsize=6)

    # Reduce the size of annotations on the bars (if they exist)
    for text in plt.gca().texts:
        text.set_fontsize(6)

    # Adjust overall spacing
    plt.tight_layout()

    # Save the plot
    output_file = os.path.splitext(args.input)[0] + "_upset_colored.png"
    plt.savefig(os.path.join(output_dir, output_file), dpi=300, bbox_inches='tight')
    print(f"✅ Plot saved to: {output_file}")

if __name__ == "__main__":
    main()
