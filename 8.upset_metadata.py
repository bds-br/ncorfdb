# -*- coding: latin-1 -*-

import argparse
import json
import os

import pandas as pd
from upsetplot import UpSet
import matplotlib.pyplot as plt


##############################################################################
# CONFIGURATION
##############################################################################

def load_config(config_path):

    with open(
        config_path,
        'r',
        encoding='utf-8'
    ) as f:
        return json.load(f)


##############################################################################
# PATHS
##############################################################################

def resolve_paths(experiment_name):

    base_dir = os.path.abspath(
        os.path.dirname(__file__)
    )

    input_path = os.path.join(
        base_dir,
        'result',
        experiment_name,
        f'{experiment_name}.txt'
    )

    output_dir = os.path.join(
        base_dir,
        'result',
        experiment_name,
        'plots_metadata'
    )

    os.makedirs(
        output_dir,
        exist_ok=True
    )

    return input_path, output_dir


##############################################################################
# DATA
##############################################################################

def load_experiment_data(input_path):

    df = pd.read_csv(
        input_path,
        sep=',',
        dtype=str
    )

    required_columns = [
        'paper_citation',
        'aa_orf_sequence'
    ]

    missing_columns = [
        column
        for column in required_columns
        if column not in df.columns
    ]

    if missing_columns:

        raise ValueError(
            'The input file is missing required columns: '
            + ', '.join(missing_columns)
        )

    return df


##############################################################################
# MAIN
##############################################################################

def main():

    print("Loading Metadata")

    parser = argparse.ArgumentParser(
        description='Generate metadata plots.'
    )

    parser.add_argument(
        '-i',
        '--input',
        required=True,
        help='JSON experiment configuration file.'
    )

    args = parser.parse_args()

    # ----------------------------------------------------------------------
    # Configuration
    # ----------------------------------------------------------------------

    config = load_config(
        args.input
    )

    experiment_name = config.get(
        'experiment_name'
    )

    if not experiment_name:

        raise ValueError(
            'JSON must contain experiment_name.'
        )

    print(
        f"Experiment: {experiment_name}"
    )

    # ----------------------------------------------------------------------
    # Paths
    # ----------------------------------------------------------------------

    input_path, output_dir = resolve_paths(
        experiment_name
    )

    if not os.path.exists(input_path):

        raise FileNotFoundError(
            f'File not found: {input_path}'
        )

    print(
        f"Input: {input_path}"
    )

    print(
        f"Output: {output_dir}"
    )

    # ----------------------------------------------------------------------
    # Data
    # ----------------------------------------------------------------------

    df = load_experiment_data(
        input_path
    )

    # ----------------------------------------------------------------------
    # Group unique sequences by paper
    # ----------------------------------------------------------------------

    grouped = (
        df.groupby(
            'paper_citation'
        )[
            'aa_orf_sequence'
        ]
        .apply(set)
    )

    # ----------------------------------------------------------------------
    # Sort papers by number of unique sequences
    # ----------------------------------------------------------------------

    paper_sequence_counts = (
        grouped
        .apply(len)
        .sort_values(
            ascending=False
        )
    )

    unique_papers = (
        paper_sequence_counts
        .index
        .tolist()
    )

    print(
        "\nPapers ordered by number of unique sequences:"
    )

    for paper, count in paper_sequence_counts.items():

        print(
            f"  {paper}: {count}"
        )

    # ----------------------------------------------------------------------
    # Sequence -> papers mapping
    # ----------------------------------------------------------------------

    seq_to_papers = {}

    for paper, sequences in grouped.items():

        for sequence in sequences:

            seq_to_papers.setdefault(
                sequence,
                set()
            ).add(paper)

    # ----------------------------------------------------------------------
    # Membership matrix
    # ----------------------------------------------------------------------

    membership_df = pd.DataFrame(
        [
            {
                paper: paper in papers
                for paper in unique_papers
            }
            for papers in seq_to_papers.values()
        ]
    )

    # ----------------------------------------------------------------------
    # Aggregate identical intersections
    # ----------------------------------------------------------------------
    #
    # Each row represents one sequence.
    #
    # Here we group sequences that have exactly the same combination
    # of papers and count how many sequences belong to each combination.
    # ----------------------------------------------------------------------

    data_df = (
        membership_df
        .groupby(
            unique_papers,
            sort=False
        )
        .size()
        .reset_index(
            name='count'
        )
    )

    # ----------------------------------------------------------------------
    # Calculate degree
    # ----------------------------------------------------------------------

    data_df['degree'] = (
        data_df[
            unique_papers
        ]
        .sum(
            axis=1
        )
    )

    # ----------------------------------------------------------------------
    # Individual intersections
    # ----------------------------------------------------------------------
    #
    # Exactly ONE paper.
    #
    # Largest -> smallest
    # ----------------------------------------------------------------------

    individual = (
        data_df[
            data_df['degree'] == 1
        ]
        .sort_values(
            by='count',
            ascending=False,
            kind='stable'
        )
    )

    # ----------------------------------------------------------------------
    # Collective intersections
    # ----------------------------------------------------------------------
    #
    # TWO OR MORE papers.
    #
    # Largest -> smallest
    # ----------------------------------------------------------------------

    collective = (
        data_df[
            data_df['degree'] > 1
        ]
        .sort_values(
            by='count',
            ascending=False,
            kind='stable'
        )
    )

    # ----------------------------------------------------------------------
    # Final order
    # ----------------------------------------------------------------------
    #
    # INDIVIDUAL:
    #     largest -> smallest
    #
    # COLLECTIVE:
    #     largest -> smallest
    # ----------------------------------------------------------------------

    ordered_data = pd.concat(
        [
            individual,
            collective
        ],
        ignore_index=True
    )

    # ----------------------------------------------------------------------
    # Create UpSet MultiIndex
    # ----------------------------------------------------------------------

    ordered_index = pd.MultiIndex.from_frame(
        ordered_data[
            unique_papers
        ]
    )

    data = pd.Series(
        ordered_data[
            'count'
        ].to_numpy(),
        index=ordered_index,
        name='count'
    )

    # ----------------------------------------------------------------------
    # Debug: print intersection order
    # ----------------------------------------------------------------------

    print(
        "\nIntersection order:"
    )

    for _, row in ordered_data.iterrows():

        active_papers = [
            paper
            for paper in unique_papers
            if row[paper]
        ]

        intersection_type = (
            'INDIVIDUAL'
            if row['degree'] == 1
            else 'COLLECTIVE'
        )

        print(
            f"  {intersection_type:10s} | "
            f"{int(row['count']):8d} | "
            f"{' + '.join(active_papers)}"
        )

    # ----------------------------------------------------------------------
    # Colors
    # ----------------------------------------------------------------------

    cmap = plt.get_cmap(
        'tab20',
        len(unique_papers)
    )

    paper_colors = {
        paper: cmap(i)
        for i, paper
        in enumerate(unique_papers)
    }

    # ----------------------------------------------------------------------
    # UpSet plot
    # ----------------------------------------------------------------------

    upset = UpSet(
        data,
        subset_size='sum',
        show_counts=True,

        # Preserve our manually defined intersection order
        sort_by='input',

        # Preserve paper order
        sort_categories_by='input'
    )

    fig = upset.plot()

    # ----------------------------------------------------------------------
    # Color intersection bars
    # ----------------------------------------------------------------------

    bars = fig[
        'intersections'
    ].patches

    for patch, active in zip(
        bars,
        upset.intersections.index
    ):

        active_papers = [
            paper
            for paper, is_active
            in zip(
                unique_papers,
                active
            )
            if is_active
        ]

        if active_papers:

            patch.set_facecolor(
                paper_colors[
                    active_papers[0]
                ]
            )

        else:

            patch.set_facecolor(
                'grey'
            )

    # ----------------------------------------------------------------------
    # Formatting
    # ----------------------------------------------------------------------

    plt.xticks(
        fontsize=6
    )

    plt.yticks(
        fontsize=6
    )

    for text in plt.gca().texts:

        text.set_fontsize(
            6
        )

    plt.tight_layout()

    # ----------------------------------------------------------------------
    # Export
    # ----------------------------------------------------------------------

    output_base = os.path.join(
        output_dir,
        'aa_orf_upset_colored'
    )

    plt.savefig(
        f'{output_base}.png',
        dpi=300,
        bbox_inches='tight'
    )

    plt.savefig(
        f'{output_base}.pdf',
        bbox_inches='tight'
    )

    plt.savefig(
        f'{output_base}.svg',
        bbox_inches='tight'
    )

    plt.close()

    # ----------------------------------------------------------------------
    # Done
    # ----------------------------------------------------------------------

    print(
        "\nPlots saved:"
    )

    print(
        f"  {output_base}.png"
    )

    print(
        f"  {output_base}.pdf"
    )

    print(
        f"  {output_base}.svg"
    )


##############################################################################
# ENTRY POINT
##############################################################################

if __name__ == "__main__":

    main()