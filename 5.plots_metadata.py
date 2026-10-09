import matplotlib
import matplotlib.pyplot as plt
import matplotlib.gridspec as gridspec
import pandas as pd
import numpy as np
from itertools import combinations
import json
import argparse
import os
import seaborn as sns


##############################################################################
# CONFIG
##############################################################################

def load_config(json_file):

    with open(
        json_file,
        'r',
        encoding='utf-8'
    ) as f:

        return json.load(f)


def resolve_paths(experiment_name):

    base_dir = os.path.abspath(
        os.path.dirname(__file__)
    )

    input_path = os.path.join(
        base_dir,
        'metadata',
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


def load_experiment_data(input_path):

    """Loads experiment data from a CSV file with specified dtypes."""

    dtypes = {
        'paper_citation': 'category',
        'orf_type': 'category',
        'orf_subtype': 'category',
        'evidence': 'category',
        'anotation_score': 'category',
        'start_codon': 'category',
        'aa_orf_length': 'float32',
        'aa_orf_sequence': 'object'
    }

    return pd.read_csv(
        input_path,
        sep=',',
        dtype=dtypes,
        low_memory=False
    )


##############################################################################
# SHARED DEFINITIONS
##############################################################################

def get_paper_citation_colors(df):

    """
    Creates a consistent color mapping for paper citations.

    This mapping is shared by all plots that use paper_citation.
    """

    unique_citations = (
        sorted(
            df['paper_citation']
            .astype(str)
            .unique()
        )
    )

    colors = sns.color_palette(
        'muted',
        n_colors=len(unique_citations)
    )

    paper_citation_colors = dict(
        zip(
            unique_citations,
            colors
        )
    )

    return paper_citation_colors


##############################################################################
# PLOT #1
# Count peptide by datasource (paper_citation)
##############################################################################

def plot_peptide_by_datasource(
    df,
    output_dir,
    paper_citation_colors,
    top_n=3
):

    """
    Plot #1.

    Count peptides by datasource (paper_citation).

    The top N datasources are shown individually.
    Remaining datasources are grouped as 'Others'.
    """

    # ----------------------------------------------------------------------
    # Count peptides
    # ----------------------------------------------------------------------

    paper_citation_counts = (
        df['paper_citation']
        .astype(str)
        .value_counts()
        .reset_index()
    )

    paper_citation_counts.columns = [
        'paper_citation',
        'peptide_count'
    ]

    # ----------------------------------------------------------------------
    # Top N
    # ----------------------------------------------------------------------

    top_citations = (
        paper_citation_counts
        .nlargest(
            top_n,
            'peptide_count'
        )['paper_citation']
        .tolist()
    )

    # ----------------------------------------------------------------------
    # Group citations
    # ----------------------------------------------------------------------

    df_grouped = df.copy()

    df_grouped['paper_citation_group'] = (
        df_grouped['paper_citation']
        .astype(str)
        .apply(
            lambda citation:
                citation
                if citation in top_citations
                else 'Others'
        )
    )

    # ----------------------------------------------------------------------
    # Recalculate counts
    # ----------------------------------------------------------------------

    paper_citation_counts_grouped = (
        df_grouped['paper_citation_group']
        .value_counts()
        .reset_index()
    )

    paper_citation_counts_grouped.columns = [
        'paper_citation_group',
        'peptide_count'
    ]

    paper_citation_counts_grouped = (
        paper_citation_counts_grouped
        .sort_values(
            by='peptide_count',
            ascending=False
        )
    )

    labels = (
        paper_citation_counts_grouped[
            'paper_citation_group'
        ]
    )

    sizes = (
        paper_citation_counts_grouped[
            'peptide_count'
        ]
    )

    # ----------------------------------------------------------------------
    # Colors
    # ----------------------------------------------------------------------

    colors = [
        paper_citation_colors.get(
            citation,
            '#406f83'
        )
        if citation != 'Others'
        else '#406f83'

        for citation in labels
    ]

    # ----------------------------------------------------------------------
    # Figure
    # ----------------------------------------------------------------------

    sns.set_theme(
        style='white',
        context='paper',
        font_scale=1.5
    )

    fig, ax = plt.subplots(
        figsize=(14, 14),
        dpi=600
    )

    wedges, _ = ax.pie(
        sizes,
        colors=colors,
        startangle=-15,
        labels=None,
        wedgeprops=dict(
            edgecolor='white',
            linewidth=1
        )
    )

    total = sizes.sum()

    # ----------------------------------------------------------------------
    # Labels
    # ----------------------------------------------------------------------

    count = 0

    for wedge, value, label_text in zip(
        wedges,
        sizes,
        labels
    ):

        pct = (
            value /
            total *
            100
        )

        angle = (
            wedge.theta1 +
            wedge.theta2
        ) / 2

        x = np.cos(
            np.deg2rad(angle)
        )

        y = np.sin(
            np.deg2rad(angle)
        )

        display_label = (
            f'{label_text}\n'
            f'{value:,}\n'
            f'{pct:.2f}%'
        )

        # --------------------------------------------------------------
        # Internal label
        # --------------------------------------------------------------

        if (
            pct >= 2
            or label_text == 'Others'
        ):

            rotation = angle

            if 90 < rotation < 270:
                rotation += 180

            ax.text(
                0.65 * x,
                0.65 * y,
                display_label,
                ha='center',
                va='center',
                fontsize=18,
                fontweight='bold',
                color='white',
                rotation=rotation,
                rotation_mode='anchor'
            )

        # --------------------------------------------------------------
        # External label
        # --------------------------------------------------------------

        else:

            rotation = angle

            if 90 < rotation < 270:
                rotation += 180

            ax.annotate(
                display_label,
                xy=(
                    0.95 * x,
                    0.95 * y
                ),
                xytext=(
                    1.15 * x,
                    (1.3 - count) * y
                ),
                ha='center',
                va='center',
                fontsize=14,
                color='black',
                rotation=rotation,
                arrowprops=dict(
                    arrowstyle='-',
                    lw=0.8,
                    color='black'
                )
            )

            count += 0.1

    # ----------------------------------------------------------------------
    # Formatting
    # ----------------------------------------------------------------------

    ax.set_title('')

    ax.axis('equal')

    plt.tight_layout()

    # ----------------------------------------------------------------------
    # Save
    # ----------------------------------------------------------------------

    plt.savefig(
        os.path.join(
            output_dir,
            '01_peptide_by_datasource.png'
        ),
        dpi=600,
        bbox_inches='tight'
    )

    plt.savefig(
        os.path.join(
            output_dir,
            '01_peptide_by_datasource.pdf'
        ),
        bbox_inches='tight'
    )

    plt.savefig(
        os.path.join(
            output_dir,
            '01_peptide_by_datasource.svg'
        ),
        bbox_inches='tight'
    )

    plt.close(fig)


##############################################################################
# PLOT #2
# Color Mapping for Paper Citations
##############################################################################

def plot_paper_citation_colors(
    df,
    output_dir,
    paper_citation_colors
):

    """
    Plot #2.

    Displays the color mapping assigned to each paper citation
    together with its peptide count.
    """

    # ----------------------------------------------------------------------
    # Peptide counts
    # ----------------------------------------------------------------------

    paper_citation_counts = (
        df['paper_citation']
        .astype(str)
        .value_counts()
        .reset_index()
    )

    paper_citation_counts.columns = [
        'paper_citation',
        'peptide_count'
    ]

    citation_to_count = dict(
        zip(
            paper_citation_counts['paper_citation'],
            paper_citation_counts['peptide_count']
        )
    )

    # ----------------------------------------------------------------------
    # Sort citations
    # ----------------------------------------------------------------------

    sorted_citations = sorted(
        paper_citation_colors.keys()
    )

    # ----------------------------------------------------------------------
    # Figure
    # ----------------------------------------------------------------------

    fig, ax = plt.subplots(
        figsize=(
            12,
            max(
                2,
                len(sorted_citations) * 0.7
            )
        ),
        dpi=600
    )

    # ----------------------------------------------------------------------
    # Plot mapping
    # ----------------------------------------------------------------------

    for i, citation in enumerate(
        sorted_citations
    ):

        color = paper_citation_colors[
            citation
        ]

        count = citation_to_count.get(
            citation,
            0
        )

        ax.add_patch(
            plt.Rectangle(
                (
                    0,
                    i - 0.4
                ),
                0.05,
                0.8,
                color=color,
                ec='black',
                lw=0.5
            )
        )

        ax.text(
            0.06,
            i,
            f'{citation} ({count:,})',
            va='center',
            ha='left',
            fontsize=10
        )

    # ----------------------------------------------------------------------
    # Formatting
    # ----------------------------------------------------------------------

    ax.set_title(
        'Color Mapping for Paper Citations',
        loc='left'
    )

    ax.set_yticks([])
    ax.set_xticks([])

    ax.set_xlim(
        0,
        1.0
    )

    ax.set_ylim(
        -0.5,
        len(sorted_citations) - 0.5
    )

    ax.spines['right'].set_visible(False)
    ax.spines['top'].set_visible(False)
    ax.spines['bottom'].set_visible(False)
    ax.spines['left'].set_visible(False)

    plt.tight_layout()

    # ----------------------------------------------------------------------
    # Save
    # ----------------------------------------------------------------------

    plt.savefig(
        os.path.join(
            output_dir,
            '02_paper_citation_colors.png'
        ),
        dpi=600,
        bbox_inches='tight'
    )

    plt.savefig(
        os.path.join(
            output_dir,
            '02_paper_citation_colors.pdf'
        ),
        bbox_inches='tight'
    )

    plt.savefig(
        os.path.join(
            output_dir,
            '02_paper_citation_colors.svg'
        ),
        bbox_inches='tight'
    )

    plt.close(fig)


##############################################################################
# PLOT #3
# Detailed peptide count by datasource excluding top N
##############################################################################

def plot_detailed_peptide_by_datasource(
    df,
    output_dir,
    paper_citation_colors,
    top_n=3
):

    """
    Plot #3.

    Shows the individual peptide counts for all paper citations
    excluding the top N largest datasources.

    Each remaining datasource is represented as an individual
    slice in the pie chart.
    """

    # ----------------------------------------------------------------------
    # Seaborn configuration
    # ----------------------------------------------------------------------

    sns.set_theme(
        style='white',
        context='paper',
        font_scale=1.5
    )

    # ----------------------------------------------------------------------
    # Count peptides by paper citation
    # ----------------------------------------------------------------------

    paper_citation_counts = (
        df['paper_citation']
        .astype(str)
        .value_counts()
        .reset_index()
    )

    paper_citation_counts.columns = [
        'paper_citation',
        'peptide_count'
    ]

    # ----------------------------------------------------------------------
    # Identify top N citations to exclude
    # ----------------------------------------------------------------------

    top_citations_to_exclude = (
        paper_citation_counts
        .nlargest(
            top_n,
            'peptide_count'
        )['paper_citation']
        .tolist()
    )

    # ----------------------------------------------------------------------
    # Keep only citations outside the top N
    # ----------------------------------------------------------------------

    filtered_citation_counts = (
        paper_citation_counts[
            ~paper_citation_counts[
                'paper_citation'
            ].isin(
                top_citations_to_exclude
            )
        ]
        .copy()
    )

    # ----------------------------------------------------------------------
    # Sort by peptide count
    # ----------------------------------------------------------------------

    filtered_citation_counts = (
        filtered_citation_counts
        .sort_values(
            by='peptide_count',
            ascending=False
        )
    )

    labels = (
        filtered_citation_counts[
            'paper_citation'
        ]
    )

    sizes = (
        filtered_citation_counts[
            'peptide_count'
        ]
    )

    # ----------------------------------------------------------------------
    # Check whether there are citations to plot
    # ----------------------------------------------------------------------

    if len(labels) == 0:

        print(
            'Plot #3 skipped: no paper citations remain '
            'after excluding the top N.'
        )

        return

    # ----------------------------------------------------------------------
    # Assign colors
    # ----------------------------------------------------------------------

    colors = [
        paper_citation_colors.get(
            citation,
            '#808080'
        )
        for citation in labels
    ]

    # ----------------------------------------------------------------------
    # Figure
    # ----------------------------------------------------------------------

    fig, ax = plt.subplots(
        figsize=(14, 14),
        dpi=600
    )

    wedges, _ = ax.pie(
        sizes,
        colors=colors,
        startangle=-15,
        labels=None,
        wedgeprops=dict(
            edgecolor='white',
            linewidth=1
        )
    )

    total = sizes.sum()

    # ----------------------------------------------------------------------
    # Labels
    # ----------------------------------------------------------------------

    for wedge, value, label_text in zip(
        wedges,
        sizes,
        labels
    ):

        pct = (
            value /
            total *
            100
        )

        angle = (
            wedge.theta1 +
            wedge.theta2
        ) / 2

        x = np.cos(
            np.deg2rad(angle)
        )

        y = np.sin(
            np.deg2rad(angle)
        )

        display_label = (
            f'{label_text}\n'
            f'{value:,}\n'
            f'{pct:.2f}%'
        )

        # --------------------------------------------------------------
        # >= 2% → internal label
        # --------------------------------------------------------------

        if pct >= 2:

            rotation = angle

            if 90 < rotation < 270:
                rotation += 180

            ax.text(
                0.65 * x,
                0.65 * y,
                display_label,
                ha='center',
                va='center',
                fontsize=18,
                fontweight='bold',
                color='white',
                rotation=rotation,
                rotation_mode='anchor'
            )

        # --------------------------------------------------------------
        # < 2% → external label
        # --------------------------------------------------------------

        else:

            ax.annotate(
                display_label,
                xy=(
                    x,
                    y
                ),
                xytext=(
                    1.2 * x,
                    1.2 * y
                ),
                ha=(
                    'left'
                    if x > 0
                    else 'right'
                ),
                va='center',
                fontsize=14,
                arrowprops=dict(
                    arrowstyle='-',
                    color='black',
                    lw=1.2,
                    shrinkA=10,
                    shrinkB=0
                )
            )

    # ----------------------------------------------------------------------
    # Formatting
    # ----------------------------------------------------------------------

    ax.set_title('')

    ax.axis('equal')

    plt.tight_layout()

    # ----------------------------------------------------------------------
    # Save
    # ----------------------------------------------------------------------

    plt.savefig(
        os.path.join(
            output_dir,
            '03_detailed_peptide_by_datasource.png'
        ),
        dpi=600,
        bbox_inches='tight'
    )

    plt.savefig(
        os.path.join(
            output_dir,
            '03_detailed_peptide_by_datasource.pdf'
        ),
        bbox_inches='tight'
    )

    plt.savefig(
        os.path.join(
            output_dir,
            '03_detailed_peptide_by_datasource.svg'
        ),
        bbox_inches='tight'
    )

    plt.close(fig)

##############################################################################
# PLOT #4
# Count peptide by datasource by ORF type
##############################################################################

def plot_peptide_by_datasource_by_orf_type(
    df,
    output_dir,
    paper_citation_colors
):

    """
    Plot #4.

    Shows the relative composition of paper citations within each ORF type.

    - Bars represent the relative composition (%) of each datasource.
    - Datasource colors are inherited from paper_citation_colors.
    - Absolute peptide counts are displayed inside sufficiently large segments.
    - The line represents the relative total abundance of each ORF type.
    """

    # ----------------------------------------------------------------------
    # Seaborn configuration
    # ----------------------------------------------------------------------

    sns.set_theme(
        style='white',
        context='paper',
        font_scale=1.5
    )

    # ----------------------------------------------------------------------
    # Counts
    # ----------------------------------------------------------------------

    count_df = (
        df.groupby(
            [
                'orf_type',
                'paper_citation'
            ],
            observed=True
        )
        .size()
        .reset_index(
            name='count'
        )
    )

    # ----------------------------------------------------------------------
    # Matrix
    # ----------------------------------------------------------------------

    pivot_df = (
        count_df
        .pivot(
            index='orf_type',
            columns='paper_citation',
            values='count'
        )
        .fillna(0)
    )

    # ----------------------------------------------------------------------
    # Total by ORF type
    # ----------------------------------------------------------------------

    totals = pivot_df.sum(
        axis=1
    )

    # ----------------------------------------------------------------------
    # Convert to percentage
    # ----------------------------------------------------------------------

    pivot_pct = (
        pivot_df
        .div(
            pivot_df.sum(axis=1),
            axis=0
        )
        * 100
    )

    # ----------------------------------------------------------------------
    # Order by total abundance
    # ----------------------------------------------------------------------

    order = (
        totals
        .sort_values(
            ascending=False
        )
        .index
    )

    pivot_df = pivot_df.loc[
        order
    ]

    pivot_pct = pivot_pct.loc[
        order
    ]

    totals = totals.loc[
        order
    ]

    # ----------------------------------------------------------------------
    # Relative totals for line
    # ----------------------------------------------------------------------

    relative_totals = (
        totals
        / totals.max()
        * 100
    )

    # ----------------------------------------------------------------------
    # Colors
    # ----------------------------------------------------------------------

    colors = [
        paper_citation_colors.get(
            citation,
            '#808080'
        )
        for citation in pivot_pct.columns
    ]

    # ----------------------------------------------------------------------
    # Figure
    # ----------------------------------------------------------------------

    fig, ax = plt.subplots(
        figsize=(16, 8),
        dpi=600
    )

    # ----------------------------------------------------------------------
    # Stacked bars
    # ----------------------------------------------------------------------

    pivot_pct.plot(
        kind='bar',
        stacked=True,
        color=colors,
        width=0.8,
        ax=ax
    )

    # ----------------------------------------------------------------------
    # Relative abundance line
    # ----------------------------------------------------------------------

    ax.plot(
        range(
            len(relative_totals)
        ),
        relative_totals.values,
        color='red',
        linewidth=4,
        marker='o',
        markersize=10,
        markerfacecolor='white',
        zorder=100
    )

    # ----------------------------------------------------------------------
    # Total at top of bars
    # ----------------------------------------------------------------------

    for i, total in enumerate(
        totals
    ):

        ax.text(
            i,
            102,
            f'{int(total):,}',
            ha='center',
            va='bottom',
            fontsize=10,
            fontweight='bold'
        )

    # ----------------------------------------------------------------------
    # Absolute values inside segments
    # ----------------------------------------------------------------------

    for bar_idx, orf_type in enumerate(
        pivot_pct.index
    ):

        cumulative = 0

        for datasource in pivot_pct.columns:

            pct = pivot_pct.loc[
                orf_type,
                datasource
            ]

            count = pivot_df.loc[
                orf_type,
                datasource
            ]

            # --------------------------------------------------------------
            # Ignore empty segments
            # --------------------------------------------------------------

            if count == 0:
                continue

            # --------------------------------------------------------------
            # Center of segment
            # --------------------------------------------------------------

            center_y = (
                cumulative
                + pct / 2
            )

            # --------------------------------------------------------------
            # Display absolute count when segment is large enough
            # --------------------------------------------------------------

            if pct >= 5:

                ax.text(
                    bar_idx,
                    center_y,
                    f'{int(count):,}',
                    ha='center',
                    va='center',
                    fontsize=10,
                    color='white',
                    fontweight='bold'
                )

            cumulative += pct

    # ----------------------------------------------------------------------
    # Axes
    # ----------------------------------------------------------------------

    ax.set_ylim(
        0,
        110
    )

    ax.set_xlabel(
        ''
    )

    ax.set_ylabel(
        'Relative composition (%)'
    )

    ax.set_title(
        ''
    )

    # ----------------------------------------------------------------------
    # Remove legend
    # ----------------------------------------------------------------------

    legend = ax.get_legend()

    if legend is not None:
        legend.remove()

    # ----------------------------------------------------------------------
    # Remove borders
    # ----------------------------------------------------------------------

    sns.despine()

    # ----------------------------------------------------------------------
    # Layout
    # ----------------------------------------------------------------------

    plt.tight_layout()

    # ----------------------------------------------------------------------
    # Export
    # ----------------------------------------------------------------------

    plt.savefig(
        os.path.join(
            output_dir,
            '04_orf_type_relative_abundance.png'
        ),
        dpi=600,
        bbox_inches='tight'
    )

    plt.savefig(
        os.path.join(
            output_dir,
            '04_orf_type_relative_abundance.pdf'
        ),
        bbox_inches='tight'
    )

    plt.savefig(
        os.path.join(
            output_dir,
            '04_orf_type_relative_abundance.svg'
        ),
        bbox_inches='tight'
    )

    plt.close(fig)

##############################################################################
# PLOT #5
# Count peptide by datasource by annotation score
##############################################################################

def plot_peptide_by_datasource_by_annotation_score(
    df,
    output_dir,
    paper_citation_colors
):

    """
    Plot #5.

    Shows the relative composition of paper citations within each
    annotation score.

    - Bars represent relative abundance (%).
    - Each segment represents a paper citation.
    - Absolute peptide counts are displayed inside sufficiently
      large segments.
    - The dark red line represents the relative total abundance
      of each annotation score.
    """

    # ----------------------------------------------------------------------
    # Seaborn configuration
    # ----------------------------------------------------------------------

    sns.set_theme(
        style='white',
        context='paper',
        font_scale=1.5
    )

    # ----------------------------------------------------------------------
    # Counts
    # ----------------------------------------------------------------------

    count_df = (
        df.groupby(
            [
                'anotation_score',
                'paper_citation'
            ],
            observed=True
        )
        .size()
        .reset_index(
            name='count'
        )
    )

    # ----------------------------------------------------------------------
    # Matrix
    # ----------------------------------------------------------------------

    pivot_df = (
        count_df
        .pivot(
            index='anotation_score',
            columns='paper_citation',
            values='count'
        )
        .fillna(0)
    )

    # ----------------------------------------------------------------------
    # Total by annotation score
    # ----------------------------------------------------------------------

    totals = pivot_df.sum(
        axis=1
    )

    # ----------------------------------------------------------------------
    # Convert to percentage
    # ----------------------------------------------------------------------

    pivot_pct = (
        pivot_df
        .div(
            pivot_df.sum(axis=1),
            axis=0
        )
        * 100
    )

    # ----------------------------------------------------------------------
    # Ordering
    # ----------------------------------------------------------------------

    order = (
        totals
        .sort_values(
            ascending=False
        )
        .index
    )

    pivot_df = pivot_df.loc[
        order
    ]

    pivot_pct = pivot_pct.loc[
        order
    ]

    totals = totals.loc[
        order
    ]

    # ----------------------------------------------------------------------
    # Relative abundance
    # ----------------------------------------------------------------------

    relative_totals = (
        totals
        / totals.max()
        * 100
    )

    # ----------------------------------------------------------------------
    # Colors
    # ----------------------------------------------------------------------

    colors = [
        paper_citation_colors.get(
            citation,
            '#808080'
        )
        for citation in pivot_pct.columns
    ]

    # ----------------------------------------------------------------------
    # Figure
    # ----------------------------------------------------------------------

    fig, ax = plt.subplots(
        figsize=(14, 8),
        dpi=600
    )

    # ----------------------------------------------------------------------
    # Stacked bars
    # ----------------------------------------------------------------------

    pivot_pct.plot(
        kind='bar',
        stacked=True,
        color=colors,
        width=0.8,
        ax=ax
    )

    # ----------------------------------------------------------------------
    # Relative abundance line
    # ----------------------------------------------------------------------

    ax.plot(
        range(
            len(relative_totals)
        ),
        relative_totals.values,
        color='darkred',
        linewidth=5,
        marker='o',
        markersize=10,
        markerfacecolor='white',
        markeredgewidth=2,
        zorder=100
    )

    # ----------------------------------------------------------------------
    # Total at top
    # ----------------------------------------------------------------------

    for i, total in enumerate(
        totals
    ):

        ax.text(
            i,
            102,
            f'{int(total):,}',
            ha='center',
            va='bottom',
            fontsize=11,
            fontweight='bold'
        )

    # ----------------------------------------------------------------------
    # Absolute counts inside segments
    # ----------------------------------------------------------------------

    for bar_idx, score in enumerate(
        pivot_pct.index
    ):

        cumulative = 0

        for datasource in pivot_pct.columns:

            pct = pivot_pct.loc[
                score,
                datasource
            ]

            count = pivot_df.loc[
                score,
                datasource
            ]

            # --------------------------------------------------------------
            # Ignore empty segments
            # --------------------------------------------------------------

            if count == 0:
                continue

            # --------------------------------------------------------------
            # Segment center
            # --------------------------------------------------------------

            center_y = (
                cumulative
                + pct / 2
            )

            # --------------------------------------------------------------
            # Display count for sufficiently large segments
            # --------------------------------------------------------------

            if pct >= 5:

                ax.text(
                    bar_idx,
                    center_y,
                    f'{int(count):,}',
                    ha='center',
                    va='center',
                    fontsize=12,
                    color='white',
                    fontweight='bold'
                )

            cumulative += pct

    # ----------------------------------------------------------------------
    # Formatting
    # ----------------------------------------------------------------------

    ax.set_title('')

    ax.set_xlabel(
        'Annotation Score'
    )

    ax.set_ylabel(
        'Relative Abundance (%)'
    )

    ax.set_ylim(
        0,
        110
    )

    ax.tick_params(
        axis='x',
        rotation=0
    )

    # ----------------------------------------------------------------------
    # Remove legend
    # ----------------------------------------------------------------------

    legend = ax.get_legend()

    if legend is not None:
        legend.remove()

    # ----------------------------------------------------------------------
    # Remove borders
    # ----------------------------------------------------------------------

    sns.despine()

    # ----------------------------------------------------------------------
    # Layout
    # ----------------------------------------------------------------------

    plt.tight_layout()

    # ----------------------------------------------------------------------
    # Export
    # ----------------------------------------------------------------------

    plt.savefig(
        os.path.join(
            output_dir,
            '05_annotation_score_relative_abundance.png'
        ),
        dpi=600,
        bbox_inches='tight'
    )

    plt.savefig(
        os.path.join(
            output_dir,
            '05_annotation_score_relative_abundance.pdf'
        ),
        bbox_inches='tight'
    )

    plt.savefig(
        os.path.join(
            output_dir,
            '05_annotation_score_relative_abundance.svg'
        ),
        bbox_inches='tight'
    )

    plt.close(fig)
    
##############################################################################
# PLOT #6
# Violin plot size by datasource (aa_orf_length)
##############################################################################

def plot_violin_size_by_datasource(
    df,
    output_dir
):

    """
    Plot #6.

    Shows the distribution of amino acid ORF length
    by datasource (paper_citation).
    """

    import plotly.express as px

    # ----------------------------------------------------------------------
    # Prepare data
    # ----------------------------------------------------------------------

    tmp = df.copy()

    tmp['aa_orf_length'] = pd.to_numeric(
        tmp['aa_orf_length'],
        errors='coerce'
    )

    tmp = tmp.dropna(
        subset=[
            'aa_orf_length',
            'paper_citation'
        ]
    )

    # ----------------------------------------------------------------------
    # Violin plot
    # ----------------------------------------------------------------------

    fig = px.violin(
        tmp,
        y='paper_citation',
        x='aa_orf_length',
        title='Distribution of Amino Acid ORF Length by Datasource',
        labels={
            'paper_citation': 'Datasource',
            'aa_orf_length': 'Amino Acid ORF Length'
        },
        box=False,
        height=700
    )

    # ----------------------------------------------------------------------
    # X axis
    # ----------------------------------------------------------------------

    fig.update_xaxes(
        rangeslider_visible=True,
        rangemode='tozero'
    )

    # ----------------------------------------------------------------------
    # Output
    # ----------------------------------------------------------------------

    output_path = os.path.join(
        output_dir,
        '06_violin_aa_orf_length_by_datasource.html'
    )

    fig.write_html(
        output_path
    )

    # ----------------------------------------------------------------------
    # Display
    # ----------------------------------------------------------------------

    fig.show()

##############################################################################
# PLOT #7
# Bar plot aa size general all
##############################################################################

def plot_aa_orf_length_histogram(
    df,
    output_dir,
    paper_citation_colors
):

    """
    Plot #7.

    Shows the stacked histogram of amino acid ORF lengths
    across all datasources.
    """

    # ----------------------------------------------------------------------
    # Seaborn configuration
    # ----------------------------------------------------------------------

    sns.set_theme(
        style='white',
        context='paper',
        font_scale=1.5
    )

    # ----------------------------------------------------------------------
    # Prepare data
    # ----------------------------------------------------------------------

    tmp = df.copy()

    tmp['aa_orf_length'] = pd.to_numeric(
        tmp['aa_orf_length'],
        errors='coerce'
    )

    tmp = tmp.dropna(
        subset=[
            'aa_orf_length'
        ]
    )

    # ----------------------------------------------------------------------
    # Order datasources by abundance
    # ----------------------------------------------------------------------

    citation_order = (
        tmp['paper_citation']
        .astype(str)
        .value_counts()
        .index
        .tolist()
    )

    # ----------------------------------------------------------------------
    # Colors
    # ----------------------------------------------------------------------

    colors = [
        paper_citation_colors.get(
            citation,
            '#808080'
        )
        for citation in citation_order
    ]

    # ----------------------------------------------------------------------
    # Histogram data
    # ----------------------------------------------------------------------

    hist_data_filtered = [
        tmp.loc[
            (
                tmp['paper_citation'].astype(str)
                == citation
            )
            &
            (
                tmp['aa_orf_length'] <= 300
            ),
            'aa_orf_length'
        ]
        for citation in citation_order
    ]

    # ----------------------------------------------------------------------
    # Values greater than 300
    # ----------------------------------------------------------------------

    count_greater_than_300 = (
        tmp[
            tmp['aa_orf_length'] > 300
        ]['aa_orf_length']
        .count()
    )

    # ----------------------------------------------------------------------
    # General statistics
    # ----------------------------------------------------------------------

    max_orf_length = (
        tmp['aa_orf_length']
        .max()
    )

    mean_orf_length = (
        tmp['aa_orf_length']
        .mean()
    )

    median_orf_length = (
        tmp['aa_orf_length']
        .median()
    )

    total_orf_count = (
        tmp['aa_orf_length']
        .count()
    )

    # ----------------------------------------------------------------------
    # Figure
    # ----------------------------------------------------------------------

    fig, ax = plt.subplots(
        figsize=(16, 10),
        dpi=600
    )

    # ----------------------------------------------------------------------
    # Stacked histogram
    # ----------------------------------------------------------------------

    ax.hist(
        hist_data_filtered,
        bins=np.arange(
            0,
            301,
            5
        ),
        stacked=True,
        color=colors,
        edgecolor='none'
    )

    # ----------------------------------------------------------------------
    # Annotation
    # ----------------------------------------------------------------------

    annotation_text = (
        f'Values > 300: '
        f'{int(count_greater_than_300):,}'
    )

    if not pd.isna(
        max_orf_length
    ):

        annotation_text += (
            f'\nMax Length: '
            f'{int(max_orf_length):,}'
        )

    if not pd.isna(
        mean_orf_length
    ):

        annotation_text += (
            f'\nMean Length: '
            f'{mean_orf_length:,.2f}'
        )

    if not pd.isna(
        median_orf_length
    ):

        annotation_text += (
            f'\nMedian Length: '
            f'{int(median_orf_length):,}'
        )

    if total_orf_count > 0:

        annotation_text += (
            f'\nTotal Count: '
            f'{int(total_orf_count):,}'
        )

    ax.text(
        0.95,
        0.95,
        annotation_text,
        transform=ax.transAxes,
        ha='right',
        va='top',
        color='red',
        fontsize=10,
        fontweight='bold'
    )

    # ----------------------------------------------------------------------
    # Formatting
    # ----------------------------------------------------------------------

    ax.set_xlim(
        0,
        300
    )

    ax.set_xlabel(
        'Amino Acid ORF Length'
    )

    ax.set_ylabel(
        'Frequency'
    )

    ax.set_title('')

    # ----------------------------------------------------------------------
    # X ticks
    # ----------------------------------------------------------------------

    ax.set_xticks(
        np.arange(
            0,
            301,
            10
        )
    )

    ax.tick_params(
        axis='x',
        rotation=90
    )

    # ----------------------------------------------------------------------
    # Remove borders
    # ----------------------------------------------------------------------

    sns.despine()

    plt.tight_layout()

    # ----------------------------------------------------------------------
    # Export
    # ----------------------------------------------------------------------

    plt.savefig(
        os.path.join(
            output_dir,
            '07_aa_orf_length_histogram_stacked.png'
        ),
        dpi=600,
        bbox_inches='tight'
    )

    plt.savefig(
        os.path.join(
            output_dir,
            '07_aa_orf_length_histogram_stacked.pdf'
        ),
        bbox_inches='tight'
    )

    plt.savefig(
        os.path.join(
            output_dir,
            '07_aa_orf_length_histogram_stacked.svg'
        ),
        bbox_inches='tight'
    )

    plt.close(fig)


##############################################################################
# PLOT #8
# Circular graph — start codon
##############################################################################

def plot_start_codon_nested_pie(
    df,
    output_dir,
    paper_citation_colors
):

    """
    Plot #8.

    Nested pie chart showing:
    - Inner ring: start codon distribution.
    - Outer ring: paper citation composition within each start codon.

    Start codons representing less than 2% of the dataset are grouped
    into 'Others'.
    """

    # ----------------------------------------------------------------------
    # Prepare data
    # ----------------------------------------------------------------------

    tmp = df.copy()

    tmp['start_codon'] = (
        tmp['start_codon']
        .astype(object)
        .fillna('Unknown')
    )

    # ----------------------------------------------------------------------
    # Group start codons < 2%
    # ----------------------------------------------------------------------

    codon_counts = (
        tmp['start_codon']
        .value_counts()
    )

    total_codons = codon_counts.sum()

    rare_codons = codon_counts[
        (
            codon_counts /
            total_codons *
            100
        ) < 2
    ].index

    tmp.loc[
        tmp['start_codon'].isin(
            rare_codons
        ),
        'start_codon'
    ] = 'Others'

    # ----------------------------------------------------------------------
    # Inner ring
    # ----------------------------------------------------------------------

    inner = (
        tmp['start_codon']
        .value_counts()
    )

    # ----------------------------------------------------------------------
    # Outer ring
    # ----------------------------------------------------------------------

    outer = (
        tmp.groupby(
            [
                'start_codon',
                'paper_citation'
            ],
            sort=False,
            observed=True
        )
        .size()
        .reset_index(
            name='count'
        )
    )

    outer['start_codon'] = pd.Categorical(
        outer['start_codon'],
        categories=inner.index,
        ordered=True
    )

    outer = (
        outer
        .sort_values(
            [
                'start_codon',
                'count'
            ],
            ascending=[
                True,
                False
            ]
        )
        .reset_index(
            drop=True
        )
    )

    # ----------------------------------------------------------------------
    # Start codon colors
    # ----------------------------------------------------------------------

    start_codon_colors = {
        'ATG': '#CCCCCC',
        'CTG': '#CCCCCC',
        'GTG': '#CCCCCC',
        'TTG': '#CCCCCC',
        'AAG': '#CCCCCC',
        'ATA': '#CCCCCC',
        'ATC': '#CCCCCC',
        'ATT': '#CCCCCC',
        'Others': '#CCCCCC'
    }

    missing_codons = (
        set(inner.index)
        -
        set(start_codon_colors.keys())
    )

    palette = plt.cm.tab20(
        np.linspace(
            0,
            1,
            max(
                len(missing_codons),
                1
            )
        )
    )

    for codon, color in zip(
        missing_codons,
        palette
    ):
        start_codon_colors[codon] = color

    inner_colors = [
        start_codon_colors[codon]
        for codon in inner.index
    ]

    # ----------------------------------------------------------------------
    # Outer colors
    # ----------------------------------------------------------------------

    outer_values = outer['count']

    outer_colors = [
        paper_citation_colors.get(
            paper,
            '#808080'
        )
        for paper in outer['paper_citation']
    ]

    # ----------------------------------------------------------------------
    # Inner labels
    # ----------------------------------------------------------------------

    inner_labels = []

    total_inner = inner.sum()

    for codon, count in inner.items():

        pct = (
            count /
            total_inner *
            100
        )

        inner_labels.append(
            f'{codon}\n{pct:.1f}%'
        )

    # ----------------------------------------------------------------------
    # Figure
    # ----------------------------------------------------------------------

    fig, ax = plt.subplots(
        figsize=(14, 14),
        dpi=600
    )

    # ----------------------------------------------------------------------
    # Outer ring
    # ----------------------------------------------------------------------

    ax.pie(
        outer_values,
        radius=1.35,
        labels=None,
        colors=outer_colors,
        wedgeprops=dict(
            width=0.18,
            edgecolor='white',
            linewidth=0.5
        )
    )

    # ----------------------------------------------------------------------
    # Inner ring
    # ----------------------------------------------------------------------

    ax.pie(
        inner.values,
        radius=1.17,
        labels=inner_labels,
        labeldistance=0.60,
        colors=inner_colors,
        textprops=dict(
            fontsize=16,
            fontweight='bold',
            color='black'
        ),
        wedgeprops=dict(
            width=0.75,
            edgecolor='black',
            linewidth=1
        )
    )

    # ----------------------------------------------------------------------
    # Centre
    # ----------------------------------------------------------------------

    centre_circle = plt.Circle(
        (0, 0),
        0.42,
        fc='white'
    )

    ax.add_artist(
        centre_circle
    )

    # ----------------------------------------------------------------------
    # Formatting
    # ----------------------------------------------------------------------

    ax.axis('equal')

    plt.tight_layout()

    # ----------------------------------------------------------------------
    # Export
    # ----------------------------------------------------------------------

    plt.savefig(
        os.path.join(
            output_dir,
            '08_start_codon_nested_pie.png'
        ),
        dpi=600,
        bbox_inches='tight'
    )

    plt.savefig(
        os.path.join(
            output_dir,
            '08_start_codon_nested_pie.pdf'
        ),
        bbox_inches='tight'
    )

    plt.savefig(
        os.path.join(
            output_dir,
            '08_start_codon_nested_pie.svg'
        ),
        bbox_inches='tight'
    )

    plt.close(fig)

##############################################################################
# PLOT #9
# Start codon nested pie — Chothani primary set
##############################################################################

def plot_start_codon_nested_pie_chothani(
    df,
    output_dir,
    paper_citation_colors
):

    """
    Plot #9.

    Nested pie chart for the Chothani et al. (2026) primary set.

    The four most abundant start codons are shown individually.
    Remaining start codons are grouped into 'Others'.
    """

    # ----------------------------------------------------------------------
    # Filter dataset
    # ----------------------------------------------------------------------

    tmp = df[
        (
            df['paper_citation']
            .astype(str)
            ==
            'Chothani_et_al (2026)'
        )
        &
        (
            df['primary_set']
            .astype(str)
            ==
            'yes'
        )
    ].copy()

    # ----------------------------------------------------------------------
    # Prepare start codon
    # ----------------------------------------------------------------------

    tmp['start_codon'] = (
        tmp['start_codon']
        .astype(object)
        .fillna('Unknown')
    )

    # ----------------------------------------------------------------------
    # Top 4 + Others
    # ----------------------------------------------------------------------

    codon_counts = (
        tmp['start_codon']
        .value_counts()
    )

    top_4_codons = (
        codon_counts
        .nlargest(4)
        .index
        .tolist()
    )

    tmp.loc[
        ~tmp['start_codon'].isin(
            top_4_codons
        ),
        'start_codon'
    ] = 'Others'

    # ----------------------------------------------------------------------
    # Inner ring
    # ----------------------------------------------------------------------

    inner = (
        tmp['start_codon']
        .value_counts()
    )

    # ----------------------------------------------------------------------
    # Outer ring
    # ----------------------------------------------------------------------

    outer = (
        tmp.groupby(
            [
                'start_codon',
                'paper_citation'
            ],
            sort=False,
            observed=True
        )
        .size()
        .reset_index(
            name='count'
        )
    )

    outer['start_codon'] = pd.Categorical(
        outer['start_codon'],
        categories=inner.index,
        ordered=True
    )

    outer = (
        outer
        .sort_values(
            [
                'start_codon',
                'count'
            ],
            ascending=[
                True,
                False
            ]
        )
        .reset_index(
            drop=True
        )
    )

    # ----------------------------------------------------------------------
    # Start codon colors
    # ----------------------------------------------------------------------

    start_codon_colors = {
        'ATG': '#CCCCCC',
        'CTG': '#CCCCCC',
        'GTG': '#CCCCCC',
        'TTG': '#CCCCCC',
        'AAG': '#CCCCCC',
        'ATA': '#CCCCCC',
        'ATC': '#CCCCCC',
        'ATT': '#CCCCCC',
        'Others': '#808080'
    }

    missing_codons = (
        set(inner.index)
        -
        set(start_codon_colors.keys())
    )

    palette = plt.cm.tab20(
        np.linspace(
            0,
            1,
            max(
                len(missing_codons),
                1
            )
        )
    )

    for codon, color in zip(
        missing_codons,
        palette
    ):
        start_codon_colors[codon] = color

    inner_colors = [
        start_codon_colors[codon]
        for codon in inner.index
    ]

    # ----------------------------------------------------------------------
    # Outer colors
    # ----------------------------------------------------------------------

    outer_values = outer['count']

    outer_colors = [
        paper_citation_colors.get(
            paper,
            '#808080'
        )
        for paper in outer['paper_citation']
    ]

    # ----------------------------------------------------------------------
    # Labels
    # ----------------------------------------------------------------------

    inner_labels = []

    total_inner = inner.sum()

    for codon, count in inner.items():

        pct = (
            count /
            total_inner *
            100
        )

        inner_labels.append(
            f'{codon}\n{pct:.1f}%'
        )

    # ----------------------------------------------------------------------
    # Figure
    # ----------------------------------------------------------------------

    fig, ax = plt.subplots(
        figsize=(14, 14),
        dpi=600
    )

    ax.pie(
        outer_values,
        radius=1.35,
        labels=None,
        colors=outer_colors,
        wedgeprops=dict(
            width=0.18,
            edgecolor='white',
            linewidth=0.5
        )
    )

    ax.pie(
        inner.values,
        radius=1.17,
        labels=inner_labels,
        labeldistance=0.60,
        colors=inner_colors,
        textprops=dict(
            fontsize=16,
            fontweight='bold',
            color='black'
        ),
        wedgeprops=dict(
            width=0.75,
            edgecolor='black',
            linewidth=1
        )
    )

    centre_circle = plt.Circle(
        (0, 0),
        0.42,
        fc='white'
    )

    ax.add_artist(
        centre_circle
    )

    ax.axis('equal')

    plt.tight_layout()

    # ----------------------------------------------------------------------
    # Export
    # ----------------------------------------------------------------------

    plt.savefig(
        os.path.join(
            output_dir,
            '09_chothani_start_codon_nested_pie.png'
        ),
        dpi=600,
        bbox_inches='tight'
    )

    plt.savefig(
        os.path.join(
            output_dir,
            '09_chothani_start_codon_nested_pie.pdf'
        ),
        bbox_inches='tight'
    )

    plt.savefig(
        os.path.join(
            output_dir,
            '09_chothani_start_codon_nested_pie.svg'
        ),
        bbox_inches='tight'
    )

    plt.close(fig)

##############################################################################
# PLOT #10
# Start codon nested pie by datasource
##############################################################################

def plot_start_codon_nested_pie_by_datasource(
    df,
    output_dir,
    paper_citation_colors
):

    """
    Plot #10.

    Generates one nested start-codon plot for each paper citation.

    For each datasource:
    - Top 4 start codons are shown individually.
    - Remaining start codons are grouped into 'Others'.
    """

    unique_citations = (
        df['paper_citation']
        .dropna()
        .astype(str)
        .unique()
    )

    for citation in unique_citations:

        # --------------------------------------------------------------
        # Filter citation
        # --------------------------------------------------------------

        tmp = df[
            df['paper_citation']
            .astype(str)
            ==
            citation
        ].copy()

        if tmp.empty:
            continue

        # --------------------------------------------------------------
        # Start codon
        # --------------------------------------------------------------

        tmp['start_codon'] = (
            tmp['start_codon']
            .astype(object)
            .fillna('Unknown')
        )

        # --------------------------------------------------------------
        # Top 4
        # --------------------------------------------------------------

        codon_counts = (
            tmp['start_codon']
            .value_counts()
        )

        top_4_codons = (
            codon_counts
            .nlargest(4)
            .index
            .tolist()
        )

        tmp.loc[
            ~tmp['start_codon'].isin(
                top_4_codons
            ),
            'start_codon'
        ] = 'Others'

        # --------------------------------------------------------------
        # Inner
        # --------------------------------------------------------------

        inner = (
            tmp['start_codon']
            .value_counts()
        )

        # --------------------------------------------------------------
        # Outer
        # --------------------------------------------------------------

        outer = (
            tmp.groupby(
                [
                    'start_codon',
                    'paper_citation'
                ],
                sort=False,
                observed=True
            )
            .size()
            .reset_index(
                name='count'
            )
        )

        outer['start_codon'] = pd.Categorical(
            outer['start_codon'],
            categories=inner.index,
            ordered=True
        )

        outer = (
            outer
            .sort_values(
                [
                    'start_codon',
                    'count'
                ],
                ascending=[
                    True,
                    False
                ]
            )
            .reset_index(
                drop=True
            )
        )

        # --------------------------------------------------------------
        # Start codon colors
        # --------------------------------------------------------------

        start_codon_colors = {
            'ATG': '#CCCCCC',
            'CTG': '#CCCCCC',
            'GTG': '#CCCCCC',
            'TTG': '#CCCCCC',
            'AAG': '#CCCCCC',
            'ATA': '#CCCCCC',
            'ATC': '#CCCCCC',
            'ATT': '#CCCCCC',
            'Others': '#808080'
        }

        missing_codons = (
            set(inner.index)
            -
            set(start_codon_colors.keys())
        )

        palette = plt.cm.tab20(
            np.linspace(
                0,
                1,
                max(
                    len(missing_codons),
                    1
                )
            )
        )

        for codon, color in zip(
            missing_codons,
            palette
        ):
            start_codon_colors[codon] = color

        inner_colors = [
            start_codon_colors[codon]
            for codon in inner.index
        ]

        # --------------------------------------------------------------
        # Outer colors
        # --------------------------------------------------------------

        outer_values = outer['count']

        outer_colors = [
            paper_citation_colors.get(
                citation,
                '#808080'
            )
            for _ in outer['paper_citation']
        ]

        # --------------------------------------------------------------
        # Labels
        # --------------------------------------------------------------

        inner_labels = []

        total_inner = inner.sum()

        for codon, count in inner.items():

            pct = (
                count /
                total_inner *
                100
            )

            inner_labels.append(
                f'{codon}\n{pct:.1f}%'
            )

        # --------------------------------------------------------------
        # Figure
        # --------------------------------------------------------------

        fig, ax = plt.subplots(
            figsize=(14, 14),
            dpi=600
        )

        ax.pie(
            outer_values,
            radius=1.35,
            labels=None,
            colors=outer_colors,
            wedgeprops=dict(
                width=0.18,
                edgecolor='white',
                linewidth=0.5
            )
        )

        ax.pie(
            inner.values,
            radius=1.17,
            labels=inner_labels,
            labeldistance=0.60,
            colors=inner_colors,
            textprops=dict(
                fontsize=16,
                fontweight='bold',
                color='black'
            ),
            wedgeprops=dict(
                width=0.75,
                edgecolor='black',
                linewidth=1
            )
        )

        centre_circle = plt.Circle(
            (0, 0),
            0.42,
            fc='white'
        )

        ax.add_artist(
            centre_circle
        )

        ax.axis('equal')

        ax.set_title(
            f'Start Codon Distribution for {citation}',
            fontsize=20,
            fontweight='bold'
        )

        plt.tight_layout()

        # --------------------------------------------------------------
        # Safe filename
        # --------------------------------------------------------------

        safe_citation = (
            citation
            .replace(' ', '_')
            .replace('(', '')
            .replace(')', '')
        )

        # --------------------------------------------------------------
        # Export
        # --------------------------------------------------------------

        plt.savefig(
            os.path.join(
                output_dir,
                f'10_start_codon_nested_pie_{safe_citation}.png'
            ),
            dpi=600,
            bbox_inches='tight'
        )

        plt.savefig(
            os.path.join(
                output_dir,
                f'10_start_codon_nested_pie_{safe_citation}.pdf'
            ),
            bbox_inches='tight'
        )

        plt.savefig(
            os.path.join(
                output_dir,
                f'10_start_codon_nested_pie_{safe_citation}.svg'
            ),
            bbox_inches='tight'
        )

        plt.close(fig)

##############################################################################
# PLOT #11
# Paper citation overlap heatmap
##############################################################################

def plot_paper_citation_overlap_heatmap(
    df,
    output_dir
):

    """
    Plot #11.

    Shows directional sequence overlap between paper citation datasets.

    Each cell represents the percentage of sequences from the reference
    datasource that are also present in the target datasource.
    """

    # ----------------------------------------------------------------------
    # Prepare data
    # ----------------------------------------------------------------------

    tmp = df[
        [
            'paper_citation',
            'aa_orf_sequence'
        ]
    ].copy()

    tmp = tmp.dropna(
        subset=[
            'aa_orf_sequence'
        ]
    )

    # ----------------------------------------------------------------------
    # Sequence sets
    # ----------------------------------------------------------------------

    citation_sequences = {}

    for citation, group in tmp.groupby(
        'paper_citation'
    ):

        citation_sequences[
            citation
        ] = set(
            group[
                'aa_orf_sequence'
            ]
        )

    # ----------------------------------------------------------------------
    # Matrix
    # ----------------------------------------------------------------------

    citations = sorted(
        citation_sequences.keys()
    )

    matrix = pd.DataFrame(
        index=citations,
        columns=citations,
        dtype=float
    )

    for source in citations:

        seq_source = (
            citation_sequences[
                source
            ]
        )

        for target in citations:

            seq_target = (
                citation_sequences[
                    target
                ]
            )

            overlap = len(
                seq_source &
                seq_target
            )

            pct = (
                overlap /
                len(seq_source) *
                100
            )

            matrix.loc[
                source,
                target
            ] = pct

    # ----------------------------------------------------------------------
    # Mask diagonal
    # ----------------------------------------------------------------------

    diagonal_mask = np.eye(
        matrix.shape[0],
        dtype=bool
    )

    # ----------------------------------------------------------------------
    # Row normalization
    # ----------------------------------------------------------------------

    matrix_colors = matrix.copy()

    for row in matrix.index:

        row_values = (
            matrix.loc[row]
            .drop(row)
        )

        row_max = row_values.max()

        if row_max > 0:

            matrix_colors.loc[row] = (
                matrix.loc[row] /
                row_max *
                100
            )

        else:

            matrix_colors.loc[row] = 0

    matrix_colors = matrix_colors.mask(
        diagonal_mask
    )

    # ----------------------------------------------------------------------
    # Figure
    # ----------------------------------------------------------------------

    fig, ax = plt.subplots(
        figsize=(10, 8),
        dpi=600
    )

    sns.heatmap(
        matrix_colors,
        cmap='Blues',
        vmin=0,
        vmax=100,
        annot=False,
        square=True,
        linewidths=0.5,
        linecolor='white',
        cbar_kws={
            'label':
            '% of row dataset present in column dataset'
        },
        ax=ax,
        mask=diagonal_mask
    )

    # ----------------------------------------------------------------------
    # Formatting
    # ----------------------------------------------------------------------

    ax.set_title('')

    ax.set_xlabel(
        'Target datasource'
    )

    ax.set_ylabel(
        'Reference datasource'
    )

    plt.tight_layout()

    # ----------------------------------------------------------------------
    # Export
    # ----------------------------------------------------------------------

    plt.savefig(
        os.path.join(
            output_dir,
            '11_paper_citation_overlap_heatmap.png'
        ),
        dpi=600,
        bbox_inches='tight'
    )

    plt.savefig(
        os.path.join(
            output_dir,
            '11_paper_citation_overlap_heatmap.pdf'
        ),
        bbox_inches='tight'
    )

    plt.savefig(
        os.path.join(
            output_dir,
            '11_paper_citation_overlap_heatmap.svg'
        ),
        bbox_inches='tight'
    )

    plt.close(fig)


##############################################################################
# PLOT #12
# Amino acid distribution by datasource
##############################################################################

def plot_amino_acid_distribution(
    df,
    output_dir,
    paper_citation_colors
):

    """
    Plot #12.

    Shows stacked amino acid counts by paper citation.
    """

    # ----------------------------------------------------------------------
    # Prepare data
    # ----------------------------------------------------------------------

    tmp = df[
        [
            'paper_citation',
            'aa_orf_sequence'
        ]
    ].copy()

    tmp = tmp.dropna(
        subset=[
            'aa_orf_sequence'
        ]
    )

    # ----------------------------------------------------------------------
    # Count amino acids
    # ----------------------------------------------------------------------

    from collections import Counter

    records = []

    for citation, sequence in zip(
        tmp['paper_citation'],
        tmp['aa_orf_sequence']
    ):

        counts = Counter(
            sequence
        )

        records.extend(
            (
                citation,
                amino_acid,
                count
            )
            for amino_acid, count
            in counts.items()
        )

    aggregated_amino_acid_df = pd.DataFrame(
        records,
        columns=[
            'paper_citation',
            'amino_acid',
            'count'
        ]
    )

    aggregated_amino_acid_df = (
        aggregated_amino_acid_df
        .groupby(
            [
                'paper_citation',
                'amino_acid'
            ],
            observed=True
        )['count']
        .sum()
        .reset_index()
    )

    # ----------------------------------------------------------------------
    # Datasource order
    # ----------------------------------------------------------------------

    citation_order = (
        df['paper_citation']
        .astype(str)
        .value_counts()
        .index
        .tolist()
    )

    # ----------------------------------------------------------------------
    # Pivot
    # ----------------------------------------------------------------------

    pivot_df = (
        aggregated_amino_acid_df
        .assign(
            paper_citation=lambda x:
                x['paper_citation'].astype(str)
        )
        .pivot(
            index='amino_acid',
            columns='paper_citation',
            values='count'
        )
        .fillna(0)
    )

    # Keep only available citations, preserving abundance order
    available_citations = [
        citation
        for citation in citation_order
        if citation in pivot_df.columns
    ]

    pivot_df = pivot_df[
        available_citations
    ]

    # ----------------------------------------------------------------------
    # Colors
    # ----------------------------------------------------------------------

    colors = [
        paper_citation_colors.get(
            citation,
            '#808080'
        )
        for citation in available_citations
    ]

    # ----------------------------------------------------------------------
    # Figure
    # ----------------------------------------------------------------------

    sns.set_theme(
        style='white',
        context='paper',
        font_scale=1.5
    )

    fig, ax = plt.subplots(
        figsize=(14, 8),
        dpi=600
    )

    bottom = np.zeros(
        len(pivot_df)
    )

    # ----------------------------------------------------------------------
    # Stacked bars
    # ----------------------------------------------------------------------

    for citation, color in zip(
        available_citations,
        colors
    ):

        values = (
            pivot_df[citation]
            .values
        )

        ax.bar(
            pivot_df.index,
            values,
            bottom=bottom,
            color=color,
            width=0.8,
            edgecolor='white',
            linewidth=0.3
        )

        bottom += values

    # ----------------------------------------------------------------------
    # Total counts
    # ----------------------------------------------------------------------

    for i, total_height in enumerate(
        bottom
    ):

        if total_height > 0:

            ax.text(
                i,
                total_height * 1.02,
                f'{int(total_height):,}',
                ha='center',
                va='bottom',
                color='black',
                fontsize=8
            )

    # ----------------------------------------------------------------------
    # Formatting
    # ----------------------------------------------------------------------

    ax.set_title('')

    ax.set_xlabel(
        'Amino Acid'
    )

    ax.set_ylabel(
        'Count'
    )

    ax.tick_params(
        axis='x',
        rotation=0
    )

    sns.despine()

    plt.tight_layout()

    # ----------------------------------------------------------------------
    # Export
    # ----------------------------------------------------------------------

    plt.savefig(
        os.path.join(
            output_dir,
            '12_amino_acid_distribution_stacked.png'
        ),
        dpi=600,
        bbox_inches='tight'
    )

    plt.savefig(
        os.path.join(
            output_dir,
            '12_amino_acid_distribution_stacked.pdf'
        ),
        bbox_inches='tight'
    )

    plt.savefig(
        os.path.join(
            output_dir,
            '12_amino_acid_distribution_stacked.svg'
        ),
        bbox_inches='tight'
    )

    plt.close(fig)

##############################################################################
# ALLUVIAL — AUXILIARY FUNCTION
##############################################################################

def draw_flow(
    ax,
    x0,
    x1,
    y0_low,
    y0_high,
    y1_low,
    y1_high,
    color,
    alpha=0.65
):

    verts = [
        (x0, y0_low),

        (
            (x0 + x1) / 2,
            y0_low
        ),

        (
            (x0 + x1) / 2,
            y1_low
        ),

        (x1, y1_low),

        (x1, y1_high),

        (
            (x0 + x1) / 2,
            y1_high
        ),

        (
            (x0 + x1) / 2,
            y0_high
        ),

        (x0, y0_high),

        (x0, y0_low)
    ]

    codes = [
        Path.MOVETO,

        Path.CURVE4,
        Path.CURVE4,
        Path.CURVE4,

        Path.LINETO,

        Path.CURVE4,
        Path.CURVE4,
        Path.CURVE4,

        Path.CLOSEPOLY
    ]

    patch = PathPatch(
        Path(
            verts,
            codes
        ),
        facecolor=color,
        edgecolor='none',
        alpha=alpha,
        zorder=1
    )

    ax.add_patch(
        patch
    )

##############################################################################
# PLOT #13
# Alluvial — excluding top 4 paper citations
##############################################################################

def plot_alluvial_top4_excluded(
    df,
    output_dir,
    paper_citation_colors,
    min_orf_count=500
):

    """
    Plot #13.

    Alluvial plot showing:

        paper_citation
            ↓
        orf_type
            ↓
        anotation_score

    The four most abundant paper citations are excluded.
    Rare ORF types are grouped into 'Other'.
    """

    tmp = df.copy()

    # ----------------------------------------------------------------------
    # Group rare ORF types
    # ----------------------------------------------------------------------

    tmp['orf_type'] = (
        tmp['orf_type']
        .astype(str)
    )

    counts = (
        tmp['orf_type']
        .value_counts()
    )

    rare_orfs = counts[
        counts < min_orf_count
    ].index

    tmp.loc[
        tmp['orf_type'].isin(
            rare_orfs
        ),
        'orf_type'
    ] = 'Other'

    # ----------------------------------------------------------------------
    # Columns
    # ----------------------------------------------------------------------

    cols = [
        'paper_citation',
        'orf_type',
        'anotation_score'
    ]

    x_pos = [
        0,
        1,
        2
    ]

    levels = {}
    heights = {}

    # ----------------------------------------------------------------------
    # Calculate category heights
    # ----------------------------------------------------------------------

    for col in cols:

        counts = (
            tmp[col]
            .astype(str)
            .value_counts()
            .sort_values(
                ascending=False
            )
        )

        levels[col] = (
            counts
            .index
            .tolist()
        )

        start = 0

        heights[col] = {}

        for cat, n in counts.items():

            heights[col][cat] = (
                start,
                start + n
            )

            start += n

    # ----------------------------------------------------------------------
    # Figure
    # ----------------------------------------------------------------------

    fig, ax = plt.subplots(
        figsize=(18, 8),
        dpi=600
    )

    # ----------------------------------------------------------------------
    # Category bars
    # ----------------------------------------------------------------------

    for x, col in zip(
        x_pos,
        cols
    ):

        for cat in levels[col]:

            y0, y1 = heights[
                col
            ][cat]

            if col == 'paper_citation':

                color = (
                    paper_citation_colors
                    .get(
                        str(cat),
                        'lightgray'
                    )
                )

            else:

                color = 'lightgray'

            rect = Rectangle(
                (
                    x - 0.05,
                    y0
                ),
                0.10,
                y1 - y0,
                facecolor=color,
                edgecolor='black',
                linewidth=0.5,
                zorder=2
            )

            ax.add_patch(
                rect
            )

            # ----------------------------------------------------------
            # Labels
            # ----------------------------------------------------------

            if col == 'paper_citation':

                ax.text(
                    x - 0.07,
                    (y0 + y1) / 2,
                    str(cat),
                    fontsize=8,
                    ha='right',
                    va='center'
                )

            elif col == 'anotation_score':

                ax.text(
                    x + 0.07,
                    (y0 + y1) / 2,
                    str(cat),
                    fontsize=8,
                    ha='left',
                    va='center'
                )

            else:

                ax.text(
                    x,
                    (y0 + y1) / 2,
                    str(cat),
                    fontsize=8,
                    ha='center',
                    va='center'
                )

    # ----------------------------------------------------------------------
    # Flow 1
    # paper_citation -> orf_type
    # ----------------------------------------------------------------------

    flow1 = (
        tmp
        .assign(
            paper_citation=lambda x:
                x['paper_citation'].astype(str),
            orf_type=lambda x:
                x['orf_type'].astype(str)
        )
        .groupby(
            [
                'paper_citation',
                'orf_type'
            ]
        )
        .size()
        .reset_index(
            name='n'
        )
    )

    left_offset = {
        k: v[0]
        for k, v in
        heights['paper_citation'].items()
    }

    right_offset = {
        k: v[0]
        for k, v in
        heights['orf_type'].items()
    }

    for _, row in flow1.iterrows():

        paper = row[
            'paper_citation'
        ]

        orf = row[
            'orf_type'
        ]

        n = row[
            'n'
        ]

        yl0 = left_offset[
            paper
        ]

        yl1 = yl0 + n

        yr0 = right_offset[
            orf
        ]

        yr1 = yr0 + n

        draw_flow(
            ax,
            0,
            1,
            yl0,
            yl1,
            yr0,
            yr1,
            color=paper_citation_colors.get(
                paper,
                'gray'
            ),
            alpha=0.70
        )

        left_offset[
            paper
        ] += n

        right_offset[
            orf
        ] += n

    # ----------------------------------------------------------------------
    # Flow 2
    # orf_type -> anotation_score
    # ----------------------------------------------------------------------

    flow2 = (
        tmp
        .assign(
            paper_citation=lambda x:
                x['paper_citation'].astype(str),
            orf_type=lambda x:
                x['orf_type'].astype(str),
            anotation_score=lambda x:
                x['anotation_score'].astype(str)
        )
        .groupby(
            [
                'paper_citation',
                'orf_type',
                'anotation_score'
            ]
        )
        .size()
        .reset_index(
            name='n'
        )
    )

    orf_offset = {
        k: v[0]
        for k, v in
        heights['orf_type'].items()
    }

    score_offset = {
        k: v[0]
        for k, v in
        heights['anotation_score'].items()
    }

    for _, row in flow2.iterrows():

        paper = row[
            'paper_citation'
        ]

        orf = row[
            'orf_type'
        ]

        score = row[
            'anotation_score'
        ]

        n = row[
            'n'
        ]

        yl0 = orf_offset[
            orf
        ]

        yl1 = yl0 + n

        yr0 = score_offset[
            score
        ]

        yr1 = yr0 + n

        draw_flow(
            ax,
            1,
            2,
            yl0,
            yl1,
            yr0,
            yr1,
            color=paper_citation_colors.get(
                paper,
                'gray'
            ),
            alpha=0.70
        )

        orf_offset[
            orf
        ] += n

        score_offset[
            score
        ] += n

    # ----------------------------------------------------------------------
    # Layout
    # ----------------------------------------------------------------------

    ax.set_xlim(
        -0.3,
        2.3
    )

    ax.set_ylim(
        0,
        len(tmp)
    )

    ax.set_xticks(
        x_pos
    )

    ax.set_xticklabels(
        [
            'paper_citation',
            'orf_type',
            'anotation_score'
        ],
        fontsize=12
    )

    ax.set_yticks([])

    for spine in ax.spines.values():
        spine.set_visible(False)

    plt.tight_layout()

    # ----------------------------------------------------------------------
    # Export
    # ----------------------------------------------------------------------

    plt.savefig(
        os.path.join(
            output_dir,
            '13_alluvial_top4_excluded.png'
        ),
        dpi=600,
        bbox_inches='tight'
    )

    plt.savefig(
        os.path.join(
            output_dir,
            '13_alluvial_top4_excluded.pdf'
        ),
        bbox_inches='tight'
    )

    plt.savefig(
        os.path.join(
            output_dir,
            '13_alluvial_top4_excluded.svg'
        ),
        bbox_inches='tight'
    )

    plt.close(fig)

##############################################################################
# PLOT #14
# Alluvial — excluding tail 5 paper citations
##############################################################################

def plot_alluvial_tail5_excluded(
    df,
    output_dir,
    paper_citation_colors,
    min_orf_count=20000
):

    """
    Plot #14.

    Alluvial plot showing:

        paper_citation
            ↓
        orf_type
            ↓
        anotation_score

    The five paper citations selected by .tail(5) are excluded.
    Rare ORF types are grouped into 'Other'.
    """

    tmp = df.copy()

    # ----------------------------------------------------------------------
    # Group rare ORF types
    # ----------------------------------------------------------------------

    tmp['orf_type'] = (
        tmp['orf_type']
        .astype(str)
    )

    counts = (
        tmp['orf_type']
        .value_counts()
    )

    rare_orfs = counts[
        counts < min_orf_count
    ].index

    tmp.loc[
        tmp['orf_type'].isin(
            rare_orfs
        ),
        'orf_type'
    ] = 'Other'

    # ----------------------------------------------------------------------
    # Exclude five citations using tail(5)
    # ----------------------------------------------------------------------

    excluded_citations = (
        tmp['paper_citation']
        .value_counts()
        .tail(5)
        .index
    )

    tmp = tmp[
        ~tmp['paper_citation'].isin(
            excluded_citations
        )
    ].copy()

    # ----------------------------------------------------------------------
    # Columns
    # ----------------------------------------------------------------------

    cols = [
        'paper_citation',
        'orf_type',
        'anotation_score'
    ]

    x_pos = [
        0,
        1,
        2
    ]

    levels = {}
    heights = {}

    # ----------------------------------------------------------------------
    # Heights
    # ----------------------------------------------------------------------

    for col in cols:

        counts = (
            tmp[col]
            .astype(str)
            .value_counts()
            .sort_values(
                ascending=False
            )
        )

        levels[col] = (
            counts
            .index
            .tolist()
        )

        start = 0

        heights[col] = {}

        for cat, n in counts.items():

            heights[col][cat] = (
                start,
                start + n
            )

            start += n

    # ----------------------------------------------------------------------
    # Figure
    # ----------------------------------------------------------------------

    fig, ax = plt.subplots(
        figsize=(18, 8),
        dpi=600
    )

    # ----------------------------------------------------------------------
    # Category bars
    # ----------------------------------------------------------------------

    for x, col in zip(
        x_pos,
        cols
    ):

        for cat in levels[col]:

            y0, y1 = heights[
                col
            ][cat]

            if col == 'paper_citation':

                color = (
                    paper_citation_colors
                    .get(
                        str(cat),
                        'lightgray'
                    )
                )

            else:

                color = 'lightgray'

            rect = Rectangle(
                (
                    x - 0.05,
                    y0
                ),
                0.10,
                y1 - y0,
                facecolor=color,
                edgecolor='black',
                linewidth=0.5,
                zorder=2
            )

            ax.add_patch(
                rect
            )

            if col == 'paper_citation':

                ax.text(
                    x - 0.07,
                    (y0 + y1) / 2,
                    str(cat),
                    fontsize=8,
                    ha='right',
                    va='center'
                )

            elif col == 'anotation_score':

                ax.text(
                    x + 0.07,
                    (y0 + y1) / 2,
                    str(cat),
                    fontsize=8,
                    ha='left',
                    va='center'
                )

            else:

                ax.text(
                    x,
                    (y0 + y1) / 2,
                    str(cat),
                    fontsize=8,
                    ha='center',
                    va='center'
                )

    # ----------------------------------------------------------------------
    # Flow 1
    # ----------------------------------------------------------------------

    flow1 = (
        tmp
        .assign(
            paper_citation=lambda x:
                x['paper_citation'].astype(str),
            orf_type=lambda x:
                x['orf_type'].astype(str)
        )
        .groupby(
            [
                'paper_citation',
                'orf_type'
            ]
        )
        .size()
        .reset_index(
            name='n'
        )
    )

    left_offset = {
        k: v[0]
        for k, v in
        heights['paper_citation'].items()
    }

    right_offset = {
        k: v[0]
        for k, v in
        heights['orf_type'].items()
    }

    for _, row in flow1.iterrows():

        paper = row[
            'paper_citation'
        ]

        orf = row[
            'orf_type'
        ]

        n = row[
            'n'
        ]

        yl0 = left_offset[
            paper
        ]

        yl1 = yl0 + n

        yr0 = right_offset[
            orf
        ]

        yr1 = yr0 + n

        draw_flow(
            ax,
            0,
            1,
            yl0,
            yl1,
            yr0,
            yr1,
            color=paper_citation_colors.get(
                paper,
                'gray'
            ),
            alpha=0.70
        )

        left_offset[
            paper
        ] += n

        right_offset[
            orf
        ] += n

    # ----------------------------------------------------------------------
    # Flow 2
    # ----------------------------------------------------------------------

    flow2 = (
        tmp
        .assign(
            paper_citation=lambda x:
                x['paper_citation'].astype(str),
            orf_type=lambda x:
                x['orf_type'].astype(str),
            anotation_score=lambda x:
                x['anotation_score'].astype(str)
        )
        .groupby(
            [
                'paper_citation',
                'orf_type',
                'anotation_score'
            ]
        )
        .size()
        .reset_index(
            name='n'
        )
    )

    orf_offset = {
        k: v[0]
        for k, v in
        heights['orf_type'].items()
    }

    score_offset = {
        k: v[0]
        for k, v in
        heights['anotation_score'].items()
    }

    for _, row in flow2.iterrows():

        paper = row[
            'paper_citation'
        ]

        orf = row[
            'orf_type'
        ]

        score = row[
            'anotation_score'
        ]

        n = row[
            'n'
        ]

        yl0 = orf_offset[
            orf
        ]

        yl1 = yl0 + n

        yr0 = score_offset[
            score
        ]

        yr1 = yr0 + n

        draw_flow(
            ax,
            1,
            2,
            yl0,
            yl1,
            yr0,
            yr1,
            color=paper_citation_colors.get(
                paper,
                'gray'
            ),
            alpha=0.70
        )

        orf_offset[
            orf
        ] += n

        score_offset[
            score
        ] += n

    # ----------------------------------------------------------------------
    # Layout
    # ----------------------------------------------------------------------

    ax.set_xlim(
        -0.3,
        2.3
    )

    ax.set_ylim(
        0,
        len(tmp)
    )

    ax.set_xticks(
        x_pos
    )

    ax.set_xticklabels(
        [
            'paper_citation',
            'orf_type',
            'anotation_score'
        ],
        fontsize=12
    )

    ax.set_yticks([])

    for spine in ax.spines.values():
        spine.set_visible(False)

    plt.tight_layout()

    # ----------------------------------------------------------------------
    # Export
    # ----------------------------------------------------------------------

    plt.savefig(
        os.path.join(
            output_dir,
            '14_alluvial_tail5_excluded.png'
        ),
        dpi=600,
        bbox_inches='tight'
    )

    plt.savefig(
        os.path.join(
            output_dir,
            '14_alluvial_tail5_excluded.pdf'
        ),
        bbox_inches='tight'
    )

    plt.savefig(
        os.path.join(
            output_dir,
            '14_alluvial_tail5_excluded.svg'
        ),
        bbox_inches='tight'
    )

    plt.close(fig)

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

    # ----------------------------------------------------------------------
    # Data
    # ----------------------------------------------------------------------

    df = load_experiment_data(
        input_path
    )

    # ----------------------------------------------------------------------
    # Shared color definition
    # ----------------------------------------------------------------------

    paper_citation_colors = (
        get_paper_citation_colors(df)
    )

    print("Plot 1")
    # ----------------------------------------------------------------------
    # PLOT #1
    # ----------------------------------------------------------------------

    plot_peptide_by_datasource(
        df=df,
        output_dir=output_dir,
        paper_citation_colors=paper_citation_colors,
        top_n=3
    )

    print("Plot 2")
    # ----------------------------------------------------------------------
    # PLOT #2
    # ----------------------------------------------------------------------

    plot_paper_citation_colors(
        df=df,
        output_dir=output_dir,
        paper_citation_colors=paper_citation_colors
    )

    print(
        'All metadata plots generated successfully.'
    )

    print("Plot 3")
    ##############################################################################
    # PLOT #3
    ##############################################################################

    plot_detailed_peptide_by_datasource(
        df=df,
        output_dir=output_dir,
        paper_citation_colors=paper_citation_colors,
        top_n=3
    )

    print("Plot 4")
    ##############################################################################
    # PLOT #4
    ##############################################################################

    plot_peptide_by_datasource_by_orf_type(
        df=df,
        output_dir=output_dir,
        paper_citation_colors=paper_citation_colors
    )

    print("Plot 5")
    ##############################################################################
    # PLOT #5
    ##############################################################################

    plot_peptide_by_datasource_by_annotation_score(
        df=df,
        output_dir=output_dir,
        paper_citation_colors=paper_citation_colors
    )

    ''' 
    print("Plot 6")
    ##############################################################################
    # PLOT #6
    ##############################################################################

    plot_violin_size_by_datasource(
            df=df,
            output_dir=output_dir
        )
    '''
    print("Plot 7")
    ##############################################################################
    # PLOT #7
    ##############################################################################

    plot_aa_orf_length_histogram(
        df=df,
        output_dir=output_dir,
        paper_citation_colors=paper_citation_colors
    )

    print("Plot 8")
    ##############################################################################
    # PLOT #8
    ##############################################################################

    plot_start_codon_nested_pie(
        df=df,
        output_dir=output_dir,
        paper_citation_colors=paper_citation_colors
    )

    print("Plot 9")
    ##############################################################################
    # PLOT #9
    ##############################################################################

    plot_start_codon_nested_pie_chothani(
        df=df,
        output_dir=output_dir,
        paper_citation_colors=paper_citation_colors
    )

    print("Plot 10")
    ##############################################################################
    # PLOT #10
    ##############################################################################

    plot_start_codon_nested_pie_by_datasource(
        df=df,
        output_dir=output_dir,
        paper_citation_colors=paper_citation_colors
    )

    print("Plot 11")
    ##############################################################################
    # PLOT #11
    ##############################################################################

    plot_paper_citation_overlap_heatmap(
        df=df,
        output_dir=output_dir
    )

    print("Plot 12")
    ##############################################################################
    # PLOT #12
    ##############################################################################

    plot_amino_acid_distribution(
        df=df,
        output_dir=output_dir,
        paper_citation_colors=paper_citation_colors
    )

    print("Plot 13")
    ##############################################################################
    # PLOT #13
    ##############################################################################

    plot_alluvial_top4_excluded(
        df=df,
        output_dir=output_dir,
        paper_citation_colors=paper_citation_colors,
        min_orf_count=500
    )

    print("Plot 14")
    ##############################################################################
    # PLOT #14
    ##############################################################################

    plot_alluvial_tail5_excluded(
        df=df,
        output_dir=output_dir,
        paper_citation_colors=paper_citation_colors,
        min_orf_count=20000
    )


if __name__ == '__main__':
    main()