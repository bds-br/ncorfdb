import matplotlib
import matplotlib.pyplot as plt
import matplotlib.gridspec as gridspec
from matplotlib.font_manager import FontProperties
from matplotlib.patches import PathPatch, Polygon
from matplotlib.path import Path as MplPath
from matplotlib.ticker import FuncFormatter
import pandas as pd
import numpy as np
from itertools import combinations
import json
import argparse
import os
import seaborn as sns
from pathlib import Path
import matplotlib
import matplotlib.font_manager as fm
from PIL import Image

BASE_DIR = Path(__file__).resolve().parent
FONT_DIR = BASE_DIR / "fonts"
for font_path in FONT_DIR.glob("*.ttf"):
    fm.fontManager.addfont(str(font_path))

PLOT_FONT_CONFIG = {
    'font.family': 'Arial',
    'font.size': 6,
    'axes.titlesize': 7,
    'axes.labelsize': 6,
    'xtick.labelsize': 6,
    'ytick.labelsize': 6,
    'legend.fontsize': 6,
    'legend.title_fontsize': 6,
    'figure.titlesize': 7,
    'savefig.transparent': True,
    'pdf.fonttype': 42,
    'ps.fonttype': 42,
    'svg.fonttype': 'none',
}
matplotlib.rcParams.update(PLOT_FONT_CONFIG)

COMPOSITE_FIGURE_WIDTH_MM = 183
COMPOSITE_FIGURE_HEIGHT_MM = 247
COMPOSITE_GRID_HEIGHT_RATIOS = [0.6, 1.1, 1.1, 1.1, 0.9]
COMPOSITE_GRID_WSPACE = 0.02
COMPOSITE_GRID_HSPACE = 0.02
COMPOSITE_THIRD_ROW_WIDTH_RATIOS = [0.75, 1.25]
COMPOSITE_THIRD_ROW_WIDTH_FRACTIONS = [
    ratio / (
        sum(COMPOSITE_THIRD_ROW_WIDTH_RATIOS)
        + COMPOSITE_GRID_WSPACE
    )
    for ratio in COMPOSITE_THIRD_ROW_WIDTH_RATIOS
]


def metadata_panel_size(row_index, column_span, width_fraction=None):
    content_width_mm = COMPOSITE_FIGURE_WIDTH_MM * (0.985 - 0.015)
    if width_fraction is None:
        column_width_mm = content_width_mm / (
            6 + COMPOSITE_GRID_WSPACE * 5
        )
        panel_width_mm = (
            column_span * column_width_mm
            + (column_span - 1) * COMPOSITE_GRID_WSPACE * column_width_mm
        )
    else:
        panel_width_mm = content_width_mm * width_fraction

    content_height_mm = COMPOSITE_FIGURE_HEIGHT_MM * (0.99 - 0.01)
    average_row_ratio = sum(COMPOSITE_GRID_HEIGHT_RATIOS) / 5
    row_unit_mm = content_height_mm / (
        sum(COMPOSITE_GRID_HEIGHT_RATIOS)
        + COMPOSITE_GRID_HSPACE * 4 * average_row_ratio
    )
    panel_height_mm = COMPOSITE_GRID_HEIGHT_RATIOS[row_index] * row_unit_mm

    return panel_width_mm / 25.4, panel_height_mm / 25.4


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

    df = pd.read_csv(
        input_path,
        sep=',',
        dtype=dtypes,
        low_memory=False
    )

    df['paper_citation'] = df['paper_citation'].cat.rename_categories(
        lambda citation: citation.replace('_', ' ')
    )
    df['paper_citation'] = df['paper_citation'].cat.rename_categories(
        lambda citation: (
            'SmProt2 (2021)'
            if citation == 'SmProt (2021)'
            else citation
        )
    )
    df['paper_citation'] = df['paper_citation'].cat.rename_categories(
        lambda citation: (
            'LncPepAtlas (2024)'
            if citation == 'Lncpepatlas (2024)'
            else citation
        )
    )

    df['paper_citation'] = df['paper_citation'].cat.rename_categories(
        lambda citation: (
            'SPENCER (2022)'
            if citation == 'Spencer (2022)'
            else citation
        )
    )

    df['paper_citation'] = df['paper_citation'].cat.rename_categories(
        lambda citation: (
            'Chothani et al. (2026)'
            if citation == 'Chothani et al (2026)'
            else citation
        )
    )

    df['paper_citation'] = df['paper_citation'].cat.rename_categories(
        lambda citation: (
            'Hofman et al. (2024)'
            if citation == 'Hofman et al (2024)'
            else citation
        )
    )

    df['paper_citation'] = df['paper_citation'].cat.rename_categories(
        lambda citation: (
            'Kore et al. (2025)'
            if citation == 'Kore et al (2025)'
            else citation
        )
    )

    df['paper_citation'] = df['paper_citation'].cat.rename_categories(
        lambda citation: (
            'Ruiz-Orera et al. (2024)'
            if citation == 'Ruiz-Orera et al (2024)'
            else citation
        )
    )


    df['orf_type'] = df['orf_type'].cat.rename_categories(
        lambda citation: (
            'lncRNA-ORF'
            if citation == 'LncRNA-ORF'
            else citation
        )
    )

    df['orf_type'] = df['orf_type'].cat.rename_categories(
        lambda citation: (
            'pseudo-ORF'
            if citation == 'Pseudo-ORF'
            else citation
        )
    )

    return df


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


def get_paper_citation_references(paper_citation_colors):
    return {
        citation: index
        for index, citation in enumerate(
            sorted(paper_citation_colors),
            start=1
        )
    }


def add_pie_label_leaders(ax, wedges, labels, radius, linewidth):
    for wedge, label in zip(wedges, labels):
        angle = np.deg2rad((wedge.theta1 + wedge.theta2) / 2)
        ax.annotate(
            '',
            xy=label.get_position(),
            xytext=(
                radius * np.cos(angle),
                radius * np.sin(angle)
            ),
            arrowprops={
                'arrowstyle': '-',
                'color': 'black',
                'linewidth': linewidth,
                'shrinkA': 0,
                'shrinkB': 0
            },
            annotation_clip=False,
            zorder=5
        )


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
        font_scale=1.0,
        rc=PLOT_FONT_CONFIG
    )

    fig, ax = plt.subplots(
        figsize=metadata_panel_size(1, 3),
        dpi=300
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
            f'{value:,} ({pct:.2f}%)'
        )

        # --------------------------------------------------------------
        # External label
        # --------------------------------------------------------------
        if label_text == 'Others':
            others_label = f'Others\n{value:,} ({pct:.2f}%)'
        else:
            others_label = display_label

        ax.annotate(
            others_label,
            xy=(
                1.00 * x,
                1.00 * y
            ),
            xytext=(
                1.35 * x,
                1.35 * y
            ),
            ha=(
                'left'
                if x >= 0
                else 'right'
            ),
            va='center',
            fontsize=6,
            color='black',
            rotation=0,
            arrowprops=dict(
                arrowstyle='-',
                lw=0.8,
                color='black'
            )
        )

    # ----------------------------------------------------------------------
    # Formatting
    # ----------------------------------------------------------------------

    ax.set_title('')

    ax.axis('equal')
    ax.set_xlim(-1.55, 1.55)
    ax.set_ylim(-1.55, 1.55)

    plt.tight_layout()
    fig.canvas.draw()

    others_wedge = next(
        (
            wedge
            for wedge, label in zip(wedges, labels)
            if label == 'Others'
        ),
        None
    )
    others_band_geometry = None
    if others_wedge is not None:
        others_band_geometry = []
        for angle in (others_wedge.theta1, others_wedge.theta2):
            point = ax.transData.transform((
                np.cos(np.deg2rad(angle)),
                np.sin(np.deg2rad(angle))
            ))
            others_band_geometry.append((
                point[0] / fig.bbox.width,
                point[1] / fig.bbox.height
            ))

    # ----------------------------------------------------------------------
    # Save
    # ----------------------------------------------------------------------

    plt.savefig(
        os.path.join(
            output_dir,
            '01_peptide_by_datasource.png'
        ),
        dpi=300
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
    return others_band_geometry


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
    citation_references = get_paper_citation_references(
        paper_citation_colors
    )

    # ----------------------------------------------------------------------
    # A4-width citation boxes
    # ----------------------------------------------------------------------

    page_width, figure_height = metadata_panel_size(0, 6)
    margin_x = 0.01
    bottom_margin = 0.01
    content_width = page_width - 2 * margin_x
    box_padding_x = 0.08
    box_padding_y = 0.02
    horizontal_gap = 0.03
    vertical_gap = 0.03
    line_height = 0.14
    minimum_box_height = 0.18
    fig = plt.figure(
        figsize=(page_width, figure_height),
        dpi=300,
        facecolor='#f0f0f0'
    )
    ax = fig.add_axes([0, 0, 1, 1])
    ax.set_xlim(0, page_width)
    ax.set_ylim(0, figure_height)
    ax.set_axis_off()
    ax.set_facecolor('#f0f0f0')

    fig.canvas.draw()
    renderer = fig.canvas.get_renderer()
    font_properties = FontProperties(size=8)

    def text_width(text):
        return renderer.get_text_width_height_descent(
            text,
            font_properties,
            ismath=False
        )[0] / fig.dpi

    def wrap_label(label, max_width):
        lines = []
        current_line = ''

        for word in label.split():
            candidate = f'{current_line} {word}'.strip()
            if text_width(candidate) <= max_width:
                current_line = candidate
                continue

            if current_line:
                lines.append(current_line)
                current_line = ''

            chunk = ''
            for character in word:
                candidate_chunk = chunk + character
                if chunk and text_width(candidate_chunk) > max_width:
                    lines.append(chunk)
                    chunk = character
                else:
                    chunk = candidate_chunk
            current_line = chunk

        if current_line:
            lines.append(current_line)

        return lines or ['']

    entries = []
    max_line_count = 1
    items_per_row = min(3, len(sorted_citations)) if sorted_citations else 1
    box_width = (
        content_width - (items_per_row - 1) * horizontal_gap
    ) / items_per_row
    label_max_width = box_width - 2 * box_padding_x

    for citation in sorted_citations:
        count = citation_to_count.get(citation, 0)
        reference = citation_references[citation]
        label = f'{reference}. {citation} ({count:,})'
        lines = wrap_label(
            label,
            label_max_width
        )
        max_line_count = max(max_line_count, len(lines))
        entries.append(
            (
                '\n'.join(lines),
                paper_citation_colors[citation]
            )
        )

    box_height = max(
        minimum_box_height,
        max_line_count * line_height + 2 * box_padding_y
    )
    number_of_rows = (
        (len(entries) + items_per_row - 1) // items_per_row
        if entries
        else 0
    )
    rows_with_base_entries, rows_with_extra_entry = divmod(
        len(entries),
        number_of_rows
    ) if number_of_rows else (0, 0)
    row_sizes = [
        rows_with_base_entries + (row < rows_with_extra_entry)
        for row in range(number_of_rows)
    ]
    content_height = (
        number_of_rows * box_height
        + max(0, number_of_rows - 1) * vertical_gap
    )
    available_box_height = (
        figure_height
        - 2 * bottom_margin
        - max(0, number_of_rows - 1) * vertical_gap
    ) / number_of_rows if number_of_rows else 0
    if number_of_rows and available_box_height >= box_height:
        box_height = available_box_height
        first_row_y = figure_height - bottom_margin - box_height
    elif number_of_rows:
        first_row_y = (figure_height + content_height) / 2 - box_height
    else:
        first_row_y = 0

    entry_index = 0
    for row, items_in_row in enumerate(row_sizes):
        box_width = (
            content_width - (items_in_row - 1) * horizontal_gap
        ) / items_in_row
        y = first_row_y - row * (box_height + vertical_gap)

        for column in range(items_in_row):
            label, color = entries[entry_index]
            entry_index += 1
            x = margin_x + column * (box_width + horizontal_gap)

            ax.add_patch(
                plt.Rectangle(
                    (x, y),
                    box_width,
                    box_height,
                    facecolor=color,
                    edgecolor='black',
                    linewidth=0.35
                )
            )

            red, green, blue = matplotlib.colors.to_rgb(color)
            text_color = (
                'black'
                if 0.2126 * red + 0.7152 * green + 0.0722 * blue > 0.55
                else 'white'
            )
            ax.text(
                x + box_width / 2,
                y + box_height / 2,
                label,
                ha='center',
                va='center',
                fontsize=8,
                color=text_color
            )

    # ----------------------------------------------------------------------
    # Save
    # ----------------------------------------------------------------------

    fig.savefig(
        os.path.join(
            output_dir,
            '02_paper_citation_colors.png'
        ),
        dpi=300,
        transparent=False,
        facecolor='#f0f0f0'
    )

    fig.savefig(
        os.path.join(
            output_dir,
            '02_paper_citation_colors.pdf'
        ),
        transparent=False,
        facecolor='#f0f0f0'
    )

    fig.savefig(
        os.path.join(
            output_dir,
            '02_paper_citation_colors.svg'
        ),
        transparent=False,
        facecolor='#f0f0f0'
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
        font_scale=1.0,
        rc=PLOT_FONT_CONFIG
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
        figsize=metadata_panel_size(1, 3),
        dpi=300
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
            f'{value:,} ({pct:.2f}%)'
        )

        display_label_2 = (
            f'{label_text}\n'
            f'{value:,} ({pct:.2f}%)'
        )

        # --------------------------------------------------------------
        # >= 2% → internal label
        # --------------------------------------------------------------

        if pct >= 100:

            ax.text(
                0.6 * x,
                0.6 * y,
                display_label,
                ha='center',
                va='center',
                fontsize=6,
                fontweight='normal',
                color='white',
                rotation=0,
                rotation_mode='anchor'
            )

        # --------------------------------------------------------------
        # < 2% → external label
        # --------------------------------------------------------------

        else:

            ax.annotate(
                display_label_2,
                xy=(
                    1.00 * x,
                    1.00 * y
                ),
                xytext=(
                    1.35 * x,
                    1.35 * y
                ),
                ha=(
                    'left'
                    if x > 0
                    else 'right'
                ),
                va='center',
                fontsize=6,
                rotation=0,
                arrowprops=dict(
                    arrowstyle='-',
                    color='black',
                    lw=1.2,
                    shrinkA=0,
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
        dpi=300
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
        font_scale=1.0,
        rc=PLOT_FONT_CONFIG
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
        figsize=metadata_panel_size(
            2,
            3,
            width_fraction=COMPOSITE_THIRD_ROW_WIDTH_FRACTIONS[1]
        ),
        dpi=300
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
        linewidth=1,
        marker='o',
        markersize=3.5,
        markerfacecolor='white',
        markeredgewidth=0.5,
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
            fontsize=6,
            fontweight='normal'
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
                    (
                        f'{int(count) // 1_000:,}k'
                        if count >= 1_000_000
                        else f'{int(count):,}'
                    ),
                    ha='center',
                    va='center',
                    fontsize=5,
                    color='white',
                    fontweight='normal'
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
        dpi=300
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
        font_scale=1.0,
        rc=PLOT_FONT_CONFIG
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
        figsize=metadata_panel_size(
            2,
            3,
            width_fraction=COMPOSITE_THIRD_ROW_WIDTH_FRACTIONS[0]
        ),
        dpi=300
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
        linewidth=1,
        marker='o',
        markersize=3.5,
        markerfacecolor='white',
        markeredgewidth=0.5,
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
            fontsize=6,
            fontweight='normal'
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
                    fontsize=5,
                    color='white',
                    fontweight='normal'
                )

            cumulative += pct

    # ----------------------------------------------------------------------
    # Formatting
    # ----------------------------------------------------------------------

    ax.set_title('')

    ax.set_xlabel(
        'Annotation Score',
        labelpad=5
    )

    ax.set_ylabel(
        'Relative Abundance (%)'
    )

    ax.set_ylim(
        0,
        110
    )

    x_tick_labels = [
        tick_label.get_text().replace(
            'Translational Evidence',
            'Translational\nEvidence'
        )
        for tick_label in ax.get_xticklabels()
    ]
    ax.set_xticks(
        ax.get_xticks(),
        labels=x_tick_labels,
        rotation=45,
        ha='right'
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
        dpi=300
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
            'paper_citation': 'Data source',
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
        font_scale=1.0,
        rc=PLOT_FONT_CONFIG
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
        figsize=metadata_panel_size(3, 3),
        dpi=300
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
        fontsize=6,
        fontweight='normal'
    )

    # ----------------------------------------------------------------------
    # Formatting
    # ----------------------------------------------------------------------

    visible_lengths = tmp.loc[
        tmp['aa_orf_length'] <= 300,
        'aa_orf_length'
    ]
    if visible_lengths.empty:
        x_axis_max = 50
    else:
        x_axis_max = min(
            300,
            max(
                50,
                int(np.ceil(visible_lengths.max() / 10) * 10)
            )
        )

    ax.set_xlim(0, x_axis_max)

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
            x_axis_max + 1,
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
        dpi=300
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
            f'{codon} ({pct:.1f}%)'
        )

    # ----------------------------------------------------------------------
    # Figure
    # ----------------------------------------------------------------------

    fig, ax = plt.subplots(
        figsize=metadata_panel_size(4, 2),
        dpi=300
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

    inner_wedges, inner_texts = ax.pie(
        inner.values,
        radius=1.17,
        labels=inner_labels,
        labeldistance=1.55,
        colors=inner_colors,
        textprops=dict(
            fontsize=6,
            fontweight='normal',
            color='black'
        ),
        wedgeprops=dict(
            width=0.75,
            edgecolor='black',
            linewidth=1
        )
    )
    add_pie_label_leaders(
        ax,
        inner_wedges,
        inner_texts,
        radius=1.35,
        linewidth=0.5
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
        dpi=300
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
            'Chothani et al (2026)'
        )
        &
        (
            df['primary_set']
            .astype(str)
            ==
            'yes'
        )
    ].copy()

    if tmp.empty:
        print(
            'Plot #9 skipped: no records for Chothani et al. (2026) '
            'with primary_set=yes.'
        )
        return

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
            f'{codon} ({pct:.1f}%)'
        )

    # ----------------------------------------------------------------------
    # Figure
    # ----------------------------------------------------------------------

    fig, ax = plt.subplots(
        figsize=metadata_panel_size(4, 2),
        dpi=300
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

    inner_wedges, inner_texts = ax.pie(
        inner.values,
        radius=1.17,
        labels=inner_labels,
        labeldistance=1.55,
        colors=inner_colors,
        textprops=dict(
            fontsize=6,
            fontweight='normal',
            color='black'
        ),
        wedgeprops=dict(
            width=0.75,
            edgecolor='black',
            linewidth=1
        )
    )
    add_pie_label_leaders(
        ax,
        inner_wedges,
        inner_texts,
        radius=1.35,
        linewidth=0.5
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
        dpi=300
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
                f'{codon} ({pct:.1f}%)'
            )

        # --------------------------------------------------------------
        # Figure
        # --------------------------------------------------------------

        fig, ax = plt.subplots(
            figsize=(14, 14),
            dpi=300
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

        inner_wedges, inner_texts = ax.pie(
            inner.values,
            radius=1.17,
            labels=inner_labels,
            labeldistance=1.45,
            colors=inner_colors,
            textprops=dict(
                fontsize=20,
                fontweight='normal',
                color='black'
            ),
            wedgeprops=dict(
                width=0.75,
                edgecolor='black',
                linewidth=1
            )
        )
        add_pie_label_leaders(
            ax,
            inner_wedges,
            inner_texts,
            radius=1.35,
            linewidth=0.8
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
            fontweight='normal',
            pad=40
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
            dpi=300,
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
    output_dir,
    paper_citation_colors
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
        'paper_citation',
        observed=False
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
    citation_references = get_paper_citation_references(
        paper_citation_colors
    )
    citation_reference_numbers = [
        citation_references[str(citation)]
        for citation in citations
    ]
    citation_colors = [
        paper_citation_colors[str(citation)]
        for citation in citations
    ]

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
        figsize=metadata_panel_size(4, 2),
        dpi=300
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
    tick_positions = np.arange(len(citations)) + 0.5
    ax.set_xticks(tick_positions)
    ax.set_yticks(tick_positions)
    ax.set_xticklabels([''] * len(citations))
    ax.set_yticklabels([''] * len(citations))
    ax.tick_params(
        axis='x',
        bottom=True,
        top=False,
        labelbottom=False,
        length=0
    )
    ax.tick_params(
        axis='y',
        left=True,
        right=False,
        labelleft=False,
        length=0
    )

    ax.set_xlabel(
        'Target data source',
        labelpad=14
    )

    ax.set_ylabel(
        'Reference data source',
        labelpad=14
    )

    plt.tight_layout()
    fig.canvas.draw()
    marker_size = min(
        9,
        ax.get_window_extent().width
        * 72
        / fig.dpi
        / len(citations)
        * 0.9
    )
    label_fontsize = min(5, marker_size * 0.6)
    axes_extent = ax.get_window_extent()
    marker_radius_pixels = marker_size * fig.dpi / 72 / 2 + 1
    x_marker_offset = marker_radius_pixels / axes_extent.height
    y_marker_offset = marker_radius_pixels / axes_extent.width

    for axis in (ax.xaxis, ax.yaxis):
        for tick, color, reference in zip(
            axis.get_major_ticks(),
            citation_colors,
            citation_reference_numbers
        ):
            swatch = tick.tick1line
            swatch.set_marker('s')
            swatch.set_markersize(marker_size)
            swatch.set_markerfacecolor(color)
            swatch.set_markeredgecolor('black')
            swatch.set_markeredgewidth(0.25)
            swatch.set_clip_on(False)
            if axis is ax.xaxis:
                swatch.set_transform(ax.get_xaxis_transform())
                swatch.set_data(
                    [tick.get_loc()],
                    [-x_marker_offset]
                )
            else:
                swatch.set_transform(ax.get_yaxis_transform())
                swatch.set_data(
                    [-y_marker_offset],
                    [tick.get_loc()]
                )
            marker_x, marker_y = swatch.get_transform().transform(
                swatch.get_xydata()[0]
            )
            red, green, blue = matplotlib.colors.to_rgb(color)
            text_color = (
                'black'
                if 0.2126 * red + 0.7152 * green + 0.0722 * blue > 0.55
                else 'white'
            )
            fig.text(
                marker_x / fig.bbox.width,
                marker_y / fig.bbox.height,
                str(reference),
                ha='center',
                va='center',
                fontsize=label_fontsize,
                color=text_color
            )

    # ----------------------------------------------------------------------
    # Export
    # ----------------------------------------------------------------------

    plt.savefig(
        os.path.join(
            output_dir,
            '11_paper_citation_overlap_heatmap.png'
        ),
        dpi=300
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
        font_scale=1.0,
        rc=PLOT_FONT_CONFIG
    )

    fig, ax = plt.subplots(
        figsize=metadata_panel_size(3, 3),
        dpi=300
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

    if len(bottom) and bottom.max() > 0:
        ax.set_ylim(0, bottom.max() * 1.35)

    for i, total_height in enumerate(
        bottom
    ):
        ax.text(
            i,
            total_height * 1.02,
            f'{int(total_height):,}',
            ha='center',
            va='bottom',
            color='black',
            fontsize=6,
            rotation=90
        )

    # ----------------------------------------------------------------------
    # Formatting
    # ----------------------------------------------------------------------

    ax.set_title('')

    ax.set_xlabel(
        'Amino Acid Residue'
    )

    ax.set_ylabel(
        'Count'
    )

    def format_count(value, _):
        if abs(value) >= 1_000_000:
            formatted = f'{value / 1_000_000:.1f}'
            return f'{formatted.rstrip("0").rstrip(".")}M'
        if abs(value) >= 1_000:
            formatted = f'{value / 1_000:.1f}'
            return f'{formatted.rstrip("0").rstrip(".")}K'
        return f'{value:.0f}'

    ax.yaxis.set_major_formatter(
        FuncFormatter(format_count)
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
        dpi=300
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
        MplPath.MOVETO,

        MplPath.CURVE4,
        MplPath.CURVE4,
        MplPath.CURVE4,

        MplPath.LINETO,

        MplPath.CURVE4,
        MplPath.CURVE4,
        MplPath.CURVE4,

        MplPath.CLOSEPOLY
    ]

    patch = PathPatch(
        MplPath(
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
        dpi=300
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

            rect = plt.Rectangle(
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
                    fontsize=20,
                    ha='right',
                    va='center'
                )

            elif col == 'anotation_score':

                ax.text(
                    x + 0.07,
                    (y0 + y1) / 2,
                    str(cat),
                    fontsize=20,
                    ha='left',
                    va='center'
                )

            else:

                ax.text(
                    x,
                    (y0 + y1) / 2,
                    str(cat),
                    fontsize=20,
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
        fontsize=20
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
        dpi=300,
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
        dpi=300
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

            rect = plt.Rectangle(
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
                    fontsize=20,
                    ha='right',
                    va='center'
                )

            elif col == 'anotation_score':

                ax.text(
                    x + 0.07,
                    (y0 + y1) / 2,
                    str(cat),
                    fontsize=20,
                    ha='left',
                    va='center'
                )

            else:

                ax.text(
                    x,
                    (y0 + y1) / 2,
                    str(cat),
                    fontsize=20,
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
        fontsize=20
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
        dpi=300,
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


def create_composite_figure(output_dir, others_band_geometry=None):
    figure_dpi = 300
    output_file = os.path.join(output_dir, 'figure_article.jpeg')

    fig = plt.figure(
        figsize=(
            COMPOSITE_FIGURE_WIDTH_MM / 25.4,
            COMPOSITE_FIGURE_HEIGHT_MM / 25.4
        ),
        dpi=figure_dpi,
        facecolor='white'
    )
    grid = gridspec.GridSpec(
        nrows=5,
        ncols=6,
        figure=fig,
        height_ratios=COMPOSITE_GRID_HEIGHT_RATIOS,
        hspace=COMPOSITE_GRID_HSPACE,
        wspace=COMPOSITE_GRID_WSPACE
    )
    third_row = grid[2, :].subgridspec(
        1,
        2,
        width_ratios=COMPOSITE_THIRD_ROW_WIDTH_RATIOS,
        wspace=COMPOSITE_GRID_WSPACE
    )
    fig.subplots_adjust(
        left=0.015,
        right=0.985,
        top=0.99,
        bottom=0.01
    )
    fig.canvas.draw()

    panels = [
        (grid[0, :], '02_paper_citation_colors.png', None),
        (grid[1, :3], '01_peptide_by_datasource.png', 'A'),
        (grid[1, 3:], '03_detailed_peptide_by_datasource.png', 'B'),
        (third_row[0], '05_annotation_score_relative_abundance.png', 'C'),
        (third_row[1], '04_orf_type_relative_abundance.png', 'D'),
        (grid[3, :3], '07_aa_orf_length_histogram_stacked.png', 'E'),
        (grid[3, 3:], '12_amino_acid_distribution_stacked.png', 'F'),
        (grid[4, :2], '08_start_codon_nested_pie.png', 'G'),
        (grid[4, 2:4], '09_chothani_start_codon_nested_pie.png', 'H'),
        (grid[4, 4:], '11_paper_citation_overlap_heatmap.png', 'I')
    ]

    panel_labels = []
    panel_extents = {}
    for location, filename, letter in panels:
        image_path = os.path.join(output_dir, filename)
        if not os.path.isfile(image_path):
            raise FileNotFoundError(
                f'Plot image not found: {image_path}'
            )

        ax = fig.add_subplot(location)
        with Image.open(image_path) as source:
            image = source.convert('RGBA')
            if filename == '03_detailed_peptide_by_datasource.png':
                panel_background = Image.new(
                    'RGBA',
                    image.size,
                    (159, 183, 193, round(255 * 0.35))
                )
                white_background = Image.new(
                    'RGBA',
                    image.size,
                    'white'
                )
                panel_background = Image.alpha_composite(
                    white_background,
                    panel_background
                )
                image = Image.alpha_composite(
                    panel_background,
                    image
                ).convert('RGB')
            elif filename != '01_peptide_by_datasource.png':
                white_background = Image.new(
                    'RGBA',
                    image.size,
                    'white'
                )
                image = Image.alpha_composite(
                    white_background,
                    image
                ).convert('RGB')

        panel_extent = ax.get_window_extent()
        panel_extents[filename] = panel_extent
        expected_size = tuple(round(size) for size in panel_extent.size)
        if any(
            abs(actual - expected) > 1
            for actual, expected in zip(image.size, expected_size)
        ):
            raise ValueError(
                f'{filename} is {image.size} px; expected panel size '
                f'{expected_size} px at {figure_dpi} dpi. '
                'Regenerate the panel at its configured physical size.'
            )

        fig.figimage(
            np.asarray(image),
            xo=round(panel_extent.x0),
            yo=round(panel_extent.y0),
            origin='upper',
            resize=False,
            zorder=0
        )
        ax.set_axis_off()

        if letter is not None:
            label_x, label_y = fig.transFigure.inverted().transform(
                ax.transAxes.transform((0.01, 0.98))
            )
            panel_labels.append((label_x, label_y, letter))

    if others_band_geometry is not None:
        source_extent = panel_extents['01_peptide_by_datasource.png']
        target_extent = panel_extents['03_detailed_peptide_by_datasource.png']
        figure_width, figure_height = fig.bbox.width, fig.bbox.height
        source_points = [
            (
                (
                    source_extent.x0 + x * source_extent.width
                ) / figure_width,
                (
                    source_extent.y0 + y * source_extent.height
                ) / figure_height
            )
            for x, y in others_band_geometry
        ]
        source_points.sort(key=lambda point: point[1], reverse=True)
        band_vertices = [
            source_points[0],
            (
                target_extent.x0 / figure_width,
                target_extent.y1 / figure_height
            ),
            (
                target_extent.x0 / figure_width,
                target_extent.y0 / figure_height
            ),
            source_points[1]
        ]
        fig.add_artist(
            Polygon(
                band_vertices,
                closed=True,
                transform=fig.transFigure,
                facecolor='#9fb7c1',
                edgecolor='none',
                alpha=0.35,
                zorder=-1
            )
        )

    for label_x, label_y, letter in panel_labels:
        fig.text(
            label_x,
            label_y,
            f'{letter})',
            fontsize=6,
            fontweight='normal',
            ha='left',
            va='top',
            color='black'
        )

    fig.savefig(
        output_file,
        dpi=figure_dpi,
        format='jpeg',
        facecolor='white',
        pil_kwargs={'quality': 95}
    )
    plt.close(fig)
    print(f'Combined figure saved to: {output_file}')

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

    others_band_geometry = plot_peptide_by_datasource(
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
        output_dir=output_dir,
        paper_citation_colors=paper_citation_colors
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

    create_composite_figure(
        output_dir,
        others_band_geometry=others_band_geometry
    )


if __name__ == '__main__':
    main()