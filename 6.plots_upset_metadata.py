import matplotlib
import matplotlib.pyplot as plt
import matplotlib.gridspec as gridspec
import pandas as pd
import numpy as np
from itertools import combinations
from matplotlib.ticker import FuncFormatter
import json
import argparse
import os

from pathlib import Path
import matplotlib
import matplotlib.font_manager as fm

BASE_DIR = Path(__file__).resolve().parent
FONT_DIR = BASE_DIR / "fonts"
for font_path in FONT_DIR.glob("*.ttf"):
    fm.fontManager.addfont(str(font_path))

##############################################################################
# CONFIG
##############################################################################

def load_config(json_file):
    with open(json_file, 'r', encoding='utf-8') as f:
        return json.load(f)


def resolve_paths(experiment_name):
    base_dir = os.path.abspath(os.path.dirname(__file__))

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

    os.makedirs(output_dir, exist_ok=True)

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
    df = pd.read_csv(input_path, sep=',', dtype=dtypes, low_memory=False)
    df['paper_citation'] = df['paper_citation'].cat.rename_categories(
        lambda x: x.replace('_', ' ')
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

def plot_upset(df, output_dir):
    """Generates and saves a custom UpSet plot."""
    matplotlib.rcParams.update({
        'font.family': 'Arial',
        'font.size': 5,
        'axes.titlesize': 5,
        'axes.labelsize': 5,
        'xtick.labelsize': 5,
        'ytick.labelsize': 5,
        'legend.fontsize': 5,
        'legend.title_fontsize': 5,
        'pdf.fonttype': 42,
        'ps.fonttype': 42,
        'svg.fonttype': 'none',
    })

    # ---------------------------------------------------------------------
    # 0) Input: upset_matrix and df with aa_orf_sequence + paper_citation
    # ---------------------------------------------------------------------

    # 1. Create a new DataFrame called upset_df_prep by selecting the 'aa_orf_sequence' and 'evidence' columns
    upset_df_prep = df[['aa_orf_sequence', 'evidence','orf_name','tissue_or_cell','paper_citation','orf_type','orf_subtype']].copy()

    # 4. Split the 'evidence' column by the semicolon (`;`) delimiter and use `.explode()`
    #    to create new rows for each individual evidence type.
    df_exploded_evidence = upset_df_prep.assign(evidence=upset_df_prep['evidence'].str.split(';')).explode('evidence')

    # 5. Remove any leading or trailing whitespace from the 'evidence' column in df_exploded_evidence.
    df_exploded_evidence['evidence'] = df_exploded_evidence['evidence'].str.strip()

    # Count how many values will be replaced
    n_vazio = (df_exploded_evidence['evidence'] == 'vazio').sum()
    n_nan_str = (df_exploded_evidence['evidence'].astype(str) == 'nan').sum()
    n_nan_real = df_exploded_evidence['evidence'].isna().sum()

    print(f"'vazio' -> {n_vazio}")
    print(f"'nan' (string) -> {n_nan_str}")
    print(f"Actual NaN -> {n_nan_real}")

    # Perform the replacement
    df_exploded_evidence['evidence'] = (
        df_exploded_evidence['evidence']
        .replace(['vazio', 'nan', 'No Evidence'], 'Unspecified Evidence')
        .fillna('Unspecified Evidence')
    )

    total = n_vazio + n_nan_str + n_nan_real
    print(f"Total values replaced: {total}")

    # 6. Drop duplicate rows based on the 'aa_orf_sequence' and 'evidence' columns in df_exploded_evidence.
    df_exploded_evidence = df_exploded_evidence.drop_duplicates(subset=['aa_orf_sequence', 'evidence'])

    # 7. Create the binary matrix for the UpSet plot.
    #    The matrix should have unique 'aa_orf_sequence' values as the index and each unique 'evidence' type as columns.
    #    The values in the matrix should be 1 if a given `aa_orf_sequence` has that `evidence` type, and 0 otherwise.
    #    Convert the resulting DataFrame to integer type.
    upset_matrix = pd.crosstab(
        index=df_exploded_evidence['aa_orf_sequence'],
        columns=df_exploded_evidence['evidence']
    )

    # Convert counts greater than 1 to 1
    upset_matrix = (upset_matrix > 0).astype(int)

    del df_exploded_evidence
    del upset_df_prep

    # ---------------------------------------------------------------------
    # 1) GENERATE THE INTERSECTIONS (WITHOUT EMPTY PATTERNS) - NOW EXCLUSIVE (exact match)
    # ---------------------------------------------------------------------

    sets = list(upset_matrix.columns)
    set_sizes = upset_matrix.sum().to_dict()

    intersection_sizes = {}

    # For every possible pattern (row), count the exact pattern
    # (alternative: iterate over combinations and require row sum == len(combo))
    patterns = upset_matrix.apply(lambda row: "".join(row.astype(str)), axis=1)
    pattern_counts = patterns.value_counts()

    for pattern, count in pattern_counts.items():
        active_sets = frozenset([sets[i] for i, ch in enumerate(pattern) if ch == '1'])
        if count > 0:
            intersection_sizes[active_sets] = int(count)

    # ---------------------------------------------------------------------
    # 2) SORT: singletons -> multiples, always from largest to smallest
    # ---------------------------------------------------------------------

    singletons = {k: v for k, v in intersection_sizes.items() if len(k) == 1}
    multiples  = {k: v for k, v in intersection_sizes.items() if len(k) > 1}

    sorted_singletons = sorted(singletons.items(), key=lambda x: x[1], reverse=True)
    sorted_multiples  = sorted(multiples.items(), key=lambda x: x[1], reverse=True)

    sorted_intersections = sorted_singletons + sorted_multiples

    # ---------------------------------------------------------------------
    # FILTER: remove intersections with fewer than 50 occurrences
    # ---------------------------------------------------------------------
    MIN_INTERSECTION = 100

    sorted_intersections = [
        (sets_intersect, count)
        for sets_intersect, count in sorted_intersections
        if count >= MIN_INTERSECTION
    ]
    intersection_labels = [", ".join(s[0]) for s in sorted_intersections]
    intersection_values = [s[1] for s in sorted_intersections]

    # ---------------------------------------------------------------------
    # 3) COLOR MAP
    # ---------------------------------------------------------------------

    singleton_sizes = {
        list(k)[0]: v  # Extract the string from the frozenset (which contains only one element)
        for k, v in singletons.items()
    }

    # 2. Define a sorting key function:
    # If the set is in singleton_sizes, use its size; otherwise, use 0 or the total size as a fallback.
    def get_singleton_size(set_name):
        # If the set (set_name) has no singleton intersection (size 0),
        # return 0. Otherwise, return the exclusive singleton size.
        return singleton_sizes.get(set_name, 0)

    # 3. Sort the set list using this key
    # sets is ordered from the smallest exclusive singleton to the largest.
    sets = sorted(sets, key=get_singleton_size, reverse=False)
    num_sets = len(sets)

    color_map = matplotlib.colormaps.get_cmap("tab20")
    colors = color_map(np.linspace(0, 1, num_sets))
    color_dict = {set_name: colors[i] for i, set_name in enumerate(sets)}

    # ---------------------------------------------------------------------
    # 4) GRID LAYOUT
    # ---------------------------------------------------------------------

    fig_width_mm = 183
    fig = plt.figure(figsize=(fig_width_mm / 25.4, 4.1))
    gs = gridspec.GridSpec(
        3, 2,
        width_ratios=[0.3, 5],
        height_ratios=[0.5, 0.2, 0.2],
        wspace=0.25, hspace=0.06
    )

    ax_top = fig.add_subplot(gs[0, 1])
    ax_matrix = fig.add_subplot(gs[1, 1], sharex=ax_top)
    ax_percent1 = fig.add_subplot(gs[2, 1])  # NEW PERCENTAGE BAND
    ax_left = fig.add_subplot(gs[1, 0], sharey=ax_matrix)

    # Text in upper left
    '''
    ax_top.text(
        -0.12, 1.12, 'a',
        transform=ax_top.transAxes,
        fontsize=5,
        fontweight='bold',
        va='top',
        ha='right'
    )
    '''
    # ---------------------------------------------------------------------
    # 5) TOP BARS
    # ---------------------------------------------------------------------

    COLUMN_SPACING = 0.2
    COLUMN_WIDTH = 0.08
    TOP_BAR_Y_MAX_MULTIPLIER = 1.1
    x = np.arange(len(intersection_values)) * COLUMN_SPACING

    def format_count(value):
        value = float(value)
        if abs(value) >= 1_000_000:
            formatted = value / 1_000_000
            return f"{formatted:.1f}".rstrip("0").rstrip(".") + "M"
        if abs(value) >= 1_000:
            formatted = value / 1_000
            return f"{formatted:.1f}".rstrip("0").rstrip(".") + "k"
        return str(int(value))

    ax_top.bar(
        x,
        intersection_values,
        color="skyblue",
        edgecolor="black",
        linewidth=0.7,
        width=COLUMN_WIDTH
    )
    ax_top.set_yscale("log")
    ax_top.set_ylim(
        bottom=min(intersection_values) / 2,
        top=max(intersection_values) * TOP_BAR_Y_MAX_MULTIPLIER
    )

    for xi, value in zip(x, intersection_values):
        ax_top.annotate(
            f"{value:,}",
            xy=(xi, value),
            xytext=(0, 2),
            textcoords="offset points",
            ha='center',
            va='bottom',
            fontsize=5,
            fontweight='normal',
            rotation=90
        )

    ax_top.set_xlim(-COLUMN_SPACING, (len(intersection_values) - 1) * COLUMN_SPACING + COLUMN_SPACING)
    ax_top.margins(x=0.1)

    ax_top.set_xticks([])
    ax_top.set_ylabel("Count (log scale)", fontsize=5)
    ax_top.yaxis.offsetText.set_visible(False)
    ax_top.yaxis.set_major_formatter(
        FuncFormatter(lambda value, pos: format_count(value))
    )
    ax_top.tick_params(axis='both', labelsize=5)
    ax_top.set_title("Intersections of evidence categories across ncORFdb", fontsize=5)
    ax_top.spines[['right', 'top']].set_visible(False)

    # ---------------------------------------------------------------------
    # 6) INTERSECTION MATRIX
    # ---------------------------------------------------------------------

    point_style = dict(s=35, edgecolor="black", linewidth=0.7)

    for i, (intersect_sets, _) in enumerate(sorted_intersections):
        y_positions = []
        for j, s in enumerate(sets):
            if s in intersect_sets:
                ax_matrix.scatter(
                    i * COLUMN_SPACING, j,
                    color=color_dict[s],
                    zorder=10,
                    **point_style
                )
                y_positions.append(j)

        if len(y_positions) > 1:
            ax_matrix.plot(
                [i * COLUMN_SPACING, i * COLUMN_SPACING],
                [min(y_positions), max(y_positions)],
                color="black",
                linewidth=0.7,
                zorder=5
            )

    ax_matrix.set_xticks([])
    ax_matrix.set_xticklabels([])
    ax_matrix.spines[['right', 'top', 'left']].set_visible(False)
    ax_matrix.xaxis.tick_bottom()
    ax_matrix.yaxis.tick_right()
    ax_matrix.tick_params(axis='y', right=False, labelright=False)
    ax_matrix.invert_yaxis()

    # ---------------------------------------------------------------------
    # 7) SIDE BARS
    # ---------------------------------------------------------------------

    y = np.arange(len(sets))
    values = np.array([set_sizes[s] for s in sets], dtype=int)

    max_visual = fig.get_figwidth() * 200
    max_real = values.max()
    scaled_values = (values / max_real) * max_visual

    ax_left.invert_xaxis()

    ax_left.barh(
        y,
        scaled_values,
        color=colors,
        edgecolor="black",
        linewidth=0.7,
        height=0.55
    )

    for yi, real_value  in zip(y, values):
        ax_left.annotate(
            format_count(real_value),
            xy=(scaled_values[yi], yi),
            xytext=(-3, 0),
            textcoords='offset points',
            va='center',
            ha='right',
            fontsize=5,
            fontweight='normal'
        )

    ax_left.set_yticks(y)
    ax_left.set_yticklabels(sets, fontsize=5)
    ax_left.set_xticks([])
    ax_left.yaxis.tick_right()
    ax_left.tick_params(axis='both', labelsize=5)

    ax_left.set_xlabel("Dataset Size", fontsize=5)
    ax_left.invert_yaxis()
    ax_left.spines[['right', 'top', 'left']].set_visible(False)

    ### Function for displaying numeric text

    def format_number(x):
        if x == 0:
            return "0"
        if x <= 1:
            return f"{x:.2f}"
        formatted = f"{x:.1f}"
        if float(x).is_integer():
            return formatted[:-2]
        return formatted

    # ---------------------------------------------------------------------
    # 8) PERCENTAGE BAND - using EXACT intersections (same UpSet logic)
    # ---------------------------------------------------------------------

    # Auxiliary dataframe: ORF x paper
    df_aux = df[['aa_orf_sequence', 'paper_citation']].drop_duplicates()
    df_aux = df_aux[df_aux['aa_orf_sequence'].isin(upset_matrix.index)]

    pc_matrix = pd.crosstab(df_aux['aa_orf_sequence'], df_aux['paper_citation'])

    percent_by_intersection = []

    # If you used the "pattern_counts" method above, sorted_intersections is already exclusive.
    # Still, ensure the exact mask is used for safety:
    for intersect_sets, count in sorted_intersections:
        active_cols = list(intersect_sets)
        r = len(active_cols)

        # EXACT mask: contains all active columns and no additional columns (row sum == r)
        if r == 0:
            # Rare case: empty intersection (not expected); treat as empty
            selected_orfs = []
        else:
            mask = (upset_matrix[active_cols].all(axis=1)) & (upset_matrix.sum(axis=1) == r)
            selected_orfs = upset_matrix.index[mask]

        # Subset of ORFs in the ORF x paper matrix
        subset = pc_matrix.loc[pc_matrix.index.isin(selected_orfs)]

        if len(selected_orfs) == 0:
            row = pd.Series(0.0, index=pc_matrix.columns)
        else:
            # Number of intersection ORFs present in each paper
            counts = subset.sum(axis=0)

            # Percentage relative to the intersection ORFs
            row = (counts / len(selected_orfs) * 100).round(2)

        percent_by_intersection.append(row)

    percent_df = pd.DataFrame(percent_by_intersection).T.fillna(0.0)

    # --- plot the text ---
    num_papers, num_intersections = percent_df.shape
    ax_percent1.set_xlim(0, num_intersections * COLUMN_SPACING)
    ax_percent1.set_ylim(0, num_papers)

    for column in range(1, num_intersections, 2):
        ax_percent1.axvspan(
            column * COLUMN_SPACING,
            (column + 1) * COLUMN_SPACING,
            facecolor='#F2F2F2',
            edgecolor='none',
            zorder=0
        )

    ax_percent1.set_axis_off()

    ax_percent1.text(
        num_intersections * COLUMN_SPACING / 2,
        num_papers + 0.3,
        "Source contributions",
        ha='center',
        va='bottom',
        fontsize=5,
        fontweight='normal'
    )

    for i, paper in enumerate(percent_df.index):
        for j in range(num_intersections):
            value = percent_df.iloc[i, j]
            ax_percent1.text(
                j * COLUMN_SPACING + COLUMN_SPACING / 2,
                num_papers - i - 0.5,
                format_number(value),
                ha='center',
                va='center',
                fontsize=5
            )

    # Paper labels on the left
    for i, paper in enumerate(percent_df.index):
        ax_percent1.text(
            -COLUMN_SPACING / 2,
            num_papers - i - 0.5,
            paper,
            ha='right',
            va='center',
            fontsize=5,
            fontweight='normal'
        )

    # ---------------------------------------------------------------------
    # 8) PERCENTAGE BAND - using EXACT intersections (same UpSet logic)
    # ---------------------------------------------------------------------

    # Auxiliary dataframe: ORF x paper
    df_aux = df[['aa_orf_sequence', 'orf_type']].drop_duplicates()
    df_aux = df_aux[df_aux['aa_orf_sequence'].isin(upset_matrix.index)]

    pc_matrix = pd.crosstab(df_aux['aa_orf_sequence'], df_aux['orf_type'])

    percent_by_intersection = []

    # If you used the "pattern_counts" method above, sorted_intersections is already exclusive.
    # Still, ensure the exact mask is used for safety:
    for intersect_sets, count in sorted_intersections:
        active_cols = list(intersect_sets)
        r = len(active_cols)

        # EXACT mask: contains all active columns and no additional columns (row sum == r)
        if r == 0:
            # Rare case: empty intersection (not expected); treat as empty
            selected_orfs = []
        else:
            mask = (upset_matrix[active_cols].all(axis=1)) & (upset_matrix.sum(axis=1) == r)
            selected_orfs = upset_matrix.index[mask]

        # Subset of ORFs in the ORF x paper matrix
        subset = pc_matrix.loc[pc_matrix.index.isin(selected_orfs)]

        if len(selected_orfs) == 0:
            row = pd.Series(0.0, index=pc_matrix.columns)
        else:
            # Number of intersection ORFs present in each paper
            counts = subset.sum(axis=0)

            # Percentage relative to the intersection ORFs
            row = (counts / len(selected_orfs) * 100).round(2)

        percent_by_intersection.append(row)

    percent_df = pd.DataFrame(percent_by_intersection).T.fillna(0.0)

    # ---------------------------------------------------------------------
    # 8.1) COLUMN HEATMAP (instead of text)
    # ---------------------------------------------------------------------
    from matplotlib.colors import LinearSegmentedColormap

    # --- prepare the white -> blue colormap ---
    cmap = LinearSegmentedColormap.from_list("white_blue", ["#FFFFFF", "#1f77b4"])

    # --- convert to numpy ---
    data = percent_df.values.astype(float)  # shape: (n_papers, n_intersections)

    # --- normalize by column (0..1) ---
    # Add epsilon to avoid division by zero
    col_max = data.max(axis=0, keepdims=True)
    col_max_safe = col_max.copy()
    col_max_safe[col_max_safe == 0] = 1.0  # avoid division by zero while keeping zero columns as zeros
    col_norm = data / col_max_safe  # values between 0 and 1 per column


    # ---------------------------------------------------------------------
    # 9) FINALIZATION
    # ---------------------------------------------------------------------
    fig.subplots_adjust(
        left=0.07,
        right=0.97,
        top=0.90,
        bottom=0.08
    )

    source_position = ax_percent1.get_position()
    ax_percent1.set_position([
        source_position.x0,
        source_position.y0 - 0.02,
        source_position.width,
        source_position.height
    ])
    
    output_file = os.path.join(output_dir, "upset_metadata_plot.jpeg")
    plt.savefig(output_file, dpi=300, format='jpeg')
    plt.close(fig)
    print(f"✅ Plot saved to: {output_file}")


##############################################################################
# MAIN
##############################################################################

def main():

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

    config = load_config(args.input)

    experiment_name = config.get('experiment_name')

    if not experiment_name:
        raise ValueError(
            'JSON must contain experiment_name.'
        )

    input_path, output_dir = resolve_paths(
        experiment_name
    )

    if not os.path.exists(input_path):
        raise FileNotFoundError(
            f'File not found: {input_path}'
        )

    df = load_experiment_data(input_path)

    plot_upset(df, output_dir)  # Corrected function call
    print('All metadata plots generated successfully.')


if __name__ == '__main__':
    main()
