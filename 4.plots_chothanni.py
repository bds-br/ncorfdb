# -*- coding: utf-8 -*-
"""Plot generator for Chothanni experiment results.

This script reads a JSON config file, loads the experiment result file
from metadata/{experiment_name}.txt, and writes plot PNGs to result/{experiment_name}/.
"""

import argparse
import json
import os

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import seaborn as sns
from matplotlib.colors import Normalize
from sklearn.metrics import recall_score
from upsetplot import from_contents, plot

TOOL_NAME_ALIASES = {
    'csORF-finder-H.sapiens-CDS': 'csORF-finder-CDS',
    'csORF-finder-H.sapiens-non-CDS': 'csORF-finder-non-CDS',
}

ORIGINAL_METRICS_ORDER = [
    'TP', 'FN', 'TN', 'FP',
    'Accuracy (%)', 'Precision (%)', 'Recall (%)', 'F1 score (%)'
]


def load_config(config_path):
    with open(config_path, 'r', encoding='utf-8') as config_file:
        return json.load(config_file)


def resolve_paths(experiment_name):
    base_dir = os.path.abspath(os.path.dirname(__file__))
    input_path = os.path.join(base_dir, 'result', experiment_name, f'{experiment_name}.txt')

    output_dir = os.path.join(base_dir, 'result', experiment_name)
    os.makedirs(output_dir, exist_ok=True)
    return input_path, output_dir


def resolve_tool_columns(experiment_name, config):
    base_dir = os.path.abspath(os.path.dirname(__file__))
    result_dir = os.path.join(base_dir, 'result', experiment_name)
    result_json_path = os.path.join(result_dir, f'{experiment_name}.json')

    if os.path.exists(result_json_path):
        with open(result_json_path, 'r', encoding='utf-8') as result_file:
            result_data = json.load(result_file)
            configured_tools = result_data.get('tools_columns') or []
            if configured_tools:
                return [TOOL_NAME_ALIASES.get(tool_name, tool_name) for tool_name in configured_tools]

    configured_tools = config.get('tools_columns') or []
    if configured_tools:
        return [TOOL_NAME_ALIASES.get(tool_name, tool_name) for tool_name in configured_tools]

    return None


def compute_metrics(y_true, y_pred):
    valid_predictions_mask = y_pred.notna()

    TP_valid = ((y_true == "Coding") & (y_pred == "Coding") & valid_predictions_mask).sum()
    FN_valid = ((y_true == "Coding") & (y_pred == "Non-coding") & valid_predictions_mask).sum()

    # FN here represents all actual 'Coding' ORFs that were not correctly predicted as 'Coding'.
    # This `FN_nan` is needed to correctly calculate the total_cases for accuracy.
    FN_nan_for_accuracy = ((y_true == "Coding") & y_pred.isna()).sum()

    TP = TP_valid
    FN = FN_valid + FN_nan_for_accuracy

    total_cases_for_accuracy = TP + FN # Total 'Coding' ORFs considered for accuracy calculation

    acc = TP / total_cases_for_accuracy if total_cases_for_accuracy > 0 else 0

    return {
        "TP_Count": TP_valid, # True Codings (actual count, useful for other things if needed)
        "Accuracy (%)": acc * 100
    }

def build_metrics_df_orf_type(df_original_orf):
    tool_cols = TOOL_COLS
    # ===========================
    # Calcular métricas para cada orf_type
    # ===========================
    records_orf_type = []

    # Get unique orf_types and filter out NaN or empty strings
    orf_types_categories = sorted(df_original_orf['orf_type'].dropna().unique().tolist())

    for orf_type in orf_types_categories:
        # Filter the DataFrame for the current orf_type and where 'coding' is 'Coding'
        # The previous plots were for 'Coding' ORFs, so keeping this consistent.
        df_split_orf = df_original_orf[(df_original_orf['orf_type'] == orf_type) & (df_original_orf.coding == 'Coding')]

        if df_split_orf.empty:
            continue # Skip if no data for this orf_type

        # Assuming 'Chothani_et_al (2026)' is the only dataset as in the previous cell
        # If there are multiple datasets, this loop structure needs to be uncommented and adapted
        # for dataset, df_sub in df_split_orf.groupby("paper_citation"):
        dataset = df_split_orf['paper_citation'].iloc[0] # Take the first one if only one dataset is expected
        df_sub = df_split_orf

        # The total number of 'Coding' ORFs in this particular subset
        total_coding_orfs_in_sub = len(df_sub)

        for tool in tool_cols:
            m = compute_metrics(df_sub["coding"], df_sub[tool])
            m["Tool"] = tool
            m["Dataset"] = dataset
            m["ORF Type"] = orf_type # Use 'ORF Type' as the split category

            # Calculate Unprocessed count for this tool and subset
            nan_count_for_tool = df_sub[tool].isna().sum()

            # Calculate Unprocessed percentage relative to total_coding_orfs_in_sub
            unprocessed_percentage = (nan_count_for_tool / total_coding_orfs_in_sub) * 100 if total_coding_orfs_in_sub > 0 else 0

            m["Unprocessed (%)"] = unprocessed_percentage
            records_orf_type.append(m)

    return pd.DataFrame(records_orf_type)

def plot_performance_matrix_orf_type(metrics_df_orf_type, output_path):
    plt.close('all')
    # Original order for the existing metrics (only Accuracy is a percentage here)
    original_metrics_order = ["Accuracy (%)"]

    # Define a gap size between data splits
    gap_size = 0.0  # Changed to 0 to remove gaps

    # Update metrics_order to include the new metric at the beginning
    
    metrics_order = ["Unprocessed (%)"] + original_metrics_order

    tools = list(metrics_df_orf_type["Tool"].unique())
    datasets = list(metrics_df_orf_type["Dataset"].unique())
    orf_type_categories = list(metrics_df_orf_type["ORF Type"].unique())

    # ===========================
    # Parâmetros visuais
    # ===========================
    total_y_units_orf_type = len(metrics_order) * len(orf_type_categories) + (len(orf_type_categories) - 1) * gap_size
    fig_w = 12
    fig_h_orf_type = total_y_units_orf_type * 0.4 + 2 # Adjusted multiplier for reduced height
    fig, ax = plt.subplots(figsize=(fig_w, fig_h_orf_type))

    x_gap = 0.25  # espaço entre blocos de ferramentas
    cell_w = 1
    cell_h = 1  # altura "unitária" por célula (ajustaremos a escala via ylim)

    # normalizadores (only need for percentages, 0-100)
    norm_metrics = Normalize(vmin=0, vmax=100) # This will now be used for all metrics

    # desenhar células
    for i_ot, orf_type in enumerate(orf_type_categories):
        # Calculate y_base for the current split, including the gap
        current_base_vertical_offset = (len(orf_type_categories) - 1 - i_ot)
        y_base = (len(metrics_order) * current_base_vertical_offset) + (current_base_vertical_offset * gap_size)

        for i_m, metric in enumerate(metrics_order):
            for i_t, tool in enumerate(tools):
                df_sub_filtered = metrics_df_orf_type[(metrics_df_orf_type["Tool"] == tool) & (metrics_df_orf_type["ORF Type"] == orf_type)]
                for j_d, dataset in enumerate(datasets):
                    # valor
                    val = df_sub_filtered.loc[df_sub_filtered["Dataset"] == dataset, metric].iloc[0]

                    # normalização (all metrics are now percentages)
                    color = plt.cm.GnBu(norm_metrics(val))

                    # posição
                    y = y_base + (len(metrics_order) - i_m - 1)  # invertendo ordenação para visual "top-down"
                    x = i_t * (len(datasets) + x_gap) + j_d

                    # retângulo
                    ax.add_patch(plt.Rectangle((x, y), 1, 1, color=color, ec='white', lw=0.4))
                    # texto (compacto)
                    txt = f"{val:.1f}" # All plotted metrics are now percentages
                    text_color = 'white' if val > 50 else 'black'
                    ax.text(x + 0.5, y + 0.5, txt, ha='center', va='center', fontsize=9, color=text_color)

    # ===========================
    # Eixos: datasets na base (rotacionados 90°)
    # ===========================
    x_positions = []
    x_labels = []

    if len(datasets) > 1:
        for i_t, tool in enumerate(tools):
            for j_d, dataset in enumerate(datasets):
                xpos = i_t * (len(datasets) + x_gap) + j_d + 0.5
                x_positions.append(xpos)
                x_labels.append(dataset)

        ax.set_xticks(x_positions)
        ax.set_xticklabels(x_labels, rotation=90, fontsize=7)
        ax.xaxis.set_ticks_position('bottom')
        ax.tick_params(axis='x', which='major', pad=6)  # distancia das labels para as células
    else:
        # If only one dataset, we don't need dataset labels on the x-axis
        ax.set_xticks([])
        ax.set_xticklabels([])
        ax.xaxis.set_ticks_position('none') # Remove the tick marks as well

    # ===========================
    # Y: métricas à esquerda e ORF Type à direita
    # ===========================
    y_positions_metrics = []
    y_labels_metrics = []
    y_positions_splits = []
    y_labels_splits = []

    for i_ot, orf_type in enumerate(orf_type_categories):
        # Calculate y_base for the current split, including the gap
        current_base_vertical_offset = (len(orf_type_categories) - 1 - i_ot)
        y_base_for_current_split = (len(metrics_order) * current_base_vertical_offset) + (current_base_vertical_offset * gap_size)

        for i_m, metric in enumerate(metrics_order):
            y = y_base_for_current_split + (len(metrics_order) - i_m - 1) + 0.5 # Center of the cell
            y_positions_metrics.append(y)
            y_labels_metrics.append(metric)

        # Position for the orf_type label (centered vertically for its block)
        y_split_center = y_base_for_current_split + len(metrics_order) / 2
        y_positions_splits.append(y_split_center)
        y_labels_splits.append(orf_type_categories[len(orf_type_categories) - 1 - i_ot])

    ax.set_yticks(y_positions_metrics)
    ax.set_yticklabels(y_labels_metrics, fontsize=8)
    ax.tick_params(axis='y', length=0)  # remove ticks visuais, mantem labels

    # Add a second y-axis on the right for ORF Types
    ax2 = ax.twinx()
    ax2.set_yticks(y_positions_splits)
    ax2.set_yticklabels(y_labels_splits, fontsize=10, fontweight='bold', ha='left', rotation=90, va='center')
    ax2.tick_params(axis='y', length=0)
    ax2.set_ylim(ax.get_ylim()) # Ensure both y-axes have the same limits

    # ===========================
    # Títulos das ferramentas no topo (centralizados sobre cada bloco)
    # ===========================

    for i_t, tool in enumerate(tools):
        tool_display_name = tool
        # centro do bloco da ferramenta
        x_center = (i_t * (len(datasets) + x_gap) + (len(datasets) - 1) / 2)+1/2
        # rotacionar se o nome for muito longo
        rotation = 30 if len(tool_display_name) > 12 else 0
        ax.text(x_center, total_y_units_orf_type + 0.2, tool_display_name, ha='center', va='bottom',
                fontsize=8, fontweight='bold')#, rotation=rotation

    # ===========================
    # Remover spines e ajustar limites
    # ===========================
    ax.set_xlim(-0.2, len(tools) * (len(datasets) + x_gap) - x_gap + 0.2)
    ax.set_ylim(0, total_y_units_orf_type + 1.2)
    ax2.set_ylim(ax.get_ylim())


    # esconder spines exceto a inferior (opcional)
    for spine in ["top", "right", "left", "bottom"]:
        ax.spines[spine].set_visible(False)
    for spine in ["top", "right", "left", "bottom"]:
        ax2.spines[spine].set_visible(False)

    # não ocultar os ticks (labels são necessários)
    ax.tick_params(axis='both', which='both', length=0)
    ax2.tick_params(axis='both', which='both', length=0)

    # título geral
    title_text_orf_type = "Performance matrix by ORF Type: Unprocessed, and Accuracy (%) by tool × dataset and ORF Type"
    if len(datasets) == 1:
        title_text_orf_type = f"Performance matrix by ORF Type for {datasets[0]}: Unprocessed, and Accuracy (%) by tool and ORF Type"
    plt.title(title_text_orf_type, fontsize=10, fontweight='bold')

    # ajustes finais de espaçamento para não cortar rótulos
    plt.subplots_adjust(left=0.12, right=0.98, top=0.86, bottom=0.18)

    plt.tight_layout()
    fig.savefig(output_path, bbox_inches='tight')
    plt.close(fig)


def build_metrics_df(df_original):
    tool_cols = TOOL_COLS
    # ===========================
    # Calcular métricas para Total, Primary, Non-Primary
    # ===========================
    records = []

    # Define the data splits
    data_splits = {
        "Comprehensive": df_original[df_original.coding == 'Coding'],
        "Primary": df_original[(df_original.primary_set == 'yes') & (df_original.coding == 'Coding')],
        "Secondary": df_original[(df_original.primary_set == 'no') & (df_original.coding == 'Coding')]
    }

    for split_name, df_split in data_splits.items():
        for dataset, df_sub in df_split.groupby("paper_citation"):
            # The total number of 'Coding' ORFs in this particular subset
            total_coding_orfs_in_sub = len(df_sub)

            for tool in tool_cols:
                m = compute_metrics(df_sub["coding"], df_sub[tool])
                m["Tool"] = tool
                m["Dataset"] = dataset
                m["Data Split"] = split_name

                # Calculate Unprocessed count for this tool and subset
                nan_count_for_tool = df_sub[tool].isna().sum()

                # Calculate Unprocessed percentage relative to total_coding_orfs_in_sub
                unprocessed_percentage = (nan_count_for_tool / total_coding_orfs_in_sub) * 100 if total_coding_orfs_in_sub > 0 else 0

                m["Unprocessed (%)"] = unprocessed_percentage
                records.append(m)

    return pd.DataFrame(records)


def plot_performance_matrix(metrics_df, output_path):
    plt.close('all')
    # ===========================
    # Configurações iniciais
    # ===========================

    # Original order for the existing metrics (only Accuracy is a percentage here)
    original_metrics_order = ["Accuracy (%)"]

    # Define a gap size between data splits
    gap_size = 0.5

    # Update metrics_order to include the new metric at the beginning
    metrics_order = ["Unprocessed (%)"] + original_metrics_order

    tools = list(metrics_df["Tool"].unique())
    datasets = list(metrics_df["Dataset"].unique())
    data_split_categories = list(metrics_df["Data Split"].unique())

    # ===========================
    # Parâmetros visuais
    # ===========================
    total_y_units = len(metrics_order) * len(data_split_categories) + (len(data_split_categories) - 1) * gap_size
    fig_w = 12
    fig_h = total_y_units * 0.7 + 2 # Adjust height based on number of metrics, splits, and gaps
    fig, ax = plt.subplots(figsize=(fig_w, fig_h))

    x_gap = 0.25  # espaço entre blocos de ferramentas
    cell_w = 1
    cell_h = 1  # altura "unitária" por célula (ajustaremos a escala via ylim)

    # normalizadores (only need for percentages, 0-100)
    norm_metrics = Normalize(vmin=0, vmax=100) # This will now be used for all metrics

    # desenhar células
    for i_ds, data_split in enumerate(data_split_categories):
        # Calculate y_base for the current split, including the gap
        current_base_vertical_offset = (len(data_split_categories) - 1 - i_ds)
        y_base = (len(metrics_order) * current_base_vertical_offset) + (current_base_vertical_offset * gap_size)

        for i_m, metric in enumerate(metrics_order):
            for i_t, tool in enumerate(tools):
                df_sub_filtered = metrics_df[(metrics_df["Tool"] == tool) & (metrics_df["Data Split"] == data_split)]
                for j_d, dataset in enumerate(datasets):
                    # valor
                    val = df_sub_filtered.loc[df_sub_filtered["Dataset"] == dataset, metric].iloc[0]

                    # normalização (all metrics are now percentages)
                    color = plt.cm.GnBu(norm_metrics(val))

                    # posição
                    y = y_base + (len(metrics_order) - i_m - 1)  # invertendo ordenação para visual "top-down"
                    x = i_t * (len(datasets) + x_gap) + j_d

                    # retângulo
                    ax.add_patch(plt.Rectangle((x, y), 1, 1, color=color, ec='white', lw=0.4))
                    # texto (compacto)
                    txt = f"{val:.1f}" # All plotted metrics are now percentages
                    text_color = 'white' if val > 50 else 'black'
                    ax.text(x + 0.5, y + 0.5, txt, ha='center', va='center', fontsize=9, color=text_color)

    # ===========================
    # Eixos: datasets na base (rotacionados 90°)
    # ===========================
    x_positions = []
    x_labels = []

    if len(datasets) > 1:
        for i_t, tool in enumerate(tools):
            for j_d, dataset in enumerate(datasets):
                xpos = i_t * (len(datasets) + x_gap) + j_d + 0.5
                x_positions.append(xpos)
                x_labels.append(dataset)

        ax.set_xticks(x_positions)
        ax.set_xticklabels(x_labels, rotation=90, fontsize=7)
        ax.xaxis.set_ticks_position('bottom')
        ax.tick_params(axis='x', which='major', pad=6)  # distancia das labels para as células
    else:
        # If only one dataset, we don't need dataset labels on the x-axis
        ax.set_xticks([])
        ax.set_xticklabels([])
        ax.xaxis.set_ticks_position('none') # Remove the tick marks as well

    # ===========================
    # Y: métricas à esquerda e Data Split à direita
    # ===========================
    y_positions_metrics = []
    y_labels_metrics = []
    y_positions_splits = []
    y_labels_splits = []

    for i_ds, data_split in enumerate(data_split_categories):
        # Calculate y_base for the current split, including the gap
        current_base_vertical_offset = (len(data_split_categories) - 1 - i_ds)
        y_base_for_current_split = (len(metrics_order) * current_base_vertical_offset) + (current_base_vertical_offset * gap_size)

        for i_m, metric in enumerate(metrics_order):
            y = y_base_for_current_split + (len(metrics_order) - i_m - 1) + 0.5 # Center of the cell
            y_positions_metrics.append(y)
            y_labels_metrics.append(metric) # Corrected: use 'metric' directly, not reversed 'metrics_order'

        # Position for the data split label (centered vertically for its block)
        y_split_center = y_base_for_current_split + len(metrics_order) / 2
        y_positions_splits.append(y_split_center)
        y_labels_splits.append(data_split_categories[len(data_split_categories) - 1 - i_ds])

    ax.set_yticks(y_positions_metrics)
    ax.set_yticklabels(y_labels_metrics, fontsize=8)
    ax.tick_params(axis='y', length=0)  # remove ticks visuais, mantem labels

    # Add a second y-axis on the right for Data Splits
    ax2 = ax.twinx()
    ax2.set_yticks(y_positions_splits)
    ax2.set_yticklabels(y_labels_splits, fontsize=10, fontweight='bold', ha='left', rotation=90, va='center')
    ax2.tick_params(axis='y', length=0)
    ax2.set_ylim(ax.get_ylim()) # Ensure both y-axes have the same limits

    # ===========================
    # Títulos das ferramentas no topo (centralizados sobre cada bloco)
    # ===========================

    for i_t, tool in enumerate(tools):
        tool_display_name = tool 
        # centro do bloco da ferramenta
        x_center = (i_t * (len(datasets) + x_gap) + (len(datasets) - 1) / 2)+1/2
        # rotacionar se o nome for muito longo
        rotation = 30 if len(tool_display_name) > 12 else 0
        ax.text(x_center, total_y_units + 0.2, tool_display_name, ha='center', va='bottom',
                fontsize=8, fontweight='bold')#, rotation=rotation

    # ===========================
    # Remover spines e ajustar limites
    # ===========================
    ax.set_xlim(-0.2, len(tools) * (len(datasets) + x_gap) - x_gap + 0.2)
    ax.set_ylim(0, total_y_units + 1.2)
    ax2.set_ylim(ax.get_ylim())


    # esconder spines exceto a inferior (opcional)
    for spine in ["top", "right", "left", "bottom"]:
        ax.spines[spine].set_visible(False)
    for spine in ["top", "right", "left", "bottom"]:
        ax2.spines[spine].set_visible(False)

    # não ocultar os ticks (labels são necessários)
    ax.tick_params(axis='both', which='both', length=0)
    ax2.tick_params(axis='both', which='both', length=0)

    # título geral
    title_text = "Performance matrix: Unprocessed, TP and metrics (%) by tool × dataset and Data Split"
    if len(datasets) == 1:
        title_text = f"Performance matrix for {datasets[0]}: Unprocessed, and Accuracy (%) by tool and Data Split"
    plt.title(title_text, fontsize=10, fontweight='bold')

    # ajustes finais de espaçamento para não cortar rótulos
    plt.subplots_adjust(left=0.12, right=0.98, top=0.86, bottom=0.18)

    
    fig.savefig(output_path, bbox_inches='tight')
    plt.close(fig)



def otsu_threshold(df, col_name):
    values = df[col_name].astype(float).values
    hist, bin_edges = np.histogram(values, bins='auto')
    bin_mids = (bin_edges[:-1] + bin_edges[1:]) / 2.
    weight1 = np.cumsum(hist)
    weight2 = np.cumsum(hist[::-1])[::-1]
    mean1 = np.cumsum(hist * bin_mids) / weight1
    mean2 = (np.cumsum((hist * bin_mids)[::-1]) / weight2[::-1])[::-1]
    inter_class_variance = weight1[:-1] * weight2[1:] * (mean1[:-1] - mean2[1:]) ** 2
    threshold = bin_mids[:-1][np.argmax(inter_class_variance)]
    return threshold


def plot_length_split_metrics(df, output_path):
    plt.close('all')
    df_yes = df[df['primary_set'] == 'yes'].copy()
    df_yes['length'] = df_yes['nt_orf_sequence'].astype(str).apply(len)
    threshold = otsu_threshold(df_yes, 'length')

    df_yes_low = df_yes[df_yes['length'] <= threshold]
    df_yes_high = df_yes[df_yes['length'] > threshold]

    def build_recall_counts(df_subset):
        data = {'ferramenta': [], 'recall': [], 'coding': [], 'noncoding': [], 'unprocessed': []}
        for tool in TOOL_COLS:
            y_pred = df_subset[tool]
            TP = (y_pred == 'Coding').sum()
            FN = (y_pred == 'Non-coding').sum() + y_pred.isna().sum()
            data['ferramenta'].append(tool)
            data['recall'].append(TP / (TP + FN) if (TP + FN) > 0 else 0)
            data['coding'].append(TP)
            data['noncoding'].append((y_pred == 'Non-coding').sum())
            data['unprocessed'].append(y_pred.isna().sum())
        return pd.DataFrame(data)

    df_low = build_recall_counts(df_yes_low)
    df_high = build_recall_counts(df_yes_high)

    fig, axes = plt.subplots(2, 2, figsize=(12, 12), gridspec_kw={'width_ratios': [2, 1]})
    ax1, ax2, ax3, ax4 = axes.flatten()

    ax1.scatter(df_low['recall'] * 100, df_low['ferramenta'], color='#1f77b4', s=100, edgecolor='black', linewidth=0.5)
    ax1.set_xlim(0, 100)
    ax1.set_xlabel('Percentage (%)')
    ax1.set_ylabel('Tools')
    ax1.set_title('Recall for Low Length ORFs')
    ax1.grid(axis='y', linestyle='--', alpha=0.5)
    for spine in ['top', 'right']:
        ax1.spines[spine].set_visible(False)

    ax2.barh(df_low['ferramenta'], df_low['coding'], color='#d62728', label='Coding')
    ax2.barh(df_low['ferramenta'], df_low['noncoding'], left=df_low['coding'], color='#1f77b4', label='Noncoding')
    ax2.barh(df_low['ferramenta'], df_low['unprocessed'], left=df_low['coding'] + df_low['noncoding'], color='gray', label='Unprocessed')
    ax2.set_xlim(0, (df_low['coding'] + df_low['noncoding'] + df_low['unprocessed']).max() + 10)
    ax2.set_title('Coding/Noncoding/Unprocessed Count for Low Length ORFs')
    ax2.grid(axis='x', linestyle='--', alpha=0.5)
    ax2.legend(loc='lower center', bbox_to_anchor=(0.5, 1.05), ncol=3, frameon=False)
    for spine in ['top', 'right']:
        ax2.spines[spine].set_visible(False)

    ax3.scatter(df_high['recall'] * 100, df_high['ferramenta'], color='#1f77b4', s=100, edgecolor='black', linewidth=0.5)
    ax3.set_xlim(0, 100)
    ax3.set_xlabel('Percentage (%)')
    ax3.set_ylabel('Tools')
    ax3.set_title('Recall for High Length ORFs')
    ax3.grid(axis='y', linestyle='--', alpha=0.5)
    for spine in ['top', 'right']:
        ax3.spines[spine].set_visible(False)

    ax4.barh(df_high['ferramenta'], df_high['coding'], color='#d62728', label='Coding')
    ax4.barh(df_high['ferramenta'], df_high['noncoding'], left=df_high['coding'], color='#1f77b4', label='Noncoding')
    ax4.barh(df_high['ferramenta'], df_high['unprocessed'], left=df_high['coding'] + df_high['noncoding'], color='gray', label='Unprocessed')
    ax4.set_xlim(0, (df_high['coding'] + df_high['noncoding'] + df_high['unprocessed']).max() + 10)
    ax4.set_title('Coding/Noncoding/Unprocessed Count for High Length ORFs')
    ax4.grid(axis='x', linestyle='--', alpha=0.5)
    for spine in ['top', 'right']:
        ax4.spines[spine].set_visible(False)

    plt.tight_layout()
    fig.savefig(output_path, bbox_inches='tight')
    plt.close(fig)


def get_primary_set_counts(df, primary_set):
    df = df[df['primary_set'] == primary_set]
    records = []
    for biotype in sorted(df['orf_type'].dropna().unique()):
        df_biotype = df[df['orf_type'] == biotype]
        if len(df_biotype) < 10:
            continue
        for tool in TOOL_COLS:
            records.append({
                'ferramenta': tool,
                'biotype': biotype,
                'coding': (df_biotype[tool] == 'Coding').sum(),
                'noncoding': (df_biotype[tool] == 'Non-coding').sum(),
                'nans': df_biotype[tool].isna().sum(),
            })
    return pd.DataFrame(records)


def plot_primary_comprehensive_counts(df, output_path):
    plt.close('all')
    df_primary = get_primary_set_counts(df, 'yes')
    df_comprehensive = get_primary_set_counts(df, 'no')
    all_biotypes = sorted(set(df_primary['biotype'].unique()).union(df_comprehensive['biotype'].unique()))
    if not all_biotypes:
        return

    for df_counts in [df_primary, df_comprehensive]:
        df_counts['total'] = df_counts['coding'] + df_counts['noncoding'] + df_counts['nans']
        for col in ['coding', 'noncoding', 'nans']:
            df_counts[f'{col}_percentage'] = (df_counts[col] / df_counts['total'] * 100).fillna(0)

    fig, axes = plt.subplots(2, len(all_biotypes), figsize=(max(12, len(all_biotypes) * 3), 10), sharex=True, sharey=True, squeeze=False)
    for i, biotype in enumerate(all_biotypes):
        primary_subset = df_primary[df_primary['biotype'] == biotype].set_index('ferramenta').reindex(TOOL_COLS).reset_index()
        comprehensive_subset = df_comprehensive[df_comprehensive['biotype'] == biotype].set_index('ferramenta').reindex(TOOL_COLS).reset_index()

        ax_primary = axes[0, i]
        ax_primary.barh(primary_subset['ferramenta'], primary_subset['coding_percentage'], label='Coding', color='#d62728', edgecolor='black', linewidth=0.5)
        ax_primary.barh(primary_subset['ferramenta'], primary_subset['noncoding_percentage'], left=primary_subset['coding_percentage'], label='Non-coding', color='#1f77b4', edgecolor='black', linewidth=0.5)
        ax_primary.barh(primary_subset['ferramenta'], primary_subset['nans_percentage'], left=primary_subset['coding_percentage'] + primary_subset['noncoding_percentage'], label='Unprocessed', color='gray', edgecolor='black', linewidth=0.5)
        ax_primary.set_title(f'{biotype} (Primary)')
        ax_primary.set_xlim(0, 100)
        ax_primary.grid(axis='x', linestyle='--', alpha=0.5)
        for spine in ['top', 'right']:
            ax_primary.spines[spine].set_visible(False)

        ax_comp = axes[1, i]
        ax_comp.barh(comprehensive_subset['ferramenta'], comprehensive_subset['coding_percentage'], label='Coding', color='#d62728', edgecolor='black', linewidth=0.5)
        ax_comp.barh(comprehensive_subset['ferramenta'], comprehensive_subset['noncoding_percentage'], left=comprehensive_subset['coding_percentage'], label='Non-coding', color='#1f77b4', edgecolor='black', linewidth=0.5)
        ax_comp.barh(comprehensive_subset['ferramenta'], comprehensive_subset['nans_percentage'], left=comprehensive_subset['coding_percentage'] + comprehensive_subset['noncoding_percentage'], label='Unprocessed', color='gray', edgecolor='black', linewidth=0.5)
        ax_comp.set_title(f'{biotype} (Comprehensive)')
        ax_comp.set_xlim(0, 100)
        ax_comp.grid(axis='x', linestyle='--', alpha=0.5)
        for spine in ['top', 'right']:
            ax_comp.spines[spine].set_visible(False)

    handles, labels = axes[0, 0].get_legend_handles_labels()
    fig.legend(handles, labels, loc='lower center', bbox_to_anchor=(0.5, 1.02), ncol=3, frameon=False)
    plt.tight_layout(rect=[0, 0, 1, 0.98])
    fig.savefig(output_path, bbox_inches='tight')
    plt.close(fig)


def plot_voting_system(df, output_path):
    plt.close('all')
    df_filtered = df[TOOL_COLS].fillna('Non-coding')

    def majority_vote(row):
        coding_votes = sum(row[col] == 'Coding' for col in TOOL_COLS)
        noncoding_votes = sum(row[col] == 'Non-coding' for col in TOOL_COLS)
        return 'Coding' if coding_votes > noncoding_votes else 'Non-coding'

    df_filtered['voting_prediction'] = df_filtered.apply(majority_vote, axis=1)
    voting_counts = df_filtered['voting_prediction'].value_counts().reset_index()
    voting_counts.columns = ['prediction', 'count']

    y_true = ['Coding'] * len(df_filtered)
    recall_voting = recall_score(y_true, df_filtered['voting_prediction'], pos_label='Coding', zero_division=1)

    fig, ax = plt.subplots(figsize=(6, 5))
    ax.bar(voting_counts['prediction'], voting_counts['count'], color=['#d62728', '#1f77b4'], edgecolor='black', linewidth=0.5)
    ax.set_ylabel('Count')
    ax.set_title('Voting System Predictions Count and Recall')
    ax.grid(axis='y', linestyle='--', alpha=0.5)
    for spine in ['top', 'right']:
        ax.spines[spine].set_visible(False)

    ax.text(0.5, 0.9, f'Recall (Coding ORFs): {recall_voting:.2f}', transform=ax.transAxes,
            ha='center', va='center', fontsize=12, bbox=dict(facecolor='white', alpha=0.7))

    plt.tight_layout()
    fig.savefig(output_path, bbox_inches='tight')
    plt.close(fig)


def load_experiment_data(input_path):
    # Define explicit dtypes to suppress DtypeWarning
    dtype_spec = {
        'primary_set': str, 'original_sequence': str, 'original_orf_name': str,
        'original_orf_type': str, 'orf_name': str, 'orf_type': str, 'orf_subtype': str,
        'datasource_id': str, 'Chr': str, 'Start': str, 'End': str, 'Strand': str,
        'nt_transcript_length': float, 'aa_orf_length': float, 'nt_orf_sequence': str,
        'aa_orf_sequence': str, 'transcript_id': str, 'gene_id': str, 'gene_name': str,
        'gene_biotype': str, 'all_transcripts': str, 'all_genes': str, 'all_gene_names': str,
        'tissue_or_cell': str, 'evidence': str, 'original_evidence': str, 'DOI': str,
        'paper_link': str, 'paper_title': str, 'paper_citation': str, 'start_codon': str,
        'pif_hbp': float, 'cif_hbp': float, 'dropoff_hbp': float, 'pif_ribocrypt': float,
        'cif_ribocrypt': float, 'dropoff_ribocrypt': float, 'anotation_score': float,
        'coding': str, 'csORF-finder-H.sapiens-non-CDS': str, 'DeepCPP': str,
        'CPPred-sORF': str, 'sOCP': str, 'MiPepid': str,
        'csORF-finder-H.sapiens-CDS': str, 'sORFPredictor': str, 'CPPred': str
    }

    df_original = pd.read_csv(input_path, dtype=dtype_spec, na_values=['15bp Flank region not present', '15bp no upstream flank', 'Translational Evidence'])
    df_original["coding"] = df_original["coding"].astype(str).str.strip().str.capitalize()
    return df_original

def plot_overlap_coding_prediction(df,output_path):
    plt.close('all')

    df_coding_truth = df[df['coding'] == 'Coding'].copy()
    # Prepare the data for the UpSet plot
    # Each set represents a tool, and an element is included in the set if the tool predicted 'Coding'
    # for that specific ORF.

    # Initialize a dictionary to store sets for UpSetPlot
    sets_for_upset = {}

    # Iterate through each tool and create a set of indices where the tool predicted 'Coding'
    for original_tool_name in TOOL_COLS:
        mapped_tool_name = original_tool_name #tool_mapped_names.get(original_tool_name, original_tool_name)
        # Select ORFs where the current tool predicted 'Coding'
        tool_coding_predictions = df_coding_truth[df_coding_truth[original_tool_name] == 'Coding']
        # Store the index of these ORFs in the dictionary
        sets_for_upset[mapped_tool_name] = set(tool_coding_predictions.index)

    # Create the UpSet plot
    fig = plt.figure(figsize=(15, 8))
    plot(from_contents(sets_for_upset), fig=fig)

    plt.suptitle('Overlap of "Coding" Predictions by Tools (for True Coding ORFs)', y=1.02, fontsize=16)

    plt.tight_layout()
    fig.savefig(output_path, bbox_inches='tight')
    plt.close(fig)

def main():
    parser = argparse.ArgumentParser(description='Generate plots for a Chothanni experiment.')
    parser.add_argument('-i', '--input', required=True, help='Path to the JSON experiment configuration file.')
    args = parser.parse_args()

    config = load_config(args.input)
    experiment_name = config.get('experiment_name')
    if not experiment_name:
        raise ValueError('O arquivo JSON deve conter experiment_name.')

    global TOOL_COLS
    TOOL_COLS = resolve_tool_columns(experiment_name, config)

    input_path, output_dir = resolve_paths(experiment_name)
    if not os.path.exists(input_path):
        raise FileNotFoundError(f'Arquivo de dados não encontrado: {input_path}')

    df = load_experiment_data(input_path)
    df.rename(columns=TOOL_NAME_ALIASES, inplace=True)
    metrics_df = build_metrics_df(df)
    metrics_df_orf_type = build_metrics_df_orf_type(df)
    plot_performance_matrix(metrics_df, os.path.join(output_dir, 'performance_matrix.png'))
    plot_performance_matrix_orf_type(metrics_df_orf_type, os.path.join(output_dir, 'performance_matrix_orf_type.png'))
    plot_length_split_metrics(df, os.path.join(output_dir, 'length_split_metrics.png'))
    plot_primary_comprehensive_counts(df, os.path.join(output_dir, 'primary_comprehensive_counts.png'))
    # plot_voting_system(df, os.path.join(output_dir, 'voting_system_performance.png'))
    plot_overlap_coding_prediction(df, os.path.join(output_dir, 'overlap_coding_prediction.png'))
    print(f'Plots salvos em: {output_dir}')


if __name__ == '__main__':
    main()
