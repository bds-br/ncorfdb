import matplotlib
import matplotlib.pyplot as plt
import matplotlib.gridspec as gridspec
import pandas as pd
import numpy as np
from itertools import combinations
import json
import argparse
import os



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
    return pd.read_csv(input_path, sep=',', dtype=dtypes, low_memory=False)

def plot_upset(df, output_dir):
    """Generates and saves a custom UpSet plot."""
    # ---------------------------------------------------------------------
    # 0) Input: upset_matrix e df com aa_orf_sequence + paper_citation
    # ---------------------------------------------------------------------

    # 1. Create a new DataFrame called upset_df_prep by selecting the 'aa_orf_sequence' and 'evidence' columns
    upset_df_prep = df[['aa_orf_sequence', 'evidence','orf_name','tissue_or_cell','paper_citation','orf_type','orf_subtype']].copy()

    # 4. Split the 'evidence' column by the semicolon (`;`) delimiter and use `.explode()`
    #    to create new rows for each individual evidence type.
    df_exploded_evidence = upset_df_prep.assign(evidence=upset_df_prep['evidence'].str.split(';')).explode('evidence')

    # 5. Remove any leading or trailing whitespace from the 'evidence' column in df_exploded_evidence.
    df_exploded_evidence['evidence'] = df_exploded_evidence['evidence'].str.strip()

    # Contar quantos valores serão substituídos
    n_vazio = (df_exploded_evidence['evidence'] == 'vazio').sum()
    n_nan_str = (df_exploded_evidence['evidence'].astype(str) == 'nan').sum()
    n_nan_real = df_exploded_evidence['evidence'].isna().sum()

    print(f"'vazio' -> {n_vazio}")
    print(f"'nan' (string) -> {n_nan_str}")
    print(f"NaN real -> {n_nan_real}")

    # Fazer a substituição
    df_exploded_evidence['evidence'] = (
        df_exploded_evidence['evidence']
        .replace(['vazio', 'nan'], 'No Evidence')
        .fillna('No Evidence')
    )

    total = n_vazio + n_nan_str + n_nan_real
    print(f"Total de valores substituídos: {total}")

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

    # Converter contagens >1 para 1
    upset_matrix = (upset_matrix > 0).astype(int)

    del df_exploded_evidence
    del upset_df_prep

    # ---------------------------------------------------------------------
    # 1) GERAR AS INTERSEÇÕES (SEM ZERADAS) — agora EXCLUSIVAS (exact match)
    # ---------------------------------------------------------------------

    sets = list(upset_matrix.columns)
    set_sizes = upset_matrix.sum().to_dict()

    intersection_sizes = {}

    # Para cada possível padrão (linha), contamos o padrão exato
    # (outra alternativa: iterar combos e exigir que a soma da linha == len(combo))
    patterns = upset_matrix.apply(lambda row: "".join(row.astype(str)), axis=1)
    pattern_counts = patterns.value_counts()

    for pattern, count in pattern_counts.items():
        active_sets = frozenset([sets[i] for i, ch in enumerate(pattern) if ch == '1'])
        if count > 0:
            intersection_sizes[active_sets] = int(count)

    # ---------------------------------------------------------------------
    # 2) ORDENAR: isoladas → múltiplas, sempre do maior para menor
    # ---------------------------------------------------------------------

    singletons = {k: v for k, v in intersection_sizes.items() if len(k) == 1}
    multiples  = {k: v for k, v in intersection_sizes.items() if len(k) > 1}

    sorted_singletons = sorted(singletons.items(), key=lambda x: x[1], reverse=True)
    sorted_multiples  = sorted(multiples.items(), key=lambda x: x[1], reverse=True)

    sorted_intersections = sorted_singletons + sorted_multiples

    intersection_labels = [", ".join(s[0]) for s in sorted_intersections]
    intersection_values = [s[1] for s in sorted_intersections]

    # ---------------------------------------------------------------------
    # 3) COLOR MAP
    # ---------------------------------------------------------------------

    singleton_sizes = {
        list(k)[0]: v  # Extrai a string do frozenset (que tem apenas 1 elemento)
        for k, v in singletons.items()
    }

    # 2. Definir uma função de chave para ordenação:
    # Se o conjunto estiver no singleton_sizes, use seu tamanho; senão, use 0 ou o tamanho total como fallback.
    def get_singleton_size(set_name):
        # Se o conjunto (set_name) não tiver intersecção singleton (tamanho 0),
        # ele retorna 0. Senão, retorna o tamanho exclusivo do singleton.
        return singleton_sizes.get(set_name, 0)

    # 3. Ordenar a lista de conjuntos (sets) usando essa chave
    # sets é ordenado do Menor singleton exclusivo para o Maior.
    sets = sorted(sets, key=get_singleton_size, reverse=False)
    num_sets = len(sets)

    color_map = matplotlib.colormaps.get_cmap("tab20")
    colors = color_map(np.linspace(0, 1, num_sets))
    color_dict = {set_name: colors[i] for i, set_name in enumerate(sets)}

    # ---------------------------------------------------------------------
    # 4) LAYOUT DO GRID
    # ---------------------------------------------------------------------

    fig = plt.figure(figsize=(50, 18))
    gs = gridspec.GridSpec(
        6, 4,
        width_ratios=[0.3, 5, 0.3, 0.3],
        height_ratios=[1, 1, 0.8, 0.6, 0.6, 0.7],  # 2 tabelas
        wspace=0.20, hspace=0.4
    )

    ax_top = fig.add_subplot(gs[0, 1])
    ax_matrix = fig.add_subplot(gs[1, 1], sharex=ax_top)
    ax_percent1 = fig.add_subplot(gs[2, 1])  # NOVA FAIXA DE PORCENTAGENS
    ax_percent2 = fig.add_subplot(gs[3, 1])  # Tabela 2 (orf_type)
    ax_left = fig.add_subplot(gs[1, 0], sharey=ax_matrix)

    # ---------------------------------------------------------------------
    # 5) BARRAS SUPERIORES
    # ---------------------------------------------------------------------

    x = np.arange(len(intersection_values))

    ax_top.bar(
        x,
        intersection_values,
        color="skyblue",
        edgecolor="black",
        linewidth=1.2
    )

    for xi, value in zip(x, intersection_values):
        ax_top.text(
            xi, value + max(intersection_values) * 0.02,
            str(value),
            ha='center',
            va='bottom',
            fontsize=9,
            fontweight='normal'
        )

    ax_top.set_xlim(-0.5, len(intersection_values) - 0.5)
    ax_top.margins(x=0.2)

    ax_top.set_xticks([])
    ax_top.set_ylabel("Quantidade")
    ax_top.set_title("UpSet Plot — Intersecções", fontsize=14, fontweight="bold")
    ax_top.spines[['right', 'top']].set_visible(False)

    # ---------------------------------------------------------------------
    # 6) MATRIZ DE INTERSEÇÃO
    # ---------------------------------------------------------------------

    point_style = dict(s=150, edgecolor="black", linewidth=1.1)

    for i, (intersect_sets, _) in enumerate(sorted_intersections):
        y_positions = []
        for j, s in enumerate(sets):
            if s in intersect_sets:
                ax_matrix.scatter(
                    i, j,
                    color=color_dict[s],
                    zorder=10,
                    **point_style
                )
                y_positions.append(j)

        if len(y_positions) > 1:
            ax_matrix.plot(
                [i, i],
                [min(y_positions), max(y_positions)],
                color="black",
                linewidth=2,
                zorder=5
            )

    ax_matrix.set_xticks([])
    ax_matrix.set_xticklabels([])
    ax_matrix.spines[['right', 'top', 'left']].set_visible(False)
    ax_matrix.xaxis.tick_bottom()
    ax_matrix.yaxis.tick_right()
    ax_matrix.invert_yaxis()

    # ---------------------------------------------------------------------
    # 7) BARRAS LATERAIS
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
        linewidth=1.2
    )

    for yi, real_value  in zip(y, values):
        ax_left.text(
            scaled_values[yi] * 1.01,
            yi,
            f"{real_value}",
            va='center',
            ha='right',
            fontsize=9,
            fontweight='normal'
        )

    ax_left.set_yticks(y)
    ax_left.set_yticklabels(sets, fontsize=11)
    ax_left.yaxis.tick_right()

    ax_left.set_xlabel("Tamanho do conjunto")
    ax_left.invert_yaxis()
    ax_left.spines[['right', 'top', 'left']].set_visible(False)

    ### Função de mostrar o texto numérico

    def format_number(x):
        if x == 0:
            return "0"
        if abs(x) >= 1:
            return str(int(x))          # 1, 10, 100 → inteiro
        return f"{x:.2f}".rstrip("0").rstrip(".")

    # ---------------------------------------------------------------------
    # 8) FAIXA DE PORCENTAGENS — usando interseções EXATAS (mesma lógica do UpSet)
    # ---------------------------------------------------------------------

    # dataframe auxiliar: ORF x paper
    df_aux = df[['aa_orf_sequence', 'paper_citation']].drop_duplicates()
    df_aux = df_aux[df_aux['aa_orf_sequence'].isin(upset_matrix.index)]

    pc_matrix = pd.crosstab(df_aux['aa_orf_sequence'], df_aux['paper_citation'])

    percent_by_intersection = []

    # Se você usou o método "pattern_counts" acima, sorted_intersections já vem como exclusivo.
    # Ainda assim, vamos garantir a máscara exata por segurança:
    for intersect_sets, count in sorted_intersections:
        active_cols = list(intersect_sets)
        r = len(active_cols)

        # máscara EXATA: tem todas as colunas ativas e NÃO tem mais nenhuma (soma da linha == r)
        if r == 0:
            # caso raro: interseção vazia (não esperamos), tratar como vazio
            selected_orfs = []
        else:
            mask = (upset_matrix[active_cols].all(axis=1)) & (upset_matrix.sum(axis=1) == r)
            selected_orfs = upset_matrix.index[mask]

        # subset das ORFs na matriz ORF x paper
        subset = pc_matrix.loc[pc_matrix.index.isin(selected_orfs)]

        if len(selected_orfs) == 0:
            row = pd.Series(0.0, index=pc_matrix.columns)
        else:
            # número de ORFs da interseção presentes em cada paper
            counts = subset.sum(axis=0)

            # porcentagem em relação às ORFs da interseção
            row = (counts / len(selected_orfs) * 100).round(2)

        percent_by_intersection.append(row)

    percent_df = pd.DataFrame(percent_by_intersection).T.fillna(0.0)

    # --- plotar o texto ---
    ax_percent1.set_axis_off()

    num_papers, num_intersections = percent_df.shape

    ax_percent1.text(
        num_intersections / 2,
        num_papers + 0.3,
        "Author",
        ha='center',
        va='bottom',
        fontsize=12,
        fontweight='bold'
    )

    for i, paper in enumerate(percent_df.index):
        for j in range(num_intersections):
            value = percent_df.iloc[i, j]
            ax_percent1.text(
                j + 0.5,
                num_papers - i - 0.5,
                format_number(value),
                ha='center',
                va='center',
                fontsize=9
            )

    # labels dos papers à esquerda
    for i, paper in enumerate(percent_df.index):
        ax_percent1.text(
            -0.5,
            num_papers - i - 0.5,
            paper,
            ha='right',
            va='center',
            fontsize=9,
            fontweight='bold'
        )

    ax_percent1.set_xlim(0, num_intersections)
    ax_percent1.set_ylim(0, num_papers)

    # ---------------------------------------------------------------------
    # 8) FAIXA DE PORCENTAGENS — usando interseções EXATAS (mesma lógica do UpSet)
    # ---------------------------------------------------------------------

    # dataframe auxiliar: ORF x paper
    df_aux = df[['aa_orf_sequence', 'orf_type']].drop_duplicates()
    df_aux = df_aux[df_aux['aa_orf_sequence'].isin(upset_matrix.index)]

    pc_matrix = pd.crosstab(df_aux['aa_orf_sequence'], df_aux['orf_type'])

    percent_by_intersection = []

    # Se você usou o método "pattern_counts" acima, sorted_intersections já vem como exclusivo.
    # Ainda assim, vamos garantir a máscara exata por segurança:
    for intersect_sets, count in sorted_intersections:
        active_cols = list(intersect_sets)
        r = len(active_cols)

        # máscara EXATA: tem todas as colunas ativas e NÃO tem mais nenhuma (soma da linha == r)
        if r == 0:
            # caso raro: interseção vazia (não esperamos), tratar como vazio
            selected_orfs = []
        else:
            mask = (upset_matrix[active_cols].all(axis=1)) & (upset_matrix.sum(axis=1) == r)
            selected_orfs = upset_matrix.index[mask]

        # subset das ORFs na matriz ORF x paper
        subset = pc_matrix.loc[pc_matrix.index.isin(selected_orfs)]

        if len(selected_orfs) == 0:
            row = pd.Series(0.0, index=pc_matrix.columns)
        else:
            # número de ORFs da interseção presentes em cada paper
            counts = subset.sum(axis=0)

            # porcentagem em relação às ORFs da interseção
            row = (counts / len(selected_orfs) * 100).round(2)

        percent_by_intersection.append(row)

    percent_df = pd.DataFrame(percent_by_intersection).T.fillna(0.0)

    # ---------------------------------------------------------------------
    # 8.1) HEATMAP POR COLUNA (em vez de texto)
    # ---------------------------------------------------------------------
    from matplotlib.colors import LinearSegmentedColormap

    # --- preparar cmap branco -> azul ---
    cmap = LinearSegmentedColormap.from_list("white_blue", ["#FFFFFF", "#1f77b4"])

    # --- converter para numpy ---
    data = percent_df.values.astype(float)  # shape: (n_papers, n_intersections)

    # --- normalização por coluna (0..1) ---
    # adiciona epsilon para evitar divisão por zero
    col_max = data.max(axis=0, keepdims=True)
    col_max_safe = col_max.copy()
    col_max_safe[col_max_safe == 0] = 1.0  # evita div/0 mantendo col 0 como zeros
    col_norm = data / col_max_safe  # valores entre 0 e 1 por coluna

    # --- desenhar heatmap ---
    ax_percent2.set_axis_on()
    im = ax_percent2.imshow(
        col_norm,
        aspect='auto',
        cmap=cmap,
        origin='upper',          # ALINHA COM O UPSET
        interpolation='nearest',
        vmin=0, vmax=1
    )

    # Alinhamento horizontal 100%
    ax_percent2.set_xlim(-0.5, percent_df.shape[1] - 0.5)

    # Alinhamento vertical automático
    ax_percent2.set_ylim(-0.5, percent_df.shape[0] - 0.5)

    # --- ticks / labels ---
    ax_percent2.set_yticks(np.arange(len(percent_df.index)))
    ax_percent2.set_yticklabels(percent_df.index, fontsize=9)

    ax_percent2.set_xticks(np.arange(percent_df.shape[1]))
    intersection_labels = [
        "+".join(sorted(list(intersec))) if len(intersec) > 0 else "∅"
        for intersec, count in sorted_intersections
    ]

    ax_percent2.set_xticklabels(
        intersection_labels,
        rotation=90,
        fontsize=8
    )

    # --- formatador seguro para mostrar valores sem notação científica ---
    def format_number_no_sci(x):
        # se for NaN
        if pd.isna(x):
            return ""
        # tratar valores muito pequenos como 0
        if abs(x) < 0.5e-6:
            return "0"
        # se for praticamente inteiro, mostrar sem casas
        if np.isclose(x, np.round(x), atol=1e-6):
            return f"{int(np.round(x))}"
        # caso contrário, mostrar com 2 casas (ou ajustar)
        return f"{x:.2f}"

    # --- sobrepor valores (opcional) ---
    for i in range(data.shape[0]):       # linhas (papers)
        for j in range(data.shape[1]):   # colunas (interseções)
            val = data[i, j]
            txt = format_number_no_sci(val)
            # escolher cor do texto conforme intensidade normalizada
            colval = col_norm[i, j]
            txt_color = 'white' if colval > 0.55 else 'black'
            ax_percent2.text(
                j, i,
                txt,
                ha='center',
                va='center',
                fontsize=8,
                color=txt_color
            )

    # --- título e colorbar ---
    ax_percent2.set_title("orf_type", fontsize=12, fontweight='bold')
    # Criar eixo manual para a colorbar (fora do GridSpec)
    #cax = fig.add_axes([0.92, 0.10, 0.015, 0.25])
    # [left, bottom, width, height] em FRAÇÃO da figura

    #cbar = fig.colorbar(im, cax=cax)
    #cbar.set_label('Normalized (per-column)', rotation=270, labelpad=12)

    # ---------------------------------------------------------------------
    # 9) FINALIZAÇÃO
    # ---------------------------------------------------------------------
    plt.tight_layout(rect=[0, 0, 1, 0.97])
    
    output_file = os.path.join(output_dir, "upset_metadata_plot.png")
    plt.savefig(output_file, dpi=300, bbox_inches='tight')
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
