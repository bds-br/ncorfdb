import matplotlib.pyplot as plt
from matplotlib.gridspec import GridSpec
from PIL import Image
from pathlib import Path


# ============================================================
# CONFIGURAÇÕES
# ============================================================

# Diretório onde estão os PNGs
input_dir = Path(
    "result/experiment_metadata_v1/plots_metadata"
)

# Arquivo final
output_file = input_dir / "figure_article.png"


# ============================================================
# ARQUIVOS
# ============================================================

files = {
    "A": "02_paper_citation_colors.png",
    "B": "01_peptide_by_datasource.png",
    "C": "03_detailed_peptide_by_datasource.png",

    "D": "04_orf_type_relative_abundance.png",
    "E": "05_annotation_score_relative_abundance.png",
    "F": "08_start_codon_nested_pie.png",

    "G": "09_chothani_start_codon_nested_pie.png",
    "H": "12_amino_acid_distribution_stacked.png",

    "I": "11_paper_citation_overlap_heatmap.png",

    # ========================================================
    # COLOQUE AQUI O NOME DO PNG DA FIGURA J
    # ========================================================
    "J": "ARQUIVO_J.png",
}


# ============================================================
# FUNÇÃO PARA ADICIONAR UMA IMAGEM
# ============================================================

def add_image(ax, filename, letter):

    path = input_dir / filename

    # Verifica se o arquivo existe
    if not path.exists():
        raise FileNotFoundError(
            f"\nImagem não encontrada:\n{path}"
        )

    # Abre a imagem
    img = Image.open(path)

    # Mostra a imagem
    ax.imshow(img)

    # Remove eixos, ticks etc.
    ax.axis("off")

    # --------------------------------------------------------
    # LETRA
    #
    # A letra fica:
    #   - fora da imagem
    #   - à esquerda
    #   - alinhada ao topo
    #   - pequena
    # --------------------------------------------------------

    ax.annotate(
        f"{letter})",
        xy=(0, 1),
        xycoords="axes fraction",
        xytext=(-6, 0),
        textcoords="offset points",
        fontsize=9,
        fontweight="bold",
        va="top",
        ha="right",
        annotation_clip=False
    )


# ============================================================
# CRIAÇÃO DA FIGURA
# ============================================================

fig = plt.figure(
    figsize=(14, 14),
    facecolor="white"
)


# ============================================================
# GRID
#
# Usamos 5 linhas x 6 colunas.
#
# A/B/C:
#   cada uma ocupa 2 colunas
#
# D/E/F:
#   cada uma ocupa 4 colunas
#
# G:
#   ocupa 2 linhas e 2 colunas
#
# H:
#   ocupa 1 linha e 2 colunas
#
# I/J:
#   cada uma ocupa 3 colunas
# ============================================================

gs = GridSpec(
    nrows=5,
    ncols=6,
    figure=fig,

    # Espaçamento vertical entre os painéis
    hspace=0.03,

    # Espaçamento horizontal entre os painéis
    wspace=0.03
)


# ============================================================
# PRIMEIRA LINHA
#
# ┌──────────┬──────────┬──────────┐
# │    A     │    B     │    C     │
# └──────────┴──────────┴──────────┘
# ============================================================

ax_A = fig.add_subplot(gs[0, 0:2])
add_image(
    ax_A,
    files["A"],
    "A"
)


ax_B = fig.add_subplot(gs[0, 2:4])
add_image(
    ax_B,
    files["B"],
    "B"
)


ax_C = fig.add_subplot(gs[0, 4:6])
add_image(
    ax_C,
    files["C"],
    "C"
)


# ============================================================
# SEGUNDA LINHA
#
# ┌───────────────────────────┬──────────┐
# │                           │          │
# │             D             │    G     │
# │                           │          │
# └───────────────────────────┤          │
#                             │          │
# ============================================================

ax_D = fig.add_subplot(
    gs[1, 0:4]
)

add_image(
    ax_D,
    files["D"],
    "D"
)


# ============================================================
# TERCEIRA LINHA
#
# ┌───────────────────────────┤          │
# │                           │          │
# │             E             │    G     │
# │                           │          │
# └───────────────────────────┴──────────┘
# ============================================================

ax_E = fig.add_subplot(
    gs[2, 0:4]
)

add_image(
    ax_E,
    files["E"],
    "E"
)


# ============================================================
# G
#
# G ocupa a altura de D + E
#
# ┌───────────────────────────┬──────────┐
# │             D             │          │
# ├───────────────────────────┤    G     │
# │             E             │          │
# └───────────────────────────┴──────────┘
# ============================================================

ax_G = fig.add_subplot(
    gs[1:3, 4:6]
)

add_image(
    ax_G,
    files["G"],
    "G"
)


# ============================================================
# QUARTA LINHA
#
# ┌───────────────────────────┬──────────┐
# │                           │          │
# │             F             │    H     │
# │                           │          │
# └───────────────────────────┴──────────┘
# ============================================================

ax_F = fig.add_subplot(
    gs[3, 0:4]
)

add_image(
    ax_F,
    files["F"],
    "F"
)


ax_H = fig.add_subplot(
    gs[3, 4:6]
)

add_image(
    ax_H,
    files["H"],
    "H"
)


# ============================================================
# QUINTA LINHA
#
# ┌────────────────────────────┬────────────────────────────┐
# │                            │                            │
# │             I              │             J              │
# │                            │                            │
# └────────────────────────────┴────────────────────────────┘
# ============================================================

ax_I = fig.add_subplot(
    gs[4, 0:3]
)

add_image(
    ax_I,
    files["I"],
    "I"
)


ax_J = fig.add_subplot(
    gs[4, 3:6]
)

add_image(
    ax_J,
    files["J"],
    "J"
)


# ============================================================
# AJUSTES FINAIS
# ============================================================

# Remove margens externas desnecessárias
plt.subplots_adjust(
    left=0.04,
    right=0.99,
    top=0.99,
    bottom=0.02
)


# ============================================================
# SALVAR
# ============================================================

plt.savefig(
    output_file,

    # Alta resolução para artigo
    dpi=600,

    # Remove espaço desnecessário
    bbox_inches="tight",

    # Pequena margem para as letras
    pad_inches=0.03,

    facecolor="white"
)


plt.close()


# ============================================================
# MENSAGEM
# ============================================================

print()
print("=" * 60)
print("Figura criada com sucesso!")
print("=" * 60)
print()
print(f"Arquivo:")
print(output_file)
print()
