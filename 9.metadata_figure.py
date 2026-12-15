import math
from pathlib import Path

import matplotlib.pyplot as plt
from matplotlib.gridspec import GridSpec
from PIL import Image


BASE_DIR = Path(__file__).resolve().parent
INPUT_DIR = BASE_DIR / "result" / "experiment_metadata_v1" / "plots_metadata"
OUTPUT_FILE = INPUT_DIR / "figure_article.jpeg"
FIGURE_WIDTH_MM = 183
FIGURE_HEIGHT_MM = 247
OUTPUT_DPI = 300


def add_image(ax, filename, letter=None):
    image_path = INPUT_DIR / filename
    if not image_path.is_file():
        raise FileNotFoundError(f"Plot image not found: {image_path}")

    max_size = (
        math.ceil(ax.get_window_extent().width),
        math.ceil(ax.get_window_extent().height),
    )
    with Image.open(image_path) as source:
        image = source.convert("RGB")
        image.thumbnail(max_size, Image.Resampling.LANCZOS)
        image = image.copy()

    ax.imshow(image)
    ax.set_axis_off()

    if letter is not None:
        ax.text(
            0.01,
            0.98,
            f"{letter})",
            transform=ax.transAxes,
            fontsize=6,
            fontweight="bold",
            ha="left",
            va="top",
            color="black",
        )


def main():
    fig = plt.figure(
        figsize=(FIGURE_WIDTH_MM / 25.4, FIGURE_HEIGHT_MM / 25.4),
        facecolor="white",
    )
    grid = GridSpec(
        nrows=5,
        ncols=6,
        figure=fig,
        height_ratios=[0.8, 1.3, 1, 1, 1],
        hspace=0.02,
        wspace=0.02,
    )
    fig.subplots_adjust(
        left=0.015,
        right=0.985,
        top=0.99,
        bottom=0.01,
    )
    panels = [
        (grid[0, :], "02_paper_citation_colors.png", None),
        (grid[1, :3], "01_peptide_by_datasource.png", "a"),
        (grid[1, 3:], "03_detailed_peptide_by_datasource.png", "b"),
        (grid[2, :3], "05_annotation_score_relative_abundance.png", "c"),
        (grid[2, 3:], "04_orf_type_relative_abundance.png", "d"),
        (grid[3, :3], "07_aa_orf_length_histogram_stacked.png", "e"),
        (grid[3, 3:], "12_amino_acid_distribution_stacked.png", "f"),
        (grid[4, :2], "08_start_codon_nested_pie.png", "g"),
        (grid[4, 2:4], "09_chothani_start_codon_nested_pie.png", "h"),
        (grid[4, 4:], "11_paper_citation_overlap_heatmap.png", "i"),
    ]

    for location, filename, letter in panels:
        add_image(fig.add_subplot(location), filename, letter)

    fig.savefig(
        OUTPUT_FILE,
        dpi=OUTPUT_DPI,
        format="jpeg",
        facecolor="white",
        pil_kwargs={"quality": 95},
    )
    plt.close(fig)
    print(f"Combined figure saved to: {OUTPUT_FILE}")


if __name__ == "__main__":
    main()
