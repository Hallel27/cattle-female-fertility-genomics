from pathlib import Path

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from matplotlib.colors import ListedColormap, BoundaryNorm
from matplotlib.patches import Patch


# ============================================================
# PATHS
# ============================================================

BASE_DIR = Path(
    "."
)

OUTPUT_DIR = (
    BASE_DIR
    / "12_candidate_gene_characterization"
    / "functional_convergence"
)


# ============================================================
# INPUT FILES
# ============================================================

GO_FILE = (
    OUTPUT_DIR
    / "figure1_panelA_GO_shared_matrix.csv"
)

KEGG_FILE = (
    OUTPUT_DIR
    / "figure1_panelB_KEGG_shared_matrix.csv"
)

REACTOME_FILE = (
    OUTPUT_DIR
    / "figure1_panelC_Reactome_shared_matrix.csv"
)


# ============================================================
# HEATMAP APPEARANCE
# ============================================================

PRESENT_COLOUR = "#2C6DB2"
ABSENT_COLOUR = "#F2F2F2"

BINARY_CMAP = ListedColormap(
    [
        ABSENT_COLOUR,
        PRESENT_COLOUR
    ]
)

BINARY_NORM = BoundaryNorm(
    [
        -0.5,
        0.5,
        1.5
    ],
    BINARY_CMAP.N
)


# ============================================================
# LOAD MATRIX
# ============================================================

def load_matrix(file_path):

    matrix = pd.read_csv(
        file_path,
        index_col=0
    )

    matrix = matrix.apply(
        pd.to_numeric
    )

    expected_genes = [
        "GDF9",
        "BMP15",
        "FSHR",
        "LHCGR",
        "AMH",
        "ESR1",
        "IGF1"
    ]

    missing_genes = [
        gene
        for gene in expected_genes
        if gene not in matrix.columns
    ]

    if missing_genes:
        raise ValueError(
            f"Missing candidate genes in {file_path.name}: "
            f"{missing_genes}"
        )

    matrix = matrix[expected_genes]

    return matrix


# ============================================================
# DRAW HEATMAP
# ============================================================

def draw_final_heatmap(
    ax,
    matrix,
    title,
    y_fontsize=11,
    x_fontsize=11
):

    ax.imshow(
        matrix.values,
        aspect="auto",
        interpolation="nearest",
        cmap=BINARY_CMAP,
        norm=BINARY_NORM
    )

    ax.set_title(
        title,
        fontsize=15,
        fontweight="bold",
        pad=10
    )

    ax.set_xticks(
        np.arange(
            len(matrix.columns)
        )
    )

    ax.set_xticklabels(
        matrix.columns,
        rotation=45,
        ha="right",
        fontsize=x_fontsize
    )

    ax.set_yticks(
        np.arange(
            len(matrix.index)
        )
    )

    import textwrap

    wrapped_labels = [
        textwrap.fill(
            str(label),
            width=42
        )
        for label in matrix.index
    ]

    ax.set_yticklabels(
        wrapped_labels,
        fontsize=y_fontsize
    )

    # Deliberately no x-axis title.
    # The seven gene names already identify the columns.

    ax.set_ylabel(
        "Shared annotation",
        fontsize=10,
        labelpad=5
    )

    ax.set_xticks(
        np.arange(
            -0.5,
            len(matrix.columns),
            1
        ),
        minor=True
    )

    ax.set_yticks(
        np.arange(
            -0.5,
            len(matrix.index),
            1
        ),
        minor=True
    )

    ax.grid(
        which="minor",
        color="white",
        linestyle="-",
        linewidth=0.8
    )

    ax.tick_params(
        which="minor",
        bottom=False,
        left=False
    )

    for spine in ax.spines.values():
        spine.set_linewidth(0.8)


# ============================================================
# CREATE ONE FINAL FIGURE
# ============================================================

def create_single_figure(
    matrix,
    title,
    output_name,
    figsize
):

    fig, ax = plt.subplots(
        figsize=figsize,
        facecolor="white"
    )

    draw_final_heatmap(
        ax,
        matrix,
        title
    )

    legend_elements = [

        Patch(
            facecolor=PRESENT_COLOUR,
            edgecolor="black",
            linewidth=0.6,
            label="Annotation present (1)"
        ),

        Patch(
            facecolor=ABSENT_COLOUR,
            edgecolor="black",
            linewidth=0.6,
     label="Annotation absent (0)"
        )
    ]

    fig.legend(
        handles=legend_elements,
        loc="lower center",
        ncol=2,
        bbox_to_anchor=(0.5, 0.025),
        frameon=False,
        fontsize=11
    )

    fig.subplots_adjust(
        left=0.32,
        right=0.98,
        top=0.93,
        bottom=0.12
    )

    output_file = OUTPUT_DIR / output_name

    fig.savefig(
        output_file,
        dpi=300,
        bbox_inches="tight",
        facecolor="white"
    )

    plt.close(fig)

    print(
        f"Saved: {output_file}"
    )


# ============================================================
# MAIN
# =====================================================

def main():

    print("=" * 70)
    print("FINAL FUNCTIONAL CONVERGENCE FIGURES")
    print("=" * 70)

    print("\nLoading existing plotting matrices...")

    go_matrix = load_matrix(
        GO_FILE
    )

    kegg_matrix = load_matrix(
        KEGG_FILE
    )

    reactome_matrix = load_matrix(
        REACTOME_FILE
    )

    print(
        f"GO matrix: {go_matrix.shape[0]} x {go_matrix.shape[1]}"
    )

    print(
        f"KEGG matrix: {kegg_matrix.shape[0]} × {kegg_matrix.shape[1]}"
    )

    print(
        f"Reactome matrix: "
        f"{reactome_matrix.shape[0]} × "
        f"{reactome_matrix.shape[1]}"
    )

    # Presentation-only removal of the KEGG species suffix.
    kegg_matrix = kegg_matrix.copy()

    kegg_matrix.index = (
        kegg_matrix.index
        .astype(str)
        .str.replace(
            r"\s*-\s*Bos taurus \(cow\)$",
     "",
            regex=True
        )
    )

    print("\nCreating final Figure 1 panels...")

    create_single_figure(
        go_matrix,
        "A. Shared Gene Ontology terms",
        "figure1A_GO_shared_terms_final.png",
        (10, 11)
    )

    create_single_figure(
        kegg_matrix,
        "B. Shared KEGG pathways",
        "figure1B_KEGG_shared_pathways_final.png",
        (10, 8)
    )

    create_single_figure(
        reactome_matrix,
        "C. Shared Reactome pathways",
        "figure1C_Reactome_shared_pathways_final.png",
        (10, 8)
    )

    print("=" * 70)
    print("FINAL FIGURE CREATION COMPLETE")
    print("=" * 70)


if __name__ == "__main__":
    main()
