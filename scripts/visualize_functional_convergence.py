#!/usr/bin/env python3

from pathlib import Path
from itertools import combinations

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from matplotlib.colors import ListedColormap, BoundaryNorm
from matplotlib.patches import Patch


# ============================================================
# Functional Convergence Visualisation
# Phase 5.4.5
#
# Purpose:
# Create publication-ready visualisations from the FINALIZED
# functional convergence datasets.
#
# This script does NOT perform:
# - GO annotation
# - KEGG annotation
# - Reactome annotation
# - enrichment analysis
# - statistical testing
# - gene ranking
# - clustering
#
# It only visualises already completed descriptive analyses.
# ============================================================


# ============================================================
# PROJECT PATHS
# ============================================================

BASE = (
    Path.home()
    / "Msc_Bioinformatics/notebooks/thesis/Phase4_Bioinformatics"
)

OUTPUT_DIR = (
    BASE
    / "12_candidate_gene_characterization/functional_convergence"
)

QC_DIR = (
    BASE
    / "10_quality_control/functional_convergence"
)


# ============================================================
# FINAL INPUT DATASETS
# ============================================================

GO_FILE = (
    BASE
    / "12_candidate_gene_characterization/go_characterization/"
    / "candidate_gene_go_annotations_final.csv"
)

KEGG_FILE = (
    BASE
    / "12_candidate_gene_characterization/pathway_characterization/"
    / "candidate_gene_kegg_pathways.csv"
)

REACTOME_FILE = (
    BASE
    / "12_candidate_gene_characterization/pathway_characterization/"
    / "reactome/candidate_gene_reactome_pathways.csv"
)


# ============================================================
# EXPECTED CANDIDATE GENES
# ============================================================

GENES = [
    "GDF9",
    "BMP15",
    "FSHR",
    "LHCGR",
    "AMH",
    "ESR1",
    "IGF1",
]

EXPECTED_GENES = set(GENES)

# Reactome does not contain GDF9.
# This is the documented database coverage/mapping limitation.
EXPECTED_REACTOME_GENES = EXPECTED_GENES - {"GDF9"}


# ============================================================
# EXPECTED FINAL RECORD COUNTS
# ============================================================

EXPECTED_GO_RECORDS = 191
EXPECTED_KEGG_RECORDS = 61
EXPECTED_REACTOME_RECORDS = 65

EXPECTED_GO_SHARED = 22
EXPECTED_KEGG_SHARED = 10
EXPECTED_REACTOME_SHARED = 11


# ============================================================
# VISUAL SETTINGS
# ============================================================

PRESENT_COLOUR = "#2166AC"
ABSENT_COLOUR = "#F2F2F2"

BINARY_CMAP = ListedColormap(
    [
        ABSENT_COLOUR,
        PRESENT_COLOUR,
    ]
)

BINARY_NORM = BoundaryNorm(
    [-0.5, 0.5, 1.5],
    BINARY_CMAP.N
)


# ============================================================
# GENERAL VALIDATION FUNCTIONS
# ============================================================

def require_file(path, description):
    """Confirm that an expected input file exists."""

    if not path.exists():
        raise FileNotFoundError(
            f"{description} not found:\n{path}"
        )


def require_columns(df, columns, dataset_name):
    """Confirm that required columns exist."""

    missing = [
        column
        for column in columns
        if column not in df.columns
    ]

    if missing:
        raise ValueError(
            f"{dataset_name}: missing required columns: {missing}"
        )


def clean_text(df, columns):
    """Strip whitespace from selected text columns."""

    for column in columns:
        df[column] = (
            df[column]
            .astype(str)
            .str.strip()
        )

    return df


def validate_gene_set(
    observed,
    expected,
    dataset_name
):
    """Validate expected gene representation."""

    observed_set = set(observed)

    missing = expected - observed_set
    unexpected = observed_set - EXPECTED_GENES

    if missing:
        raise ValueError(
            f"{dataset_name}: expected genes missing: "
            f"{sorted(missing)}"
        )

    if unexpected:
        raise ValueError(
            f"{dataset_name}: unexpected candidate genes found: "
            f"{sorted(unexpected)}"
        )


# ============================================================
# LOAD AND VALIDATE GO DATA
# ============================================================

def load_go():

    print("\n[1/6] Validating GO dataset...")

    require_file(
        GO_FILE,
        "Final GO annotation dataset"
    )

    go = pd.read_csv(GO_FILE)

    required_columns = [
        "Candidate_Gene",
        "Ensembl_Gene_ID",
        "GO_ID",
        "GO_Name",
        "GO_Namespace",
    ]

    require_columns(
        go,
        required_columns,
        "GO dataset"
    )

    go = go[required_columns].copy()

    go = clean_text(
        go,
        required_columns
    )

    go = go.drop_duplicates()

    validate_gene_set(
        go["Candidate_Gene"],
        EXPECTED_GENES,
        "GO dataset"
    )

    if len(go) != EXPECTED_GO_RECORDS:
        raise ValueError(
            "GO record count mismatch. "
            f"Observed {len(go)}, "
            f"expected {EXPECTED_GO_RECORDS}."
        )

    print(
        f"    PASS: {len(go)} GO records"
    )

    print(
        "    PASS: all 7 candidate genes represented"
    )

    return go


# ============================================================
# LOAD AND VALIDATE KEGG DATA
# ============================================================

def load_kegg():

    print("\n[2/6] Validating KEGG dataset...")

    require_file(
        KEGG_FILE,
        "Final KEGG pathway dataset"
    )

    kegg = pd.read_csv(KEGG_FILE)

    required_columns = [
        "Candidate_Gene",
        "Ensembl_Gene_ID",
        "KEGG_Pathway_ID",
        "KEGG_Pathway_Name",
    ]

    require_columns(
        kegg,
        required_columns,
        "KEGG dataset"
    )

    kegg = kegg[required_columns].copy()

    kegg = clean_text(
        kegg,
        required_columns
    )

    kegg = kegg.drop_duplicates()

    validate_gene_set(
        kegg["Candidate_Gene"],
        EXPECTED_GENES,
        "KEGG dataset"
    )

    if len(kegg) != EXPECTED_KEGG_RECORDS:
        raise ValueError(
            "KEGG record count mismatch. "
            f"Observed {len(kegg)}, "
            f"expected {EXPECTED_KEGG_RECORDS}."
        )

    print(
        f"    PASS: {len(kegg)} KEGG records"
    )

    print(
        "    PASS: all 7 candidate genes represented"
    )

    return kegg


# ============================================================
# LOAD AND VALIDATE REACTOME DATA
# ============================================================

def load_reactome():

    print("\n[3/6] Validating Reactome dataset...")

    require_file(
        REACTOME_FILE,
        "Final Reactome pathway dataset"
    )

    reactome = pd.read_csv(REACTOME_FILE)

    required_columns = [
        "Candidate_Gene",
        "Ensembl_Gene_ID",
        "Reactome_Pathway_ID",
        "Reactome_Pathway_Name",
    ]

    require_columns(
        reactome,
        required_columns,
        "Reactome dataset"
    )

    reactome = reactome[required_columns].copy()

    reactome = clean_text(
        reactome,
        required_columns
    )

    reactome = reactome.drop_duplicates()

    observed_genes = set(
        reactome["Candidate_Gene"]
    )

    if "GDF9" in observed_genes:
        raise ValueError(
            "Unexpected GDF9 Reactome mapping detected. "
            "The documented final dataset contains no GDF9 "
            "Reactome mapping."
        )

    validate_gene_set(
        observed_genes,
        EXPECTED_REACTOME_GENES,
        "Reactome dataset"
    )

    if len(reactome) != EXPECTED_REACTOME_RECORDS:
        raise ValueError(
            "Reactome record count mismatch. "
            f"Observed {len(reactome)}, "
            f"expected {EXPECTED_REACTOME_RECORDS}."
        )

    print(
        f"    PASS: {len(reactome)} Reactome records"
    )

    print(
        "    PASS: 6 mapped candidate genes represented"
    )

    print(
        "    INFO: GDF9 absence retained as the documented "
        "Reactome database coverage/mapping limitation"
    )

    return reactome


# ============================================================
# CREATE SHARED GO MATRIX
# ============================================================

def create_go_matrix(go):

    print("\n[4/6] Creating GO shared-term matrix...")

    summary = (
        go.groupby(
            [
                "GO_ID",
                "GO_Name",
                "GO_Namespace",
            ],
            as_index=False
        )
        .agg(
            Candidate_Gene_Count=(
                "Candidate_Gene",
                "nunique"
            ),
            Candidate_Genes=(
                "Candidate_Gene",
                lambda x: "; ".join(
                    sorted(set(x))
                )
            ),
        )
    )

    shared = (
        summary[
            summary["Candidate_Gene_Count"] >= 2
        ]
        .copy()
    )

    if len(shared) != EXPECTED_GO_SHARED:
        raise ValueError(
            "GO shared-term count mismatch. "
            f"Observed {len(shared)}, "
            f"expected {EXPECTED_GO_SHARED}."
        )

    matrix = pd.DataFrame(
        0,
        index=shared["GO_Name"],
        columns=GENES,
        dtype=int
    )

    for _, row in shared.iterrows():

        genes = [
            gene.strip()
            for gene in row["Candidate_Genes"].split(";")
        ]

        for gene in genes:

            if gene not in GENES:
                raise ValueError(
                    f"Unexpected gene in GO shared term: {gene}"
                )

            matrix.loc[
                row["GO_Name"],
                gene
            ] = 1

    # Preserve deterministic ordering by GO identifier.
    ordered_names = (
        shared.sort_values("GO_ID")
        ["GO_Name"]
        .tolist()
    )

    matrix = matrix.loc[
        ordered_names
    ]

    return matrix, shared


# ============================================================
# CREATE SHARED KEGG MATRIX
# ============================================================

def create_kegg_matrix(kegg):

    print("\n    Creating KEGG shared-pathway matrix...")

    summary = (
        kegg.groupby(
            [
                "KEGG_Pathway_ID",
                "KEGG_Pathway_Name",
            ],
            as_index=False
        )
        .agg(
            Candidate_Gene_Count=(
                "Candidate_Gene",
                "nunique"
            ),
            Candidate_Genes=(
                "Candidate_Gene",
                lambda x: "; ".join(
                    sorted(set(x))
                )
            ),
        )
    )

    shared = (
        summary[
            summary["Candidate_Gene_Count"] >= 2
        ]
        .copy()
    )

    if len(shared) != EXPECTED_KEGG_SHARED:
        raise ValueError(
            "KEGG shared-pathway count mismatch. "
            f"Observed {len(shared)}, "
            f"expected {EXPECTED_KEGG_SHARED}."
        )

    matrix = pd.DataFrame(
        0,
        index=shared["KEGG_Pathway_Name"],
        columns=GENES,
        dtype=int
    )

    for _, row in shared.iterrows():

        genes = [
            gene.strip()
            for gene in row["Candidate_Genes"].split(";")
        ]

        for gene in genes:

            if gene not in GENES:
                raise ValueError(
                    f"Unexpected gene in KEGG shared pathway: "
                    f"{gene}"
                )

            matrix.loc[
                row["KEGG_Pathway_Name"],
                gene
            ] = 1

    ordered_names = (
        shared.sort_values("KEGG_Pathway_ID")
        ["KEGG_Pathway_Name"]
        .tolist()
    )

    matrix = matrix.loc[
        ordered_names
    ]

    return matrix, shared


# ============================================================
# CREATE SHARED REACTOME MATRIX
# ============================================================

def create_reactome_matrix(reactome):

    print("\n    Creating Reactome shared-pathway matrix...")

    summary = (
        reactome.groupby(
            [
                "Reactome_Pathway_ID",
                "Reactome_Pathway_Name",
            ],
            as_index=False
        )
        .agg(
            Candidate_Gene_Count=(
                "Candidate_Gene",
                "nunique"
            ),
            Candidate_Genes=(
                "Candidate_Gene",
                lambda x: "; ".join(
                    sorted(set(x))
                )
            ),
        )
    )

    shared = (
        summary[
            summary["Candidate_Gene_Count"] >= 2
        ]
        .copy()
    )

    if len(shared) != EXPECTED_REACTOME_SHARED:
        raise ValueError(
            "Reactome shared-pathway count mismatch. "
            f"Observed {len(shared)}, "
            f"expected {EXPECTED_REACTOME_SHARED}."
        )

    matrix = pd.DataFrame(
        0,
        index=shared["Reactome_Pathway_Name"],
        columns=GENES,
        dtype=int
    )

    for _, row in shared.iterrows():

        genes = [
            gene.strip()
            for gene in row["Candidate_Genes"].split(";")
        ]

        for gene in genes:

            if gene not in GENES:
                raise ValueError(
                    f"Unexpected gene in Reactome shared pathway: "
                    f"{gene}"
                )

            matrix.loc[
                row["Reactome_Pathway_Name"],
                gene
            ] = 1

    ordered_names = (
        shared.sort_values("Reactome_Pathway_ID")
        ["Reactome_Pathway_Name"]
        .tolist()
    )

    matrix = matrix.loc[
        ordered_names
    ]

    return matrix, shared


# ============================================================
# DRAW BINARY HEATMAP
# ============================================================

def draw_binary_heatmap(
    ax,
    matrix,
    title,
    y_label,
    y_fontsize=10,
    x_fontsize=10,
    title_fontsize=12
):
    """
    Draw a binary gene-by-annotation heatmap.

    0 = annotation absent
    1 = annotation present
    """

    import textwrap

    values = matrix.values

    ax.imshow(
        values,
        aspect="auto",
        interpolation="nearest",
        cmap=BINARY_CMAP,
        norm=BINARY_NORM
    )

    ax.set_title(
        title,
        fontsize=title_fontsize,
        fontweight="bold",
        pad=8
    )

    ax.set_xticks(
        np.arange(len(matrix.columns))
    )

    ax.set_xticklabels(
        matrix.columns,
        rotation=45,
        ha="right",
        fontsize=x_fontsize
    )

    ax.set_yticks(
        np.arange(len(matrix.index))
    )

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

    ax.set_xlabel(
        "Candidate gene",
        fontsize=10,
        labelpad=5
    )

    ax.set_ylabel(
        y_label,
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


    # Thin white boundaries between binary cells.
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

    # Keep the plot frame visible but unobtrusive.
    for spine in ax.spines.values():
        spine.set_linewidth(0.8)


# ============================================================
# FIGURE 1
# THREE PANEL FUNCTIONAL CONVERGENCE HEATMAP
# ============================================================

def create_figure_1(
    go_matrix,
    kegg_matrix,
    reactome_matrix
):

    print("\n[5/6] Creating Figure 1...")

    # Use a presentation-only copy of the KEGG matrix.
    # The underlying KEGG dataset remains unchanged.
    kegg_plot_matrix = kegg_matrix.copy()

    kegg_plot_matrix.index = (
        kegg_plot_matrix.index
        .astype(str)
        .str.replace(
            r"\s*-\s*Bos taurus \(cow\)$",
            "",
            regex=True
        )
    )

    # A4 portrait dimensions in inches.
    fig = plt.figure(
        figsize=(8.27, 11.69),
        facecolor="white"
    )

    grid = fig.add_gridspec(
        2,
        2,
        height_ratios=[1.65, 1.0],
        width_ratios=[1, 1],
        hspace=0.55,
        wspace=0.18,
        left=0.22,
        right=0.98,
        top=0.91,
        bottom=0.12
    )

    ax_go = fig.add_subplot(
        grid[0, :]
    )

    ax_kegg = fig.add_subplot(
        grid[1, 0]
    )

    ax_reactome = fig.add_subplot(
        grid[1, 1]
    )

    draw_binary_heatmap(
        ax_go,
        go_matrix,
        "A. Shared Gene Ontology terms",
        "Shared annotation",
        y_fontsize=9,
        x_fontsize=10,
        title_fontsize=12
    )

    draw_binary_heatmap(
        ax_kegg,
        kegg_plot_matrix,
        "B. Shared KEGG pathways",
        "Shared annotation",
        y_fontsize=10,
        x_fontsize=9,
        title_fontsize=11
    )

    draw_binary_heatmap(
        ax_reactome,
        reactome_matrix,
        "C. Shared Reactome pathways",
        "Shared annotation",
        y_fontsize=9,
        x_fontsize=9,
        title_fontsize=11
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
        ),
    ]

    fig.legend(
        handles=legend_elements,
        loc="lower center",
        ncol=2,
        bbox_to_anchor=(0.5, 0.035),
        frameon=False,
        fontsize=10
    )

    fig.suptitle(
        "Functional convergence of candidate genes "
        "across annotation resources",
        fontsize=14,
        fontweight="bold",
        y=0.965
    )

    output_file = (
        OUTPUT_DIR
        / "figure1_functional_convergence_heatmap.png"
    )

    fig.savefig(
        output_file,
        dpi=300,
        bbox_inches="tight",
        facecolor="white"
    )

    plt.close(fig)

    print(
        f"    Saved: {output_file}"
    )

    return output_file


# ============================================================
# CREATE CROSS DATABASE GENE PAIR DATA
# ============================================================

def pair_recurrence_from_shared(
    shared,
    gene_column="Candidate_Genes"
):
    """
    Identify candidate gene pairs that co-occur within
    at least one shared annotation/pathway.
    """

    pairs = set()

    for genes_text in shared[gene_column]:

        genes = [
            gene.strip()
            for gene in genes_text.split(";")
            if gene.strip()
        ]

        genes = sorted(set(genes))

        for pair in combinations(genes, 2):

            pairs.add(pair)

    return pairs


def create_pair_recurrence_table(
    go_shared,
    kegg_shared,
    reactome_shared
):

    go_pairs = pair_recurrence_from_shared(
        go_shared
    )

    kegg_pairs = pair_recurrence_from_shared(
        kegg_shared
    )

    reactome_pairs = pair_recurrence_from_shared(
        reactome_shared
    )

    all_pairs = (
        go_pairs
        | kegg_pairs
        | reactome_pairs
    )

    records = []

    for pair in sorted(all_pairs):

        go_present = int(
            pair in go_pairs
        )

        kegg_present = int(
            pair in kegg_pairs
        )

        reactome_present = int(
            pair in reactome_pairs
        )

        database_count = (
            go_present
            + kegg_present
            + reactome_present
        )

        records.append(
            {
                "gene_pair": (
                    f"{pair[0]} + {pair[1]}"
                ),
                "GO": go_present,
                "KEGG": kegg_present,
                "Reactome": reactome_present,
                "database_count": database_count,
            }
        )

    pair_table = pd.DataFrame(records)

    # Retain only gene pairs recurring across at least
    # two annotation databases.
    pair_table = pair_table[
        pair_table["database_count"] >= 2
    ].copy()

    pair_table = (
        pair_table
        .sort_values(
            [
                "database_count",
                "gene_pair",
            ],
            ascending=[
                False,
                True,
            ]
        )
        .reset_index(drop=True)
    )

    if len(pair_table) != 16:
        raise ValueError(
            "Cross-database recurring gene pair count mismatch. "
            f"Observed {len(pair_table)}, expected 16."
        )

    return pair_table


# ============================================================
# FIGURE 2
# CROSS DATABASE GENE PAIR RECURRENCE
# ============================================================

def create_figure_2(pair_table):

    print("\n    Creating Figure 2...")

    pair_matrix = pair_table[
        [
            "gene_pair",
            "GO",
            "KEGG",
            "Reactome",
        ]
    ].copy()

    pair_matrix = pair_matrix.set_index(
        "gene_pair"
    )

    fig_height = max(
        5,
        0.48 * len(pair_matrix)
    )

    fig, ax = plt.subplots(
        figsize=(9, fig_height)
    )

    values = pair_matrix[
        [
            "GO",
            "KEGG",
            "Reactome",
        ]
    ].values

    ax.imshow(
        values,
        aspect="auto",
        interpolation="nearest",
        cmap=BINARY_CMAP,
        norm=BINARY_NORM
    )

    ax.set_xticks(
        np.arange(3)
    )

    ax.set_xticklabels(
        [
            "GO",
            "KEGG",
            "Reactome",
        ],
        fontsize=10
    )

    ax.set_yticks(
        np.arange(len(pair_matrix))
    )

    ax.set_yticklabels(
        pair_matrix.index,
        fontsize=9
    )

    ax.set_xlabel(
        "Annotation resource",
        fontsize=10
    )

    ax.set_ylabel(
        "Candidate gene pair",
        fontsize=10
    )

    ax.set_title(
        "Cross database recurrence of candidate gene pairs",
        fontsize=14,
        fontweight="bold",
        pad=12
    )

    # White cell boundaries.
    ax.set_xticks(
        np.arange(
            -0.5,
            3,
            1
        ),
        minor=True
    )

    ax.set_yticks(
        np.arange(
            -0.5,
            len(pair_matrix),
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

    legend_elements = [

        Patch(
            facecolor=PRESENT_COLOUR,
            edgecolor="black",
            linewidth=0.6,
            label="Pair recurrence present (1)"
        ),

        Patch(
            facecolor=ABSENT_COLOUR,
            edgecolor="black",
            linewidth=0.6,
            label="Pair recurrence absent (0)"
        ),
    ]

    ax.legend(
        handles=legend_elements,
        loc="upper right",
        frameon=True,
        fontsize=9
    )

    fig.subplots_adjust(
        left=0.32,
        right=0.97,
        top=0.93,
        bottom=0.06
    )

    output_file = (
        OUTPUT_DIR
        / "figure2_cross_database_gene_pair_recurrence.png"
    )

    fig.savefig(
        output_file,
        dpi=300,
        bbox_inches="tight",
        facecolor="white"
    )

    plt.close(fig)

    print(
        f"    Saved: {output_file}"
    )

    return output_file


# ============================================================
# SAVE PLOTTING DATA
# ============================================================

def save_plotting_data(
    go_matrix,
    kegg_matrix,
    reactome_matrix,
    pair_table
):

    print("\n    Saving plotting data...")

    go_output = (
        OUTPUT_DIR
        / "figure1_panelA_GO_shared_matrix.csv"
    )

    kegg_output = (
        OUTPUT_DIR
        / "figure1_panelB_KEGG_shared_matrix.csv"
    )

    reactome_output = (
        OUTPUT_DIR
        / "figure1_panelC_Reactome_shared_matrix.csv"
    )

    pair_output = (
        OUTPUT_DIR
        / "figure2_cross_database_gene_pair_recurrence.csv"
    )

    go_matrix.to_csv(
        go_output,
        index_label="GO_Name"
    )

    kegg_matrix.to_csv(
        kegg_output,
        index_label="KEGG_Pathway_Name"
    )

    reactome_matrix.to_csv(
        reactome_output,
        index_label="Reactome_Pathway_Name"
    )

    pair_table.to_csv(
        pair_output,
        index=False
    )

    print(
        f"    Saved: {go_output}"
    )

    print(
        f"    Saved: {kegg_output}"
    )

    print(
        f"    Saved: {reactome_output}"
    )

    print(
        f"    Saved: {pair_output}"
    )


# ============================================================
# VISUALISATION QC
# ============================================================

def create_visualisation_qc(
    go,
    kegg,
    reactome,
    go_matrix,
    kegg_matrix,
    reactome_matrix,
    pair_table,
    figure1,
    figure2
):

    print("\n[6/6] Creating visualisation QC...")

    qc_records = []

    def add_qc(
        metric,
        observed,
        expected,
        status
    ):
        qc_records.append(
            {
                "Metric": metric,
                "Observed": observed,
                "Expected": expected,
                "Status": status,
            }
        )

    # --------------------------------------------------------
    # Input record counts
    # --------------------------------------------------------

    add_qc(
        "GO records",
        len(go),
        EXPECTED_GO_RECORDS,
        "PASS"
        if len(go) == EXPECTED_GO_RECORDS
        else "FAIL"
    )

    add_qc(
        "KEGG records",
        len(kegg),
        EXPECTED_KEGG_RECORDS,
        "PASS"
        if len(kegg) == EXPECTED_KEGG_RECORDS
        else "FAIL"
    )

    add_qc(
        "Reactome records",
        len(reactome),
        EXPECTED_REACTOME_RECORDS,
        "PASS"
        if len(reactome) == EXPECTED_REACTOME_RECORDS
        else "FAIL"
    )

    # --------------------------------------------------------
    # Shared matrix dimensions
    # --------------------------------------------------------

    add_qc(
        "GO shared terms",
        len(go_matrix),
        EXPECTED_GO_SHARED,
        "PASS"
        if len(go_matrix) == EXPECTED_GO_SHARED
        else "FAIL"
    )

    add_qc(
        "KEGG shared pathways",
        len(kegg_matrix),
        EXPECTED_KEGG_SHARED,
        "PASS"
        if len(kegg_matrix) == EXPECTED_KEGG_SHARED
        else "FAIL"
    )

    add_qc(
        "Reactome shared pathways",
        len(reactome_matrix),
        EXPECTED_REACTOME_SHARED,
        "PASS"
        if len(reactome_matrix) == EXPECTED_REACTOME_SHARED
        else "FAIL"
    )

    # --------------------------------------------------------
    # Candidate gene columns
    # --------------------------------------------------------

    for name, matrix in [
        ("GO", go_matrix),
        ("KEGG", kegg_matrix),
        ("Reactome", reactome_matrix),
    ]:

        observed_columns = list(
            matrix.columns
        )

        status = (
            "PASS"
            if observed_columns == GENES
            else "FAIL"
        )

        add_qc(
            f"{name} candidate gene columns",
            ",".join(observed_columns),
            ",".join(GENES),
            status
        )

    # --------------------------------------------------------
    # Binary matrix validation
    # --------------------------------------------------------

    for name, matrix in [
        ("GO", go_matrix),
        ("KEGG", kegg_matrix),
        ("Reactome", reactome_matrix),
    ]:

        unique_values = sorted(
            set(
                matrix.values.flatten()
            )
        )

        status = (
            "PASS"
            if unique_values == [0, 1]
            else "FAIL"
        )

        add_qc(
            f"{name} binary encoding",
            ",".join(
                str(value)
                for value in unique_values
            ),
            "0,1",
            status
        )

    # --------------------------------------------------------
    # Pair recurrence
    # --------------------------------------------------------

    add_qc(
        "Recurring candidate gene pairs",
        len(pair_table),
        16,
        "PASS"
        if len(pair_table) == 16
        else "REVIEW"
    )

    # --------------------------------------------------------
    # Figure files
    # --------------------------------------------------------

    add_qc(
        "Figure 1 file exists",
        int(figure1.exists()),
        1,
        "PASS"
        if figure1.exists()
        else "FAIL"
    )

    add_qc(
        "Figure 2 file exists",
        int(figure2.exists()),
        1,
        "PASS"
        if figure2.exists()
        else "FAIL"
    )

    qc = pd.DataFrame(
        qc_records
    )

    qc_file = (
        QC_DIR
        / "functional_visualization_qc.csv"
    )

    qc.to_csv(
        qc_file,
        index=False
    )

    print(
        f"    Saved: {qc_file}"
    )

    failed = qc[
        qc["Status"] == "FAIL"
    ]

    if len(failed) > 0:

        raise RuntimeError(
            "Visualisation QC contains FAIL results. "
            "Inspect functional_visualization_qc.csv."
        )

    return qc


# ============================================================
# MAIN
# ============================================================

def main():

    OUTPUT_DIR.mkdir(
        parents=True,
        exist_ok=True
    )

    QC_DIR.mkdir(
        parents=True,
        exist_ok=True
    )

    print("=" * 70)
    print(
        "FUNCTIONAL CONVERGENCE VISUALISATION"
    )
    print(
        "Phase 5.4.5"
    )
    print("=" * 70)

    print(
        "\nScientific scope:"
    )

    print(
        "Descriptive visualisation of completed "
        "GO, KEGG and Reactome convergence."
    )

    print(
        "No enrichment, ranking or clustering is performed."
    )

    # --------------------------------------------------------
    # Load final datasets
    # --------------------------------------------------------

    go = load_go()

    kegg = load_kegg()

    reactome = load_reactome()

    # --------------------------------------------------------
    # Create matrices
    # --------------------------------------------------------

    go_matrix, go_shared = create_go_matrix(
        go
    )

    kegg_matrix, kegg_shared = create_kegg_matrix(
        kegg
    )

    reactome_matrix, reactome_shared = (
        create_reactome_matrix(
            reactome
        )
    )

    print(
        "\n    Matrix dimensions:"
    )

    print(
        f"    GO: {go_matrix.shape[0]} × "
        f"{go_matrix.shape[1]}"
    )

    print(
        f"    KEGG: {kegg_matrix.shape[0]} × "
        f"{kegg_matrix.shape[1]}"
    )

    print(
        f"    Reactome: {reactome_matrix.shape[0]} × "
        f"{reactome_matrix.shape[1]}"
    )

    # --------------------------------------------------------
    # Figure 1
    # --------------------------------------------------------

    figure1 = create_figure_1(
        go_matrix,
        kegg_matrix,
        reactome_matrix
    )

    # --------------------------------------------------------
    # Cross database gene pair recurrence
    # --------------------------------------------------------

    pair_table = create_pair_recurrence_table(
        go_shared,
        kegg_shared,
        reactome_shared
    )

    print(
        "\n    Recurring candidate gene pairs:"
    )

    print(
        f"    {len(pair_table)} pairs"
    )

    # --------------------------------------------------------
    # Figure 2
    # --------------------------------------------------------

    figure2 = create_figure_2(
        pair_table
    )

    # --------------------------------------------------------
    # Save plotting data
    # --------------------------------------------------------

    save_plotting_data(
        go_matrix,
        kegg_matrix,
        reactome_matrix,
        pair_table
    )

    # --------------------------------------------------------
    # QC
    # --------------------------------------------------------

    qc = create_visualisation_qc(
        go,
        kegg,
        reactome,
        go_matrix,
        kegg_matrix,
        reactome_matrix,
        pair_table,
        figure1,
        figure2
    )

    print("\n" + "=" * 70)
    print(
        "VISUALISATION COMPLETE"
    )
    print("=" * 70)

    print(
        "\nFigure 1:"
    )

    print(
        figure1
    )

    print(
        "\nFigure 2:"
    )

    print(
        figure2
    )

    print(
        "\nQC:"
    )

    print(
        QC_DIR
        / "functional_visualization_qc.csv"
    )

    print(
        "\nNo underlying functional convergence analysis "
        "was rerun."
    )


if __name__ == "__main__":
    main()
