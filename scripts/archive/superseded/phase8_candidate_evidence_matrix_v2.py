#!/usr/bin/env python3

"""
Phase 8.1.8
Candidate-Level Evidence Matrix — v2

Purpose:
    Assemble the five predefined Phase 8 evidence domains for the
    seven a priori candidate genes.

Evidence domains:
    1. Direct fertility genetic evidence
       - Systematic review: AFC, CI, DO
       - GWAS: AFC, CI, DO
    2. Functional variant evidence
    3. Functional/pathway evidence
    4. Expression evidence
    5. Network evidence

Important:
    This script constructs the evidence matrix only.
    It does NOT assign domain scores, weights, rankings, or
    final candidate prioritisation.

    CTFS is excluded from the Phase 8 integration framework.

    Functional/pathway annotation counts are descriptive and are not
    treated as independent evidence streams.

    Expression evidence is supporting evidence because GSE74076 uses
    fertility-group status rather than AFC, CI, or DO.

    Network topology is retained descriptively and is not converted
    into a hub-based candidate ranking.
"""

from pathlib import Path
import pandas as pd


# ---------------------------------------------------------------------
# Paths
# ---------------------------------------------------------------------

BASE = Path("12_candidate_gene_characterization")
NETWORK = Path("13_network_analysis")

OUTPUT_DIR = BASE / "phase8_candidate_evidence_matrix_v2"
OUTPUT_DIR.mkdir(parents=True, exist_ok=True)


# ---------------------------------------------------------------------
# Expected candidate genes
# ---------------------------------------------------------------------

EXPECTED_GENES = [
    "GDF9",
    "BMP15",
    "FSHR",
    "LHCGR",
    "AMH",
    "ESR1",
    "IGF1",
]


# ---------------------------------------------------------------------
# Input files
# ---------------------------------------------------------------------

REVIEW_FILE = (
    BASE
    / "phase8_candidate_level_evidence"
    / "candidate_level_review_summary.csv"
)

GWAS_FILE = BASE / "candidate_gene_integrated_gwas_evidence.csv"

FUNCTIONAL_FILE = (
    BASE
    / "phase8_functional_variant_domain"
    / "phase8_functional_variant_domain_summary.csv"
)

PATHWAY_FILE = (
    BASE
    / "functional_convergence"
    / "candidate_gene_functional_participation_summary.csv"
)

PRIMARY_FILE = (
    BASE / "GSE74076_candidate_genes_formal_primary_results.csv"
)

CL_FILE = (
    BASE / "GSE74076_candidate_genes_formal_Corpus_luteum_results.csv"
)

ENDOMETRIUM_FILE = (
    BASE / "GSE74076_candidate_genes_formal_Endometrium_results.csv"
)

INTERACTION_FILE = (
    BASE / "GSE74076_candidate_genes_formal_interaction_results.csv"
)

NETWORK_SUMMARY_FILE = (
    NETWORK
    / "first_order_interactors"
    / "first_order_interactor_candidate_summary_score400.csv"
)

NETWORK_TOPOLOGY_FILE = (
    NETWORK
    / "topology"
    / "network_topology_node_metrics_score400.csv"
)

CANDIDATE_NETWORK_FILE = (
    NETWORK
    / "candidate_only"
    / "candidate_only_physical_network_score400.csv"
)


# ---------------------------------------------------------------------
# Helper functions
# ---------------------------------------------------------------------

def require_columns(df, columns, label):
    missing = [column for column in columns if column not in df.columns]

    if missing:
        raise ValueError(
            f"{label}: missing required columns: {missing}"
        )


def validate_genes(df, column, label):
    observed = sorted(df[column].dropna().unique())

    if observed != sorted(EXPECTED_GENES):
        raise ValueError(
            f"{label}: candidate-gene set mismatch.\n"
            f"Expected: {sorted(EXPECTED_GENES)}\n"
            f"Observed: {observed}"
        )


# ---------------------------------------------------------------------
# Load data
# ---------------------------------------------------------------------

review = pd.read_csv(REVIEW_FILE)
gwas = pd.read_csv(GWAS_FILE)
functional = pd.read_csv(FUNCTIONAL_FILE)
pathway = pd.read_csv(PATHWAY_FILE)

primary = pd.read_csv(PRIMARY_FILE)
cl = pd.read_csv(CL_FILE)
endometrium = pd.read_csv(ENDOMETRIUM_FILE)
interaction = pd.read_csv(INTERACTION_FILE)

network_summary = pd.read_csv(NETWORK_SUMMARY_FILE)
network_topology = pd.read_csv(NETWORK_TOPOLOGY_FILE)
candidate_network = pd.read_csv(CANDIDATE_NETWORK_FILE)


# ---------------------------------------------------------------------
# Validate source schemas
# ---------------------------------------------------------------------

require_columns(
    review,
    [
        "Candidate_Gene",
        "Review_AFC_Studies",
        "Review_CI_Studies",
        "Review_DO_Studies",
        "Review_Total_Studies",
        "Review_Traits_Represented",
        "Review_Evidence_Status",
    ],
    "Systematic review",
)

require_columns(
    gwas,
    [
        "Candidate_Gene",
        "Direct_GWAS_Overlap_Records",
        "Direct_AFC_Records",
        "Direct_CI_Records",
        "Direct_DO_Records",
        "Broader_GWAS_Overlap_Records",
        "Broader_AFC_Records",
        "Broader_CI_Records",
        "Broader_DO_Records",
        "Total_GWAS_Overlap_Records",
        "GWAS_Evidence_Status",
    ],
    "GWAS",
)

require_columns(
    functional,
    [
        "Candidate_Gene",
        "Unique_Variant_IDs",
        "Unique_Functional_Variants",
        "Tier_1_to_3_Unique_Variants",
        "Functional_Variant_Fraction_Percent",
        "Tier_1_to_3_Fraction_Percent",
    ],
    "Functional variant",
)

require_columns(
    pathway,
    [
        "Candidate_Gene",
        "GO_Association_Count",
        "KEGG_Pathway_Association_Count",
        "Reactome_Pathway_Association_Count",
    ],
    "Functional/pathway",
)

for df, label in [
    (primary, "Primary expression"),
    (cl, "Corpus luteum expression"),
    (endometrium, "Endometrium expression"),
    (interaction, "Expression interaction"),
]:
    require_columns(
        df,
        ["Candidate_Gene", "logFC", "PValue", "FDR"],
        label,
    )

require_columns(
    network_summary,
    [
        "Candidate_Gene",
        "Unique_First_Order_Interactors",
        "Retained_Interactions",
    ],
    "Network summary",
)

require_columns(
    network_topology,
    [
        "Node_Type",
        "Candidate_Gene",
        "Degree",
        "Betweenness",
        "Component_ID",
        "Component_Size",
    ],
    "Network topology",
)

require_columns(
    candidate_network,
    ["Gene_1", "Gene_2"],
    "Candidate network",
)


# ---------------------------------------------------------------------
# Validate candidate gene sets
# ---------------------------------------------------------------------

validate_genes(review, "Candidate_Gene", "Systematic review")
validate_genes(gwas, "Candidate_Gene", "GWAS")
validate_genes(functional, "Candidate_Gene", "Functional variant")
validate_genes(pathway, "Candidate_Gene", "Functional/pathway")

for df, label in [
    (primary, "Primary expression"),
    (cl, "Corpus luteum expression"),
    (endometrium, "Endometrium expression"),
    (interaction, "Expression interaction"),
    (network_summary, "Network summary"),
]:
    validate_genes(df, "Candidate_Gene", label)


# ---------------------------------------------------------------------
# Direct fertility genetic domain
# ---------------------------------------------------------------------

review_domain = review[
    [
        "Candidate_Gene",
        "Review_AFC_Studies",
        "Review_CI_Studies",
        "Review_DO_Studies",
        "Review_Total_Studies",
        "Review_Traits_Represented",
        "Review_Evidence_Status",
    ]
].copy()


gwas_domain = gwas[
    [
        "Candidate_Gene",
        "Direct_GWAS_Overlap_Records",
        "Direct_AFC_Records",
        "Direct_CI_Records",
        "Direct_DO_Records",
        "Broader_GWAS_Overlap_Records",
        "Broader_AFC_Records",
        "Broader_CI_Records",
        "Broader_DO_Records",
        "Total_GWAS_Overlap_Records",
        "GWAS_Evidence_Status",
    ]
].copy()


direct_domain = review_domain.merge(
    gwas_domain,
    on="Candidate_Gene",
    how="left",
    validate="one_to_one",
)


# ---------------------------------------------------------------------
# Functional variant domain
# ---------------------------------------------------------------------

functional_domain = functional[
    [
        "Candidate_Gene",
        "Unique_Variant_IDs",
        "Unique_Functional_Variants",
        "Tier_1_to_3_Unique_Variants",
        "Functional_Variant_Fraction_Percent",
        "Tier_1_to_3_Fraction_Percent",
    ]
].copy()


# ---------------------------------------------------------------------
# Functional/pathway domain
# ---------------------------------------------------------------------

pathway_domain = pathway[
    [
        "Candidate_Gene",
        "GO_Association_Count",
        "KEGG_Pathway_Association_Count",
        "Reactome_Pathway_Association_Count",
    ]
].copy()

pathway_domain["Total_Pathway_Annotation_Associations"] = (
    pathway_domain["GO_Association_Count"]
    + pathway_domain["KEGG_Pathway_Association_Count"]
    + pathway_domain["Reactome_Pathway_Association_Count"]
)


# ---------------------------------------------------------------------
# Expression domain
# ---------------------------------------------------------------------

primary_e = primary[
    ["Candidate_Gene", "logFC", "PValue", "FDR"]
].rename(
    columns={
        "logFC": "Primary_logFC",
        "PValue": "Primary_PValue",
        "FDR": "Primary_FDR",
    }
)

cl_e = cl[
    ["Candidate_Gene", "logFC", "PValue", "FDR"]
].rename(
    columns={
        "logFC": "CL_logFC",
        "PValue": "CL_PValue",
        "FDR": "CL_FDR",
    }
)

endo_e = endometrium[
    ["Candidate_Gene", "logFC", "PValue", "FDR"]
].rename(
    columns={
        "logFC": "Endometrium_logFC",
        "PValue": "Endometrium_PValue",
        "FDR": "Endometrium_FDR",
    }
)

interaction_e = interaction[
    ["Candidate_Gene", "logFC", "PValue", "FDR"]
].rename(
    columns={
        "logFC": "Interaction_logFC",
        "PValue": "Interaction_PValue",
        "FDR": "Interaction_FDR",
    }
)

expression_domain = primary_e.copy()

for df in [cl_e, endo_e, interaction_e]:
    expression_domain = expression_domain.merge(
        df,
        on="Candidate_Gene",
        how="left",
        validate="one_to_one",
    )


# ---------------------------------------------------------------------
# Network domain
# ---------------------------------------------------------------------

candidate_topology = network_topology[
    network_topology["Node_Type"].eq("Candidate")
].copy()

candidate_topology = candidate_topology[
    [
        "Candidate_Gene",
        "Degree",
        "Betweenness",
        "Component_ID",
        "Component_Size",
    ]
].copy()

network_domain = network_summary[
    [
        "Candidate_Gene",
        "Unique_First_Order_Interactors",
        "Retained_Interactions",
    ]
].copy()

network_domain = network_domain.merge(
    candidate_topology,
    on="Candidate_Gene",
    how="left",
    validate="one_to_one",
)


candidate_edge_counts = []

for gene in EXPECTED_GENES:

    count = (
        (
            candidate_network["Gene_1"].eq(gene)
            | candidate_network["Gene_2"].eq(gene)
        )
        .sum()
    )

    candidate_edge_counts.append(
        {
            "Candidate_Gene": gene,
            "Candidate_Candidate_Edge_Count": int(count),
        }
    )

candidate_edge_counts = pd.DataFrame(candidate_edge_counts)

network_domain = network_domain.merge(
    candidate_edge_counts,
    on="Candidate_Gene",
    how="left",
    validate="one_to_one",
)


# ---------------------------------------------------------------------
# Assemble complete evidence matrix
# ---------------------------------------------------------------------

matrix = pd.DataFrame(
    {"Candidate_Gene": EXPECTED_GENES}
)

for domain in [
    direct_domain,
    functional_domain,
    pathway_domain,
    expression_domain,
    network_domain,
]:

    matrix = matrix.merge(
        domain,
        on="Candidate_Gene",
        how="left",
        validate="one_to_one",
    )


# ---------------------------------------------------------------------
# Evidence presence indicators
# ---------------------------------------------------------------------

matrix["Direct_Fertility_Evidence_Present"] = (
    (matrix["Review_Total_Studies"] > 0)
    | (matrix["Total_GWAS_Overlap_Records"] > 0)
)

matrix["Functional_Variant_Evidence_Present"] = (
    matrix["Unique_Functional_Variants"] > 0
)

matrix["Functional_Pathway_Evidence_Present"] = (
    (
        matrix["GO_Association_Count"]
        + matrix["KEGG_Pathway_Association_Count"]
        + matrix["Reactome_Pathway_Association_Count"]
    ) > 0
)

matrix["Expression_Evidence_Present"] = (
    matrix[
        [
            "Primary_FDR",
            "CL_FDR",
            "Endometrium_FDR",
            "Interaction_FDR",
        ]
    ]
    .notna()
    .any(axis=1)
)

matrix["Network_Evidence_Present"] = (
    matrix["Retained_Interactions"] > 0
)


# ---------------------------------------------------------------------
# QC
# ---------------------------------------------------------------------

qc = []


def add_qc(check, expected, observed, status):

    qc.append(
        {
            "QC_Check": check,
            "Expected": expected,
            "Observed": observed,
            "Status": status,
        }
    )


# Candidate count
add_qc(
    "Candidate genes",
    7,
    matrix["Candidate_Gene"].nunique(),
    "PASS"
    if matrix["Candidate_Gene"].nunique() == 7
    else "FAIL",
)


# One row per candidate
duplicate_candidates = int(
    matrix["Candidate_Gene"].duplicated().sum()
)

add_qc(
    "Duplicate candidate rows",
    0,
    duplicate_candidates,
    "PASS"
    if duplicate_candidates == 0
    else "FAIL",
)


# Review study counts
review_total = int(
    review["Review_Total_Studies"].sum()
)

matrix_review_total = int(
    matrix["Review_Total_Studies"].sum()
)

add_qc(
    "Systematic review study-count transfer",
    review_total,
    matrix_review_total,
    "PASS"
    if review_total == matrix_review_total
    else "FAIL",
)


# CTFS must not appear in matrix
ctfs_columns = [
    column
    for column in matrix.columns
    if "CTFS" in column.upper()
]

add_qc(
    "CTFS columns in Phase 8 matrix",
    0,
    len(ctfs_columns),
    "PASS"
    if len(ctfs_columns) == 0
    else "FAIL",
)


# Direct review evidence consistency
review_genes = set(review["Candidate_Gene"])
matrix_genes = set(matrix["Candidate_Gene"])

add_qc(
    "Review candidate-gene set consistency",
    7,
    len(review_genes.intersection(matrix_genes)),
    "PASS"
    if review_genes == matrix_genes
    else "FAIL",
)


# GWAS overlap remains zero
gwas_overlap_total = int(
    matrix["Total_GWAS_Overlap_Records"].sum()
)

add_qc(
    "Total candidate-gene GWAS overlaps",
    0,
    gwas_overlap_total,
    "PASS"
    if gwas_overlap_total == 0
    else "REVIEW",
)


# Functional variants
functional_total = int(
    matrix["Unique_Functional_Variants"].sum()
)

add_qc(
    "Total unique functional variants",
    603,
    functional_total,
    "PASS"
    if functional_total == 603
    else "FAIL",
)


# Network retained interactions
network_total = int(
    matrix["Retained_Interactions"].sum()
)

add_qc(
    "Total retained network interactions",
    237,
    network_total,
    "PASS"
    if network_total == 237
    else "FAIL",
)


# No score columns
score_columns = [
    column
    for column in matrix.columns
    if (
        "Score" in column
        or "Weight" in column
        or "Rank" in column
    )
]

add_qc(
    "Prioritisation score/rank/weight columns",
    0,
    len(score_columns),
    "PASS"
    if len(score_columns) == 0
    else "FAIL",
)


# ---------------------------------------------------------------------
# Save outputs
# ---------------------------------------------------------------------

matrix_output = (
    OUTPUT_DIR
    / "phase8_candidate_evidence_matrix_v2.csv"
)

qc_output = (
    OUTPUT_DIR
    / "phase8_candidate_evidence_matrix_v2_qc.csv"
)

matrix.to_csv(matrix_output, index=False)
pd.DataFrame(qc).to_csv(qc_output, index=False)


# ---------------------------------------------------------------------
# Final report
# ---------------------------------------------------------------------

print("=" * 75)
print("PHASE 8.1.8 — CANDIDATE-LEVEL EVIDENCE MATRIX v2")
print("=" * 75)

print()
print("Candidate-level systematic review evidence:")
print(
    "  AFC:",
    int(matrix["Review_AFC_Studies"].sum())
)
print(
    "  CI:",
    int(matrix["Review_CI_Studies"].sum())
)
print(
    "  DO:",
    int(matrix["Review_DO_Studies"].sum())
)
print(
    "  Total unique review studies:",
    int(matrix["Review_Total_Studies"].sum())
)

print()
print("GWAS candidate-gene overlaps:")
print(
    "  Total:",
    int(matrix["Total_GWAS_Overlap_Records"].sum())
)

print()
print("CTFS columns:")
print(
    "  ",
    ctfs_columns if ctfs_columns else "None"
)

print()
print("Prioritisation score/rank/weight columns:")
print(
    "  ",
    score_columns if score_columns else "None"
)

print()
print("=" * 75)
print("CANDIDATE-LEVEL MATRIX")
print("=" * 75)

print()
print(matrix.to_string(index=False))

print()
print("=" * 75)
print("QC")
print("=" * 75)

print()
print(pd.DataFrame(qc).to_string(index=False))

print()
print("Matrix saved to:")
print(matrix_output)

print()
print("QC saved to:")
print(qc_output)

print()
print("=" * 75)

if (pd.DataFrame(qc)["Status"] == "PASS").all():
    print("PHASE 8.1.8 MATRIX v2 QC — PASS")
else:
    print("PHASE 8.1.8 MATRIX v2 QC — REVIEW REQUIRED")

print("=" * 75)
