#!/usr/bin/env python3

"""
Phase 8.1.8
Candidate-Level Evidence Matrix

Purpose:
    Assemble the five predefined Phase 8 evidence domains for the
    seven a priori candidate genes.

Evidence domains:
    1. Direct fertility genetic evidence
    2. Functional variant evidence
    3. Functional/pathway evidence
    4. Expression evidence
    5. Network evidence

Important:
    This script constructs the evidence matrix only.
    It does NOT assign final candidate rankings or final domain scores.

    Direct fertility traits remain separated as AFC, CI, and DO.
    CTFS is excluded from the Phase 8 integration domain.
    Historical CTFS data remain in upstream source files.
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

OUTPUT_DIR = BASE / "phase8_candidate_evidence_matrix"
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

GWAS_FILE = BASE / "candidate_gene_integrated_gwas_evidence.csv"
REVIEW_FILE = (
    BASE
    / "phase8_candidate_level_evidence"
    / "candidate_level_review_summary.csv"
)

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
# Load data
# ---------------------------------------------------------------------

gwas = pd.read_csv(GWAS_FILE)
review = pd.read_csv(REVIEW_FILE)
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
# Helper functions
# ---------------------------------------------------------------------

def validate_genes(df, column, label):
    observed = sorted(df[column].dropna().unique())

    if observed != sorted(EXPECTED_GENES):
        raise ValueError(
            f"{label}: candidate-gene set mismatch.\n"
            f"Expected: {sorted(EXPECTED_GENES)}\n"
            f"Observed: {observed}"
        )


def require_columns(df, columns, label):
    missing = [c for c in columns if c not in df.columns]

    if missing:
        raise ValueError(
            f"{label}: missing required columns: {missing}"
        )


# ---------------------------------------------------------------------
# Validate source schemas
# ---------------------------------------------------------------------

    gwas,require_columns(
    gwas,
    [
        "Candidate_Gene",
        "Direct_GWAS_Overlap_Records",
        "Direct_AFC_Records",
        "Direct_CI_Records",
        "Direct_DO_Records",
        "Direct_CTFS_Records",
        "Broader_GWAS_Overlap_Records",
        "Broader_AFC_Records",
        "Broader_CI_Records",
        "Broader_DO_Records",
        "Broader_CTFS_Records",
        "Total_GWAS_Overlap_Records",
        "GWAS_Evidence_Status",
    ],
    "GWAS",
)

    gwas,require_columns(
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
# Validate candidate genes
# ---------------------------------------------------------------------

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

direct = gwas[
    [
        "Candidate_Gene",
        "Direct_GWAS_Overlap_Records",
        "Direct_AFC_Records",
        "Direct_CI_Records",
        "Direct_DO_Records",
        "Direct_CTFS_Records",
        "Broader_GWAS_Overlap_Records",
        "Broader_AFC_Records",
        "Broader_CI_Records",
        "Broader_DO_Records",
        "Broader_CTFS_Records",
        "Total_GWAS_Overlap_Records",
        "GWAS_Evidence_Status",
    ]
].copy()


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
]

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
# Assemble the complete evidence matrix
# ---------------------------------------------------------------------

matrix = pd.DataFrame(
    {"Candidate_Gene": EXPECTED_GENES}
)

for domain in [
    direct,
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
    matrix["Direct_GWAS_Overlap_Records"] > 0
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

qc.append({
    "QC_Check": "Candidate genes",
    "Expected": 7,
    "Observed": matrix["Candidate_Gene"].nunique(),
    "Status": (
        "PASS"
        if matrix["Candidate_Gene"].nunique() == 7
        else "FAIL"
    ),
})

qc.append({
    "QC_Check": "One matrix row per candidate",
    "Expected": 7,
    "Observed": len(matrix),
    "Status": (
        "PASS"
        if len(matrix) == 7
        else "FAIL"
    ),
})

qc.append({
    "QC_Check": "Duplicate candidate rows",
    "Expected": 0,
    "Observed": int(
        matrix["Candidate_Gene"].duplicated().sum()
    ),
    "Status": (
        "PASS"
        if matrix["Candidate_Gene"].duplicated().sum() == 0
        else "FAIL"
    ),
})

qc.append({
    "QC_Check": "Direct GWAS records",
    "Expected": 0,
    "Observed": int(
        matrix["Direct_GWAS_Overlap_Records"].sum()
    ),
    "Status": (
        "PASS"
        if int(
            matrix["Direct_GWAS_Overlap_Records"].sum()
        ) == 0
        else "FAIL"
    ),
})

qc.append({
    "QC_Check": "Total GWAS candidate overlaps",
    "Expected": 0,
    "Observed": int(
        matrix["Total_GWAS_Overlap_Records"].sum()
    ),
    "Status": (
        "PASS"
        if int(
            matrix["Total_GWAS_Overlap_Records"].sum()
        ) == 0
        else "FAIL"
    ),
})

qc.append({
    "QC_Check": "Unique functional variants",
    "Expected": 603,
    "Observed": int(
        matrix["Unique_Functional_Variants"].sum()
    ),
    "Status": (
        "PASS"
        if int(
            matrix["Unique_Functional_Variants"].sum()
        ) == 603
        else "FAIL"
    ),
})

qc.append({
    "QC_Check": "Network retained interactions",
    "Expected": 237,
    "Observed": int(
        matrix["Retained_Interactions"].sum()
    ),
    "Status": (
        "PASS"
        if int(
            matrix["Retained_Interactions"].sum()
        ) == 237
        else "FAIL"
    ),
})


# ---------------------------------------------------------------------
# Save outputs
# ---------------------------------------------------------------------

matrix_file = (
    OUTPUT_DIR / "phase8_candidate_evidence_matrix.csv"
)

qc_file = (
    OUTPUT_DIR / "phase8_candidate_evidence_matrix_qc.csv"
)

matrix.to_csv(matrix_file, index=False)

qc_df = pd.DataFrame(qc)
qc_df.to_csv(qc_file, index=False)


# ---------------------------------------------------------------------
# Console report
# ---------------------------------------------------------------------

print("\n=== PHASE 8.1.8 CANDIDATE-LEVEL EVIDENCE MATRIX ===")
print("\nMatrix:")
print(matrix.to_string(index=False))

print("\nQC:")
print(qc_df.to_string(index=False))

print("\nSaved:")
print(matrix_file)
print(qc_file)

if not (qc_df["Status"] == "PASS").all():
    raise SystemExit(
        "\nQC FAILURE: inspect the QC output before proceeding."
    )

print("\nOverall QC: PASS")
