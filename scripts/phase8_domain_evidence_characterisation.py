#!/usr/bin/env python3

"""
Phase 8.1.9
Domain-Level Evidence Characterisation

Purpose:
    Characterise the five predefined Phase 8 evidence domains for the
    seven a priori candidate genes using the validated Phase 8.1.8
    candidate-level evidence matrix.

Important:
    This script does NOT assign scores, weights, rankings, or final
    candidate prioritisation.

Evidence domains:
    1. Direct fertility genetic evidence
    2. Functional variant evidence
    3. Functional/pathway evidence
    4. Expression evidence
    5. Network evidence
"""

from pathlib import Path
import pandas as pd
import numpy as np


# ---------------------------------------------------------------------
# Paths
# ---------------------------------------------------------------------

BASE = Path("12_candidate_gene_characterization")

MATRIX_FILE = (
    BASE
    / "phase8_candidate_evidence_matrix_v2"
    / "phase8_candidate_evidence_matrix_v2.csv"
)

OUTPUT_DIR = (
    BASE
    / "phase8_domain_evidence_characterisation"
)

OUTPUT_DIR.mkdir(parents=True, exist_ok=True)


# ---------------------------------------------------------------------
# Expected candidates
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
# Load validated matrix
# ---------------------------------------------------------------------

matrix = pd.read_csv(MATRIX_FILE)


# ---------------------------------------------------------------------
# Required columns
# ---------------------------------------------------------------------

REQUIRED_COLUMNS = [
    "Candidate_Gene",

    # Direct fertility genetic evidence
    "Review_AFC_Studies",
    "Review_CI_Studies",
    "Review_DO_Studies",
    "Review_Total_Studies",
    "Review_Traits_Represented",
    "Review_Evidence_Status",
    "Direct_GWAS_Overlap_Records",
    "Direct_AFC_Records",
    "Direct_CI_Records",
    "Direct_DO_Records",
    "Total_GWAS_Overlap_Records",
    "GWAS_Evidence_Status",

    # Functional variant evidence
    "Unique_Variant_IDs",
    "Unique_Functional_Variants",
    "Tier_1_to_3_Unique_Variants",
    "Functional_Variant_Fraction_Percent",
    "Tier_1_to_3_Fraction_Percent",

    # Functional/pathway evidence
    "GO_Association_Count",
    "KEGG_Pathway_Association_Count",
    "Reactome_Pathway_Association_Count",
    "Total_Pathway_Annotation_Associations",

    # Expression evidence
    "Primary_logFC",
    "Primary_PValue",
    "Primary_FDR",
    "CL_logFC",
    "CL_PValue",
    "CL_FDR",
    "Endometrium_logFC",
    "Endometrium_PValue",
    "Endometrium_FDR",
    "Interaction_logFC",
    "Interaction_PValue",
    "Interaction_FDR",

    # Network evidence
    "Unique_First_Order_Interactors",
    "Retained_Interactions",
    "Degree",
    "Betweenness",
    "Component_ID",
    "Component_Size",
    "Candidate_Candidate_Edge_Count",
]


missing = [
    column for column in REQUIRED_COLUMNS
    if column not in matrix.columns
]

if missing:
    raise ValueError(
        f"Validated matrix is missing required columns: {missing}"
    )


# ---------------------------------------------------------------------
# Validate candidate set
# ---------------------------------------------------------------------

observed_genes = sorted(matrix["Candidate_Gene"].dropna().unique())

if observed_genes != sorted(EXPECTED_GENES):
    raise ValueError(
        "Candidate-gene set mismatch.\n"
        f"Expected: {sorted(EXPECTED_GENES)}\n"
        f"Observed: {observed_genes}"
    )

if len(matrix) != 7:
    raise ValueError(
        f"Expected exactly 7 candidate rows; observed {len(matrix)}"
    )

if matrix["Candidate_Gene"].duplicated().any():
    raise ValueError(
        "Duplicate candidate rows detected."
    )


# ---------------------------------------------------------------------
# Helper functions
# ---------------------------------------------------------------------

def yes_no(value):
    return "Yes" if bool(value) else "No"


def expression_characterisation(row):
    """
    Descriptive expression characterisation only.

    No ranking or score is assigned.
    """

    statements = []

    # Primary
    if pd.notna(row["Primary_FDR"]):
        if row["Primary_FDR"] < 0.05:
            statements.append("primary FDR < 0.05")
        else:
            statements.append("primary FDR >= 0.05")

    # Corpus luteum
    if pd.notna(row["CL_FDR"]):
        if row["CL_FDR"] < 0.05:
            statements.append("corpus luteum FDR < 0.05")
        else:
            statements.append("corpus luteum FDR >= 0.05")

    # Endometrium
    if pd.notna(row["Endometrium_FDR"]):
        if row["Endometrium_FDR"] < 0.05:
            statements.append("endometrium FDR < 0.05")
        else:
            statements.append("endometrium FDR >= 0.05")

    # Interaction
    if pd.notna(row["Interaction_FDR"]):
        if row["Interaction_FDR"] < 0.05:
            statements.append("interaction FDR < 0.05")
        else:
            statements.append("interaction FDR >= 0.05")

    if not statements:
        return "No interpretable adjusted expression statistic available"

    return "; ".join(statements)


# ---------------------------------------------------------------------
# Domain 1 — Direct fertility genetic evidence
# ---------------------------------------------------------------------

direct = matrix[
    [
        "Candidate_Gene",
        "Review_AFC_Studies",
        "Review_CI_Studies",
        "Review_DO_Studies",
        "Review_Total_Studies",
        "Review_Traits_Represented",
        "Review_Evidence_Status",
        "Direct_AFC_Records",
        "Direct_CI_Records",
        "Direct_DO_Records",
        "Total_GWAS_Overlap_Records",
        "GWAS_Evidence_Status",
    ]
].copy()

direct["Review_Evidence_Present"] = (
    direct["Review_Total_Studies"] > 0
)

direct["GWAS_Candidate_Overlap_Present"] = (
    direct["Total_GWAS_Overlap_Records"] > 0
)

direct["Direct_Fertility_Evidence_Present"] = (
    direct["Review_Evidence_Present"]
    | direct["GWAS_Candidate_Overlap_Present"]
)

direct["Direct_Evidence_Characterisation"] = direct.apply(
    lambda row: (
        f"Review evidence: {row['Review_Evidence_Status']}; "
        f"AFC studies={int(row['Review_AFC_Studies'])}, "
        f"CI studies={int(row['Review_CI_Studies'])}, "
        f"DO studies={int(row['Review_DO_Studies'])}. "
        f"GWAS candidate-gene overlap records="
        f"{int(row['Total_GWAS_Overlap_Records'])}."
    ),
    axis=1,
)

direct.to_csv(
    OUTPUT_DIR / "phase8_1_9_direct_fertility_characterisation.csv",
    index=False,
)


# ---------------------------------------------------------------------
# Domain 2 — Functional variant evidence
# ---------------------------------------------------------------------

functional = matrix[
    [
        "Candidate_Gene",
        "Unique_Variant_IDs",
        "Unique_Functional_Variants",
        "Tier_1_to_3_Unique_Variants",
        "Functional_Variant_Fraction_Percent",
        "Tier_1_to_3_Fraction_Percent",
    ]
].copy()

functional["Functional_Variant_Evidence_Present"] = (
    functional["Unique_Functional_Variants"] > 0
)

functional["Functional_Variant_Characterisation"] = functional.apply(
    lambda row: (
        f"{int(row['Unique_Functional_Variants'])} unique functional "
        f"variants among {int(row['Unique_Variant_IDs'])} gene-located "
        f"variants; {int(row['Tier_1_to_3_Unique_Variants'])} "
        f"Tier 1–3 variants."
    ),
    axis=1,
)

functional.to_csv(
    OUTPUT_DIR / "phase8_1_9_functional_variant_characterisation.csv",
    index=False,
)


# ---------------------------------------------------------------------
# Domain 3 — Functional/pathway evidence
# ---------------------------------------------------------------------

pathway = matrix[
    [
        "Candidate_Gene",
        "GO_Association_Count",
        "KEGG_Pathway_Association_Count",
        "Reactome_Pathway_Association_Count",
        "Total_Pathway_Annotation_Associations",
    ]
].copy()

pathway["Functional_Pathway_Evidence_Present"] = (
    pathway[
        [
            "GO_Association_Count",
            "KEGG_Pathway_Association_Count",
            "Reactome_Pathway_Association_Count",
        ]
    ].sum(axis=1)
    > 0
)

pathway["Functional_Pathway_Characterisation"] = pathway.apply(
    lambda row: (
        f"GO={int(row['GO_Association_Count'])}; "
        f"KEGG={int(row['KEGG_Pathway_Association_Count'])}; "
        f"Reactome={int(row['Reactome_Pathway_Association_Count'])}; "
        f"total annotation associations="
        f"{int(row['Total_Pathway_Annotation_Associations'])}."
    ),
    axis=1,
)

pathway.to_csv(
    OUTPUT_DIR / "phase8_1_9_functional_pathway_characterisation.csv",
    index=False,
)


# ---------------------------------------------------------------------
# Domain 4 — Expression evidence
# ---------------------------------------------------------------------

expression_columns = [
    "Candidate_Gene",
    "Primary_logFC",
    "Primary_PValue",
    "Primary_FDR",
    "CL_logFC",
    "CL_PValue",
    "CL_FDR",
    "Endometrium_logFC",
    "Endometrium_PValue",
    "Endometrium_FDR",
    "Interaction_logFC",
    "Interaction_PValue",
    "Interaction_FDR",
]

expression = matrix[expression_columns].copy()

expression["Expression_Evidence_Present"] = expression.apply(
    lambda row: any(
        pd.notna(row[column])
        for column in [
            "Primary_FDR",
            "CL_FDR",
            "Endometrium_FDR",
            "Interaction_FDR",
        ]
    ),
    axis=1,
)

expression["Expression_Characterisation"] = expression.apply(
    expression_characterisation,
    axis=1,
)

expression.to_csv(
    OUTPUT_DIR / "phase8_1_9_expression_characterisation.csv",
    index=False,
)


# ---------------------------------------------------------------------
# Domain 5 — Network evidence
# ---------------------------------------------------------------------

network = matrix[
    [
        "Candidate_Gene",
        "Unique_First_Order_Interactors",
        "Retained_Interactions",
        "Degree",
        "Betweenness",
        "Component_ID",
        "Component_Size",
        "Candidate_Candidate_Edge_Count",
    ]
].copy()

network["Network_Evidence_Present"] = (
    network["Retained_Interactions"] > 0
)

network["Network_Characterisation"] = network.apply(
    lambda row: (
        f"{int(row['Unique_First_Order_Interactors'])} unique "
        f"first-order interactors; degree={int(row['Degree'])}; "
        f"betweenness={row['Betweenness']:.6f}; "
        f"component={int(row['Component_ID'])}; "
        f"component size={int(row['Component_Size'])}; "
        f"candidate-candidate edges="
        f"{int(row['Candidate_Candidate_Edge_Count'])}."
    ),
    axis=1,
)

network.to_csv(
    OUTPUT_DIR / "phase8_1_9_network_characterisation.csv",
    index=False,
)


# ---------------------------------------------------------------------
# Integrated descriptive characterisation
# ---------------------------------------------------------------------

characterisation = matrix[
    [
        "Candidate_Gene",

        "Review_AFC_Studies",
        "Review_CI_Studies",
        "Review_DO_Studies",
        "Review_Total_Studies",
        "Review_Traits_Represented",
        "Review_Evidence_Status",
        "Total_GWAS_Overlap_Records",

        "Unique_Variant_IDs",
        "Unique_Functional_Variants",
        "Tier_1_to_3_Unique_Variants",
        "Functional_Variant_Fraction_Percent",
        "Tier_1_to_3_Fraction_Percent",

        "GO_Association_Count",
        "KEGG_Pathway_Association_Count",
        "Reactome_Pathway_Association_Count",
        "Total_Pathway_Annotation_Associations",

        "Primary_logFC",
        "Primary_FDR",
        "CL_logFC",
        "CL_FDR",
        "Endometrium_logFC",
        "Endometrium_FDR",
        "Interaction_logFC",
        "Interaction_FDR",

        "Unique_First_Order_Interactors",
        "Degree",
        "Betweenness",
        "Component_ID",
        "Component_Size",
        "Candidate_Candidate_Edge_Count",
    ]
].copy()

characterisation["Direct_Evidence_Present"] = (
    (characterisation["Review_Total_Studies"] > 0)
    | (characterisation["Total_GWAS_Overlap_Records"] > 0)
)

characterisation["Functional_Variant_Evidence_Present"] = (
    characterisation["Unique_Functional_Variants"] > 0
)

characterisation["Functional_Pathway_Evidence_Present"] = (
    characterisation[
        [
            "GO_Association_Count",
            "KEGG_Pathway_Association_Count",
            "Reactome_Pathway_Association_Count",
        ]
    ].sum(axis=1)
    > 0
)

characterisation["Expression_Evidence_Present"] = characterisation.apply(
    lambda row: any(
        pd.notna(row[column])
        for column in [
            "Primary_FDR",
            "CL_FDR",
            "Endometrium_FDR",
            "Interaction_FDR",
        ]
    ),
    axis=1,
)

characterisation["Network_Evidence_Present"] = (
    characterisation["Unique_First_Order_Interactors"] > 0
)


# ---------------------------------------------------------------------
# Domain count — descriptive only
# ---------------------------------------------------------------------

characterisation["Domains_With_Usable_Evidence"] = (
    characterisation[
        [
            "Direct_Evidence_Present",
            "Functional_Variant_Evidence_Present",
            "Functional_Pathway_Evidence_Present",
            "Expression_Evidence_Present",
            "Network_Evidence_Present",
        ]
    ].sum(axis=1)
)


characterisation.to_csv(
    OUTPUT_DIR / "phase8_1_9_candidate_domain_characterisation.csv",
    index=False,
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


add_qc(
    "Candidate genes",
    7,
    len(characterisation),
    "PASS" if len(characterisation) == 7 else "FAIL",
)

add_qc(
    "Unique candidate genes",
    7,
    characterisation["Candidate_Gene"].nunique(),
    "PASS"
    if characterisation["Candidate_Gene"].nunique() == 7
    else "FAIL",
)

add_qc(
    "Duplicate candidate rows",
    0,
    int(characterisation["Candidate_Gene"].duplicated().sum()),
    "PASS"
    if characterisation["Candidate_Gene"].duplicated().sum() == 0
    else "FAIL",
)

add_qc(
    "Total systematic review study count",
    5,
    int(characterisation["Review_Total_Studies"].sum()),
    "PASS"
    if int(characterisation["Review_Total_Studies"].sum()) == 5
    else "FAIL",
)

add_qc(
    "Total review AFC study counts",
    3,
    int(characterisation["Review_AFC_Studies"].sum()),
    "PASS"
    if int(characterisation["Review_AFC_Studies"].sum()) == 3
    else "FAIL",
)

add_qc(
    "Total review CI study counts",
    5,
    int(characterisation["Review_CI_Studies"].sum()),
    "PASS"
    if int(characterisation["Review_CI_Studies"].sum()) == 5
    else "FAIL",
)

add_qc(
    "Total review DO study counts",
    1,
    int(characterisation["Review_DO_Studies"].sum()),
    "PASS"
    if int(characterisation["Review_DO_Studies"].sum()) == 1
    else "FAIL",
)

add_qc(
    "Total candidate-gene GWAS overlaps",
    0,
    int(characterisation["Total_GWAS_Overlap_Records"].sum()),
    "PASS"
    if int(characterisation["Total_GWAS_Overlap_Records"].sum()) == 0
    else "FAIL",
)

add_qc(
    "Total unique functional variants",
    603,
    int(characterisation["Unique_Functional_Variants"].sum()),
    "PASS"
    if int(characterisation["Unique_Functional_Variants"].sum()) == 603
    else "FAIL",
)

add_qc(
    "Total retained network interactions",
    237,
    int(characterisation["Unique_First_Order_Interactors"].sum()),
    "PASS"
    if int(characterisation["Unique_First_Order_Interactors"].sum()) == 237
    else "FAIL",
)


qc_df = pd.DataFrame(qc)

qc_df.to_csv(
    OUTPUT_DIR / "phase8_1_9_domain_characterisation_qc.csv",
    index=False,
)


# ---------------------------------------------------------------------
# Console summary
# ---------------------------------------------------------------------

print("=" * 75)
print("PHASE 8.1.9 — DOMAIN-LEVEL EVIDENCE CHARACTERISATION")
print("=" * 75)

print()
print("Candidate genes:", len(characterisation))

print()
print("Direct fertility genetic evidence:")
print(
    "  Candidates with systematic-review evidence:",
    int((characterisation["Review_Total_Studies"] > 0).sum()),
)
print(
    "  Candidate-gene GWAS overlaps:",
    int(characterisation["Total_GWAS_Overlap_Records"].sum()),
)

print()
print("Functional variant evidence:")
print(
    "  Unique functional variants:",
    int(characterisation["Unique_Functional_Variants"].sum()),
)

print()
print("Functional/pathway evidence:")
print(
    "  GO associations:",
    int(characterisation["GO_Association_Count"].sum()),
)
print(
    "  KEGG associations:",
    int(characterisation["KEGG_Pathway_Association_Count"].sum()),
)
print(
    "  Reactome associations:",
    int(characterisation["Reactome_Pathway_Association_Count"].sum()),
)

print()
print("Expression evidence:")
print(
    "  Candidates with usable expression statistics:",
    int(characterisation["Expression_Evidence_Present"].sum()),
)

print()
print("Network evidence:")
print(
    "  Total first-order interactors:",
    int(characterisation["Unique_First_Order_Interactors"].sum()),
)

print()
print("Domain-level descriptive evidence coverage:")
print(
    characterisation[
        [
            "Candidate_Gene",
            "Direct_Evidence_Present",
            "Functional_Variant_Evidence_Present",
            "Functional_Pathway_Evidence_Present",
            "Expression_Evidence_Present",
            "Network_Evidence_Present",
            "Domains_With_Usable_Evidence",
        ]
    ].to_string(index=False)
)

print()
print("Prioritisation scores/ranks/weights: NONE")

print()
print("QC")
print("=" * 75)
print(qc_df.to_string(index=False))

print()
print(
    "Overall QC:",
    "PASS" if (qc_df["Status"] == "PASS").all() else "FAIL",
)

print()
print("Outputs saved to:")
print(OUTPUT_DIR)
print("=" * 75)
