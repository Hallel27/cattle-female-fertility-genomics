#!/usr/bin/env python3

"""
Phase 8.1.2
Functional Variant Evidence Domain

Purpose:
    Construct a reproducible candidate-level summary of functional
    variant evidence while accounting for differences in the size
    of the underlying gene-located variant catalogue.

Input files:
    1. candidate_gene_variant_inventory.csv
    2. candidate_gene_functional_variant_prioritization_allele_corrected.csv

Outputs:
    1. Functional variant domain summary
    2. Functional tier distribution by gene
    3. Functional variant domain QC

Important methodological principles:
    - No manually hard-coded variant counts.
    - Unique original variants are used as the primary variant unit.
    - Transcript/VEP record multiplicity is not treated as independent
      biological evidence.
    - Functional variant evidence is one evidence domain, not multiple
      independent domains.
    - This script does not produce the final candidate-gene ranking.
"""

from pathlib import Path
import pandas as pd


# ---------------------------------------------------------------------
# Project paths
# ---------------------------------------------------------------------

BASE = Path("12_candidate_gene_characterization")

VARIANT_INVENTORY = (
    BASE / "candidate_gene_variant_inventory.csv"
)

FUNCTIONAL_VARIANTS = (
    BASE / "candidate_gene_functional_variant_prioritization_allele_corrected.csv"
)

OUTPUT_DIR = BASE / "phase8_refresh_staging/phase8_functional_variant_domain"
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
# Load input files
# ---------------------------------------------------------------------

inventory = pd.read_csv(VARIANT_INVENTORY)
functional = pd.read_csv(FUNCTIONAL_VARIANTS)


# ---------------------------------------------------------------------
# Input validation
# ---------------------------------------------------------------------

required_inventory_columns = [
    "Candidate_Gene",
    "Total_Variant_Records",
    "Unique_Variant_IDs",
    "Assembly",
    "Ensembl_Release",
]

required_functional_columns = [
    "Candidate_Gene",
    "Original_Variant_ID",
    "VEP_Record_ID",
    "Functional_Evidence_Class",
    "Functional_Evidence_Tier",
]

missing_inventory = [
    c for c in required_inventory_columns
    if c not in inventory.columns
]

missing_functional = [
    c for c in required_functional_columns
    if c not in functional.columns
]

if missing_inventory:
    raise ValueError(
        f"Missing inventory columns: {missing_inventory}"
    )

if missing_functional:
    raise ValueError(
        f"Missing functional variant columns: {missing_functional}"
    )


# ---------------------------------------------------------------------
# Candidate gene validation
# ---------------------------------------------------------------------

inventory_genes = sorted(
    inventory["Candidate_Gene"].dropna().unique()
)

functional_genes = sorted(
    functional["Candidate_Gene"].dropna().unique()
)

if inventory_genes != sorted(EXPECTED_GENES):
    raise ValueError(
        "Inventory candidate-gene set does not match expected genes."
    )

if functional_genes != sorted(EXPECTED_GENES):
    raise ValueError(
        "Functional candidate-gene set does not match expected genes."
    )


# ---------------------------------------------------------------------
# Variant catalogue denominator
# ---------------------------------------------------------------------

denominator = (
    inventory[
        [
            "Candidate_Gene",
            "Total_Variant_Records",
            "Unique_Variant_IDs",
        ]
    ]
    .copy()
)

if (denominator["Total_Variant_Records"]
        != denominator["Unique_Variant_IDs"]).any():
    raise ValueError(
        "Inventory contains disagreement between total and unique "
        "variant counts."
    )


# ---------------------------------------------------------------------
# Unique functional variants by gene
# ---------------------------------------------------------------------

unique_functional = (
    functional[
        ["Candidate_Gene", "Original_Variant_ID"]
    ]
    .drop_duplicates()
)

functional_counts = (
    unique_functional
    .groupby("Candidate_Gene")
    .size()
    .rename("Unique_Functional_Variants")
    .reset_index()
)


# ---------------------------------------------------------------------
# Functional tier distribution using unique original variants
# ---------------------------------------------------------------------

tier_variant = (
    functional[
        [
            "Candidate_Gene",
            "Original_Variant_ID",
            "Functional_Evidence_Tier",
        ]
    ]
    .drop_duplicates()
)

tier_counts = (
    tier_variant
    .groupby(
        ["Candidate_Gene", "Functional_Evidence_Tier"]
    )
    .size()
    .unstack(fill_value=0)
    .reset_index()
)


# ---------------------------------------------------------------------
# Merge denominator and functional evidence
# ---------------------------------------------------------------------

summary = (
    denominator
    .merge(
        functional_counts,
        on="Candidate_Gene",
        how="left",
        validate="one_to_one",
    )
    .merge(
        tier_counts,
        on="Candidate_Gene",
        how="left",
        validate="one_to_one",
    )
)

summary = summary.fillna(0)


# ---------------------------------------------------------------------
# Functional variant fraction
# ---------------------------------------------------------------------

summary["Functional_Variant_Fraction"] = (
    summary["Unique_Functional_Variants"]
    / summary["Unique_Variant_IDs"]
)

summary["Functional_Variant_Fraction_Percent"] = (
    summary["Functional_Variant_Fraction"] * 100
)


# ---------------------------------------------------------------------
# Higher-confidence potentially deleterious variants
# ---------------------------------------------------------------------

HIGH_CONFIDENCE_TIERS = [
    "Tier_1_High_functional_consequence",
    "Tier_2_Deleterious_protein_altering",
    "Tier_3_Low_confidence_potentially_deleterious",
]

for tier in HIGH_CONFIDENCE_TIERS:
    if tier not in summary.columns:
        summary[tier] = 0

summary["Tier_1_to_3_Unique_Variants"] = (
    summary[HIGH_CONFIDENCE_TIERS].sum(axis=1)
)

summary["Tier_1_to_3_Fraction"] = (
    summary["Tier_1_to_3_Unique_Variants"]
    / summary["Unique_Variant_IDs"]
)

summary["Tier_1_to_3_Fraction_Percent"] = (
    summary["Tier_1_to_3_Fraction"] * 100
)


# ---------------------------------------------------------------------
# Order genes consistently
# ---------------------------------------------------------------------

summary["Candidate_Gene"] = pd.Categorical(
    summary["Candidate_Gene"],
    categories=EXPECTED_GENES,
    ordered=True,
)

summary = (
    summary
    .sort_values("Candidate_Gene")
    .reset_index(drop=True)
)


# ---------------------------------------------------------------------
# QC
# ---------------------------------------------------------------------

qc = []

qc.append({
    "QC_Check": "Expected candidate genes",
    "Expected": 7,
    "Observed": summary["Candidate_Gene"].nunique(),
    "Status": (
        "PASS"
        if summary["Candidate_Gene"].nunique() == 7
        else "FAIL"
    ),
})

qc.append({
    "QC_Check": "Total unique variant catalogue",
    "Expected": 24896,
    "Observed": int(summary["Unique_Variant_IDs"].sum()),
    "Status": (
        "PASS"
        if int(summary["Unique_Variant_IDs"].sum()) == 24896
        else "FAIL"
    ),
})

qc.append({
    "QC_Check": "Total unique functional variants",
    "Expected": 603,
    "Observed": int(summary["Unique_Functional_Variants"].sum()),
    "Status": (
        "PASS"
        if int(summary["Unique_Functional_Variants"].sum()) == 603
        else "FAIL"
    ),
})

qc.append({
    "QC_Check": "No missing candidate genes",
    "Expected": 0,
    "Observed": int(summary["Candidate_Gene"].isna().sum()),
    "Status": (
        "PASS"
        if summary["Candidate_Gene"].isna().sum() == 0
        else "FAIL"
    ),
})

qc.append({
    "QC_Check": "No duplicate inventory genes",
    "Expected": 0,
    "Observed": int(inventory["Candidate_Gene"].duplicated().sum()),
    "Status": (
        "PASS"
        if inventory["Candidate_Gene"].duplicated().sum() == 0
        else "FAIL"
    ),
})


# ---------------------------------------------------------------------
# Save outputs
# ---------------------------------------------------------------------

summary_file = (
    OUTPUT_DIR / "phase8_functional_variant_domain_summary.csv"
)

tier_file = (
    OUTPUT_DIR / "phase8_functional_variant_tier_distribution.csv"
)

qc_file = (
    OUTPUT_DIR / "phase8_functional_variant_domain_qc.csv"
)

summary.to_csv(summary_file, index=False)

tier_columns = [
    "Candidate_Gene"
] + [
    c for c in HIGH_CONFIDENCE_TIERS
    if c in summary.columns
]

tier_distribution = summary[
    [
        "Candidate_Gene",
        "Unique_Variant_IDs",
        "Unique_Functional_Variants",
        "Tier_1_to_3_Unique_Variants",
        "Functional_Variant_Fraction_Percent",
        "Tier_1_to_3_Fraction_Percent",
    ]
]

tier_distribution.to_csv(
    tier_file,
    index=False,
)

qc_df = pd.DataFrame(qc)
qc_df.to_csv(qc_file, index=False)


# ---------------------------------------------------------------------
# Final console report
# ---------------------------------------------------------------------

print("\n=== PHASE 8 FUNCTIONAL VARIANT DOMAIN ===")
print("\nCandidate-level summary:")
print(summary.to_string(index=False))

print("\nQC:")
print(qc_df.to_string(index=False))

print("\nSaved:")
print(summary_file)
print(tier_file)
print(qc_file)

if not (qc_df["Status"] == "PASS").all():
    raise SystemExit(
        "\nQC FAILURE: inspect the QC output before proceeding."
    )

print("\nOverall QC: PASS")
