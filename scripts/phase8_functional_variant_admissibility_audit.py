#!/usr/bin/env python3

from pathlib import Path
import pandas as pd


# ============================================================
# PHASE 8 — FUNCTIONAL VARIANT REPRESENTATION ADMISSIBILITY
# ============================================================

BASE = Path("12_candidate_gene_characterization")

INPUT = (
    BASE
    / "phase8_functional_variant_domain"
    / "phase8_functional_variant_domain_summary.csv"
)

OUTDIR = BASE / "phase8_functional_variant_domain"

AUDIT_OUT = (
    OUTDIR
    / "phase8_functional_variant_admissibility_audit.csv"
)

QC_OUT = (
    OUTDIR
    / "phase8_functional_variant_admissibility_qc.csv"
)


EXPECTED_GENES = [
    "GDF9",
    "BMP15",
    "FSHR",
    "LHCGR",
    "AMH",
    "ESR1",
    "IGF1",
]


REQUIRED_COLUMNS = [
    "Candidate_Gene",
    "Total_Variant_Records",
    "Unique_Variant_IDs",
    "Unique_Functional_Variants",
    "Tier_1_High_functional_consequence",
    "Tier_2_Deleterious_protein_altering",
    "Tier_3_Low_confidence_potentially_deleterious",
    "Tier_4_Non_deleterious_prediction",
    "Tier_5_No_SIFT_prediction",
    "Functional_Variant_Fraction",
    "Functional_Variant_Fraction_Percent",
    "Tier_1_to_3_Unique_Variants",
    "Tier_1_to_3_Fraction",
    "Tier_1_to_3_Fraction_Percent",
]


NUMERIC_COLUMNS = [
    c for c in REQUIRED_COLUMNS
    if c != "Candidate_Gene"
]


def make_qc(check, result, value):
    return {
        "QC_Check": check,
        "Result": result,
        "Value": value,
    }


# ============================================================
# LOAD AUTHORITATIVE SOURCE
# ============================================================

print("=" * 70)
print("PHASE 8 FUNCTIONAL VARIANT REPRESENTATION ADMISSIBILITY AUDIT")
print("=" * 70)

if not INPUT.exists():
    raise FileNotFoundError(
        f"Authoritative source not found:\n{INPUT}"
    )

df = pd.read_csv(INPUT)

print(f"\nInput: {INPUT}")
print(f"Rows: {len(df)}")


# ============================================================
# SCHEMA
# ============================================================

missing_columns = [
    c for c in REQUIRED_COLUMNS
    if c not in df.columns
]

if missing_columns:
    print("\nSCHEMA VALIDATION: FAIL")
    for c in missing_columns:
        print(f"  Missing: {c}")
    raise SystemExit(1)

print("\nSCHEMA VALIDATION: PASS")


# ============================================================
# CANDIDATE COVERAGE
# ============================================================

observed = set(
    df["Candidate_Gene"]
    .dropna()
    .astype(str)
)

expected = set(EXPECTED_GENES)

missing_genes = sorted(expected - observed)
unexpected_genes = sorted(observed - expected)

duplicate_genes = int(
    df["Candidate_Gene"].duplicated().sum()
)

print("\nCANDIDATE COVERAGE")
print(f"Expected: {len(expected)}")
print(f"Observed: {len(observed)}")
print(f"Missing: {missing_genes}")
print(f"Unexpected: {unexpected_genes}")
print(f"Duplicate rows: {duplicate_genes}")


# ============================================================
# NUMERIC CONVERSION
# ============================================================

for column in NUMERIC_COLUMNS:
    df[column] = pd.to_numeric(
        df[column],
        errors="coerce"
    )

missing_values = int(
    df[REQUIRED_COLUMNS].isna().sum().sum()
)


# ============================================================
# DENOMINATOR INTEGRITY
# ============================================================

denominator_check = (
    df["Total_Variant_Records"]
    == df["Unique_Variant_IDs"]
)

denominator_pass = bool(
    denominator_check.all()
)


# ============================================================
# FUNCTIONAL FRACTION INTEGRITY
# ============================================================

calculated_functional = (
    df["Unique_Functional_Variants"]
    / df["Total_Variant_Records"]
)

functional_difference = (
    calculated_functional
    - df["Functional_Variant_Fraction"]
).abs()

functional_fraction_check = (
    functional_difference <= 1e-12
)

functional_fraction_pass = bool(
    functional_fraction_check.all()
)


# ============================================================
# TIER 1–3 FRACTION INTEGRITY
# ============================================================

calculated_tier13 = (
    df["Tier_1_to_3_Unique_Variants"]
    / df["Total_Variant_Records"]
)

tier13_difference = (
    calculated_tier13
    - df["Tier_1_to_3_Fraction"]
).abs()

tier13_fraction_check = (
    tier13_difference <= 1e-12
)

tier13_fraction_pass = bool(
    tier13_fraction_check.all()
)


# ============================================================
# FUNCTIONAL TIER COMPOSITION
# ============================================================

tier14_total = (
    df["Tier_1_High_functional_consequence"]
    + df["Tier_2_Deleterious_protein_altering"]
    + df["Tier_3_Low_confidence_potentially_deleterious"]
    + df["Tier_4_Non_deleterious_prediction"]
)

tier14_check = (
    tier14_total
    == df["Unique_Functional_Variants"]
)

tier14_pass = bool(
    tier14_check.all()
)


# ============================================================
# TIER 1–3 COUNT INTEGRITY
# ============================================================

tier13_total = (
    df["Tier_1_High_functional_consequence"]
    + df["Tier_2_Deleterious_protein_altering"]
    + df["Tier_3_Low_confidence_potentially_deleterious"]
)

tier13_count_check = (
    tier13_total
    == df["Tier_1_to_3_Unique_Variants"]
)

tier13_count_pass = bool(
    tier13_count_check.all()
)


# ============================================================
# FRACTION ORDERING
# ============================================================

fraction_ordering_check = (
    df["Tier_1_to_3_Fraction"]
    <= df["Functional_Variant_Fraction"] + 1e-12
)

fraction_ordering_pass = bool(
    fraction_ordering_check.all()
)


# ============================================================
# CANDIDATE DISCRIMINATION
# ============================================================

functional_unique = int(
    df["Functional_Variant_Fraction"].nunique()
)

tier13_unique = int(
    df["Tier_1_to_3_Fraction"].nunique()
)

functional_discriminates = (
    functional_unique > 1
)

tier13_discriminates = (
    tier13_unique > 1
)


# ============================================================
# DEPENDENCE
# ============================================================

rho = df[
    [
        "Functional_Variant_Fraction",
        "Tier_1_to_3_Fraction",
    ]
].corr(method="spearman").iloc[0, 1]

if pd.isna(rho):
    dependence = "UNASSESSABLE"
elif abs(rho) >= 0.90:
    dependence = "HIGH"
elif abs(rho) >= 0.70:
    dependence = "MODERATE"
else:
    dependence = "LOW"


# ============================================================
# OVERALL SOURCE QC
# ============================================================

source_qc_pass = all([
    observed == expected,
    duplicate_genes == 0,
    missing_values == 0,
    denominator_pass,
    functional_fraction_pass,
    tier13_fraction_pass,
    tier14_pass,
    tier13_count_pass,
    fraction_ordering_pass,
])


# ============================================================
# ADMISSIBILITY
# ============================================================

if source_qc_pass and functional_discriminates:
    functional_decision = "CONDITIONALLY_ADMISSIBLE"
else:
    functional_decision = "NOT_ADMISSIBLE"

if source_qc_pass and tier13_discriminates:
    tier13_decision = "CONDITIONALLY_ADMISSIBLE"
else:
    tier13_decision = "NOT_ADMISSIBLE"


# ============================================================
# AUDIT TABLE
# ============================================================

audit_rows = [

    {
        "Representation": "Raw functional variant count",
        "Role": "Descriptive/context",
        "Decision": "NOT_ADMISSIBLE",
        "Reason": (
            "Raw counts are affected by unequal candidate-specific "
            "catalogue sizes."
        ),
    },

    {
        "Representation": "Total variant catalogue",
        "Role": "Denominator/context",
        "Decision": "NOT_ADMISSIBLE_AS_EVIDENCE_SCORE",
        "Reason": (
            "Catalogue size provides denominator context but is "
            "not fertility evidence."
        ),
    },

    {
        "Representation": "Functional variant fraction",
        "Role": "Potential quantitative representation",
        "Decision": functional_decision,
        "Reason": (
            "Denominator-aware and candidate-discriminating, but "
            "represents functional annotation composition rather "
            "than direct fertility evidence."
        ),
    },

    {
        "Representation": "Tier 1-3 fraction",
        "Role": "Potential quantitative representation",
        "Decision": tier13_decision,
        "Reason": (
            "Denominator-aware and candidate-discriminating, but "
            "derived from the same catalogue and therefore "
            "potentially redundant with the overall functional "
            "variant fraction."
        ),
    },

    {
        "Representation": "Functional variant percentage",
        "Role": "Duplicate scale representation",
        "Decision": "EXCLUDED_AS_DUPLICATE",
        "Reason": (
            "Same information as Functional_Variant_Fraction "
            "expressed on a percentage scale."
        ),
    },

    {
        "Representation": "Tier 1-3 percentage",
        "Role": "Duplicate scale representation",
        "Decision": "EXCLUDED_AS_DUPLICATE",
        "Reason": (
            "Same information as Tier_1_to_3_Fraction expressed "
            "on a percentage scale."
        ),
    },

    {
        "Representation": "Tier-specific counts",
        "Role": "Context/strength",
        "Decision": "NOT_ADMISSIBLE_AS_DIRECT_SCORE",
        "Reason": (
            "Derived from the same candidate-specific catalogue "
            "and better retained as composition context."
        ),
    },

    {
        "Representation": "Both fractions simultaneously",
        "Role": "Within-domain integration",
        "Decision": "NOT_YET_JUSTIFIED",
        "Reason": (
            "Tier 1-3 variants are a subset of functional variants; "
            "simultaneous use risks double-counting."
        ),
    },

]

audit_df = pd.DataFrame(audit_rows)


# ============================================================
# QC TABLE
# ============================================================

qc_rows = [

    make_qc(
        "Expected candidate coverage",
        "PASS" if observed == expected else "FAIL",
        f"{len(observed)}/{len(expected)}",
    ),

    make_qc(
        "Duplicate candidate rows",
        "PASS" if duplicate_genes == 0 else "FAIL",
        duplicate_genes,
    ),

    make_qc(
        "Missing required source values",
        "PASS" if missing_values == 0 else "FAIL",
        missing_values,
    ),

    make_qc(
        "Total records equal unique IDs",
        "PASS" if denominator_pass else "FAIL",
        int(denominator_check.sum()),
    ),

    make_qc(
        "Functional fraction reproduces source counts",
        "PASS" if functional_fraction_pass else "FAIL",
        int(functional_fraction_check.sum()),
    ),

    make_qc(
        "Tier 1-3 fraction reproduces source counts",
        "PASS" if tier13_fraction_pass else "FAIL",
        int(tier13_fraction_check.sum()),
    ),

    make_qc(
        "Tier 1-4 counts reproduce functional count",
        "PASS" if tier14_pass else "FAIL",
        int(tier14_check.sum()),
    ),

    make_qc(
        "Tier 1-3 counts reproduce stored count",
        "PASS" if tier13_count_pass else "FAIL",
        int(tier13_count_check.sum()),
    ),

    make_qc(
        "Tier 1-3 fraction does not exceed functional fraction",
        "PASS" if fraction_ordering_pass else "FAIL",
        int(fraction_ordering_check.sum()),
    ),

    make_qc(
        "Functional fraction candidate discrimination",
        "PASS" if functional_discriminates else "FAIL",
        f"{functional_unique} unique values",
    ),

    make_qc(
        "Tier 1-3 fraction candidate discrimination",
        "PASS" if tier13_discriminates else "FAIL",
        f"{tier13_unique} unique values",
    ),

    make_qc(
        "Fraction dependence",
        "INFO",
        f"Spearman rho={rho:.6f}; {dependence}",
    ),

    make_qc(
        "Imputation",
        "PASS",
        "None performed",
    ),

    make_qc(
        "Candidate ranking",
        "PASS",
        "None performed",
    ),

    make_qc(
        "Weighting",
        "PASS",
        "None performed",
    ),

    make_qc(
        "Prioritisation score",
        "PASS",
        "None generated",
    ),

]


# ============================================================
# SAVE
# ============================================================

OUTDIR.mkdir(
    parents=True,
    exist_ok=True,
)

audit_df.to_csv(
    AUDIT_OUT,
    index=False,
)

qc_df = pd.DataFrame(qc_rows)

qc_df.to_csv(
    QC_OUT,
    index=False,
)


# ============================================================
# TERMINAL SUMMARY
# ============================================================

print("\n" + "=" * 70)
print("SOURCE QC")
print("=" * 70)

print(
    f"Candidate coverage: "
    f"{len(observed)}/{len(expected)}"
)

print(
    f"Duplicate rows: "
    f"{duplicate_genes}"
)

print(
    f"Missing required values: "
    f"{missing_values}"
)

print(
    f"Denominator integrity: "
    f"{int(denominator_check.sum())}/{len(df)}"
)

print(
    f"Functional fraction integrity: "
    f"{int(functional_fraction_check.sum())}/{len(df)}"
)

print(
    f"Tier 1-3 fraction integrity: "
    f"{int(tier13_fraction_check.sum())}/{len(df)}"
)

print(
    f"Tier 1-4 integrity: "
    f"{int(tier14_check.sum())}/{len(df)}"
)

print(
    f"Tier 1-3 count integrity: "
    f"{int(tier13_count_check.sum())}/{len(df)}"
)


print("\n" + "=" * 70)
print("REPRESENTATION ADMISSIBILITY")
print("=" * 70)

print(
    "Functional_Variant_Fraction: "
    f"{functional_decision}"
)

print(
    "Tier_1_to_3_Fraction: "
    f"{tier13_decision}"
)

print(
    "Both fractions simultaneously: "
    "NOT_YET_JUSTIFIED"
)


print("\n" + "=" * 70)
print("DEPENDENCE")
print("=" * 70)

print(
    f"Spearman rho: {rho:.6f}"
)

print(
    f"Dependence classification: {dependence}"
)


print("\n" + "=" * 70)
print("IMPORTANT INTERPRETATION BOUNDARY")
print("=" * 70)

print(
    "Functional-variant fractions describe the composition of "
    "the analysed variant catalogue."
)

print(
    "They are NOT direct measures of fertility effect, "
    "fertility importance, or causality."
)


print("\n" + "=" * 70)
print("OUTPUTS")
print("=" * 70)

print(AUDIT_OUT)
print(QC_OUT)


print("\n" + "=" * 70)

if source_qc_pass:
    print("OVERALL QC: PASS")
else:
    print("OVERALL QC: FAIL")

print("=" * 70)

if not source_qc_pass:
    raise SystemExit(1)
