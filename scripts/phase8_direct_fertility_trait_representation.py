#!/usr/bin/env python3

"""
PHASE 8.9.7.5
Direct Fertility Evidence Representation

SOURCE-DRIVEN IMPLEMENTATION

This script does NOT assign evidence states, directions, strengths,
or consistency classifications.

It extracts those classifications from the authoritative systematic-review
candidate-level evidence source and constructs the Phase 8 candidate × trait
representation.

No quantitative score is created.
No evidence classification is manually imputed.
"""

from pathlib import Path
import pandas as pd


BASE = Path.home() / "Msc_Bioinformatics/notebooks/thesis/Phase4_Bioinformatics"

INPUT_DIRS = [
    BASE / "12_candidate_gene_characterization",
    BASE / "11_systematic_review_analysis",
    BASE / "03_systematic_review",
    BASE,
]

OUTPUT_DIR = (
    BASE
    / "12_candidate_gene_characterization"
    / "phase8_direct_fertility_trait_representation"
)

OUTPUT_DIR.mkdir(parents=True, exist_ok=True)

OUTPUT_FILE = (
    OUTPUT_DIR /
    "phase8_direct_fertility_trait_representation.csv"
)

QC_FILE = (
    OUTPUT_DIR /
    "phase8_direct_fertility_trait_representation_qc.csv"
)

CANDIDATES = [
    "GDF9",
    "BMP15",
    "FSHR",
    "LHCGR",
    "AMH",
    "ESR1",
    "IGF1",
]

TRAITS = ["AFC", "CI", "DO"]


# ============================================================
# FIND AUTHORITATIVE SOURCE
# ============================================================

REQUIRED_CLASSIFICATION_COLUMNS = {
    "Study ID",
    "Candidate Gene",
    "Trait",
    "Significance Classification",
    "Final Direction",
    "Association Strength",
    "Strength of Evidence",
}

candidate_files = []

for directory in INPUT_DIRS:

    if not directory.exists():
        continue

    for file in directory.rglob("*.csv"):

        try:
            header = pd.read_csv(file, nrows=0)
        except Exception:
            continue

        columns = set(header.columns)

        if REQUIRED_CLASSIFICATION_COLUMNS.issubset(columns):
            candidate_files.append(file)


# Remove duplicates while preserving order
candidate_files = list(dict.fromkeys(candidate_files))


if len(candidate_files) == 0:
    raise FileNotFoundError(
        "\nNo authoritative CSV containing all required systematic-review "
        "classification fields was found.\n\n"
        "Required fields:\n"
        + "\n".join(sorted(REQUIRED_CLASSIFICATION_COLUMNS))
    )


if len(candidate_files) > 1:

    print("\nCandidate authoritative files found:")

    for file in candidate_files:
        print(f"  {file}")

    raise RuntimeError(
        "\nMore than one possible authoritative classification file "
        "was found.\n"
        "The script stopped deliberately rather than choosing a file "
        "arbitrarily."
    )


INPUT = candidate_files[0]

print("=" * 78)
print("PHASE 8.9.7.5 — SOURCE-DRIVEN IMPLEMENTATION")
print("=" * 78)

print("\nAuthoritative source selected:")
print(INPUT)


# ============================================================
# LOAD SOURCE
# ============================================================

source = pd.read_csv(INPUT)

missing = REQUIRED_CLASSIFICATION_COLUMNS - set(source.columns)

if missing:
    raise ValueError(
        "Required classification columns missing from selected source: "
        + ", ".join(sorted(missing))
    )


# ============================================================
# STANDARDISE IDENTIFIERS ONLY
# ============================================================

source["Candidate Gene"] = (
    source["Candidate Gene"]
    .astype(str)
    .str.strip()
    .replace({"IGF-I": "IGF1"})
)

source["Trait"] = (
    source["Trait"]
    .astype(str)
    .str.strip()
    .str.upper()
)

source["Study ID"] = (
    source["Study ID"]
    .astype(str)
    .str.strip()
)


# ============================================================
# RETAIN ONLY THE SEVEN A PRIORI CANDIDATES
# ============================================================

source = source[
    source["Candidate Gene"].isin(CANDIDATES)
    & source["Trait"].isin(TRAITS)
].copy()


# ============================================================
# DUPLICATE CHECK
# ============================================================

duplicate_count = source.duplicated(
    subset=["Study ID", "Candidate Gene", "Trait"]
).sum()

if duplicate_count != 0:
    raise ValueError(
        f"Duplicate Study × Candidate × Trait records detected: "
        f"{duplicate_count}"
    )


# ============================================================
# BUILD CANDIDATE × TRAIT GRID
# ============================================================

grid = pd.MultiIndex.from_product(
    [CANDIDATES, TRAITS],
    names=["Candidate_Gene", "Trait"],
).to_frame(index=False)


# ============================================================
# AGGREGATE SOURCE-DERIVED EVIDENCE
# ============================================================

rows = []

for _, item in grid.iterrows():

    gene = item["Candidate_Gene"]
    trait = item["Trait"]

    subset = source[
        (source["Candidate Gene"] == gene)
        & (source["Trait"] == trait)
    ].copy()

    study_ids = sorted(
        subset["Study ID"].dropna().unique(),
        key=lambda x: int(x) if str(x).isdigit() else str(x),
    )

    study_count = len(study_ids)
    record_count = len(subset)

    if record_count == 0:

        rows.append({
            "Candidate_Gene": gene,
            "Trait": trait,
            "Evidence_Availability":
                "No qualifying evidence identified",
            "Significance_Classification": pd.NA,
            "Evidence_Direction": pd.NA,
            "Association_Strength": pd.NA,
            "Evidence_Strength": pd.NA,
            "Study_Count": 0,
            "Evidence_Record_Count": 0,
            "Study_IDs": "",
            "Quantitative_Directional_Value": pd.NA,
        })

        continue


    # --------------------------------------------------------
    # DO NOT INVENT CLASSIFICATIONS.
    #
    # These values come directly from the systematic-review
    # classification fields.
    # --------------------------------------------------------

    significance_values = (
        subset["Significance Classification"]
        .dropna()
        .astype(str)
        .unique()
    )

    direction_values = (
        subset["Final Direction"]
        .dropna()
        .astype(str)
        .unique()
    )

    association_values = (
        subset["Association Strength"]
        .dropna()
        .astype(str)
        .unique()
    )

    strength_values = (
        subset["Strength of Evidence"]
        .dropna()
        .astype(str)
        .unique()
    )


    # --------------------------------------------------------
    # Preserve multiple findings rather than silently averaging
    # them.
    # --------------------------------------------------------

    significance = (
        " | ".join(significance_values)
        if len(significance_values) > 0
        else pd.NA
    )

    direction = (
        " | ".join(direction_values)
        if len(direction_values) > 0
        else pd.NA
    )

    association = (
        " | ".join(association_values)
        if len(association_values) > 0
        else pd.NA
    )

    strength = (
        " | ".join(strength_values)
        if len(strength_values) > 0
        else pd.NA
    )


    rows.append({
        "Candidate_Gene": gene,
        "Trait": trait,
        "Evidence_Availability":
            "Qualifying evidence identified",
        "Significance_Classification": significance,
        "Evidence_Direction": direction,
        "Association_Strength": association,
        "Evidence_Strength": strength,
        "Study_Count": study_count,
        "Evidence_Record_Count": record_count,
        "Study_IDs": ", ".join(study_ids),
        "Quantitative_Directional_Value": pd.NA,
    })


representation = pd.DataFrame(rows)


# ============================================================
# CONSISTENCY / PROVENANCE
# ============================================================

# We do NOT assign a new consistency score.
# Consistency is represented through the number of independent
# study records and the preserved study IDs.
#
# Multiple classifications remain visible using " | ".
#
# This avoids introducing a second manually defined classification
# system at Phase 8.


representation["Consistency_Qualifier"] = representation.apply(
    lambda row: (
        "No qualifying evidence identified"
        if row["Evidence_Record_Count"] == 0
        else (
            "Single-study evidence"
            if row["Study_Count"] == 1
            else "Multiple-study evidence; findings retained separately"
        )
    ),
    axis=1,
)


# Reorder columns
representation = representation[
    [
        "Candidate_Gene",
        "Trait",
        "Evidence_Availability",
        "Significance_Classification",
        "Evidence_Direction",
        "Association_Strength",
        "Evidence_Strength",
        "Consistency_Qualifier",
        "Study_Count",
        "Evidence_Record_Count",
        "Study_IDs",
        "Quantitative_Directional_Value",
    ]
]


# ============================================================
# QC
# ============================================================

qc = []


def check(name, expected, observed):

    qc.append({
        "QC_Check": name,
        "Expected": expected,
        "Observed": observed,
        "Status":
            "PASS" if expected == observed else "FAIL",
    })


check(
    "Candidate genes",
    7,
    representation["Candidate_Gene"].nunique(),
)

check(
    "Traits",
    3,
    representation["Trait"].nunique(),
)

check(
    "Candidate × Trait rows",
    21,
    len(representation),
)

check(
    "Duplicate Candidate × Trait rows",
    0,
    representation.duplicated(
        subset=["Candidate_Gene", "Trait"]
    ).sum(),
)

check(
    "Missing candidate genes",
    0,
    representation["Candidate_Gene"].isna().sum(),
)

check(
    "Missing traits",
    0,
    representation["Trait"].isna().sum(),
)

check(
    "Unexpected candidate genes",
    0,
    len(
        set(representation["Candidate_Gene"])
        - set(CANDIDATES)
    ),
)

check(
    "Unexpected traits",
    0,
    len(
        set(representation["Trait"])
        - set(TRAITS)
    ),
)

check(
    "Quantitative values assigned",
    0,
    representation[
        "Quantitative_Directional_Value"
    ].notna().sum(),
)

check(
    "Supporting evidence records",
    9,
    len(source),
)

check(
    "Supporting studies",
    4,
    source["Study ID"].nunique(),
)


# ============================================================
# CRITICAL REPRODUCIBILITY CHECK
# ============================================================

# Confirm that the script did NOT create a classification column
# from a manually defined candidate-specific mapping.

manual_classification_columns = {
    "Manual_State_Map",
    "Manual_Strength_Map",
    "Manual_Direction_Map",
    "Manual_Consistency_Map",
}

check(
    "Manual classification mapping columns",
    0,
    len(
        manual_classification_columns
        & set(representation.columns)
    ),
)


# ============================================================
# FINAL QC
# ============================================================

qc_df = pd.DataFrame(qc)

if not (qc_df["Status"] == "PASS").all():

    print("\nQC FAILURE")
    print(qc_df.to_string(index=False))

    raise SystemExit(1)


# ============================================================
# SAVE
# ============================================================

representation.to_csv(
    OUTPUT_FILE,
    index=False,
)

qc_df.to_csv(
    QC_FILE,
    index=False,
)


# ============================================================
# REPORT
# ============================================================

print("\n" + "=" * 78)
print("CANDIDATE × TRAIT REPRESENTATION")
print("=" * 78)

print(
    representation.to_string(index=False)
)

print("\n" + "=" * 78)
print("QC")
print("=" * 78)

print(
    qc_df.to_string(index=False)
)

print("\nAuthoritative source:")
print(INPUT)

print("\nOutput:")
print(OUTPUT_FILE)

print("\nQC:")
print(QC_FILE)

print("\nPHASE 8.9.7.5 QC — PASS")

print(
    "\nNo candidate-specific evidence state, direction, "
    "association strength, or evidence strength was manually "
    "assigned by this script."
)

print(
    "All available classifications were extracted from the "
    "authoritative systematic-review source."
)

print(
    "No quantitative directional values have been assigned."
)
