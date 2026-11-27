#!/usr/bin/env python3

import pandas as pd
from pathlib import Path


# ============================================================
# PHASE 8.9.7.5
# DIRECT FERTILITY EVIDENCE — QUANTIFICATION AUDIT
# ============================================================

ROOT = Path.home() / "Msc_Bioinformatics/notebooks/thesis/Phase4_Bioinformatics"

INPUT_FILE = (
    ROOT
    / "12_candidate_gene_characterization"
    / "phase8_direct_fertility_evidence"
    / "phase8_direct_fertility_evidence_source.csv"
)

OUTPUT_DIR = (
    ROOT
    / "12_candidate_gene_characterization"
    / "phase8_direct_fertility_evidence"
)

AUDIT_FILE = (
    OUTPUT_DIR
    / "phase8_direct_fertility_quantification_audit.csv"
)


CANDIDATE_GENES = [
    "GDF9",
    "BMP15",
    "FSHR",
    "LHCGR",
    "AMH",
    "ESR1",
    "IGF1",
]


# ============================================================
# 1. LOAD AUTHORITATIVE PHASE 8 SOURCE
# ============================================================

if not INPUT_FILE.exists():
    raise FileNotFoundError(
        f"Input file not found:\n{INPUT_FILE}"
    )

df = pd.read_csv(INPUT_FILE)

required = [
    "Study ID",
    "Candidate Gene",
    "Trait",
    "Association Strength",
    "Strength of Evidence",
    "Evidence_Data_Status",
]

missing = [c for c in required if c not in df.columns]

if missing:
    raise ValueError(
        f"Missing required columns: {missing}"
    )


# ============================================================
# 2. ATTACH ALREADY-RECOVERED PHASE 3 CLASSIFICATION
#
# These are NOT recreated here.
# They were recovered directly from Phase 3 Cell 619.
# ============================================================

phase3_classification = pd.DataFrame(
    [
        [35, "FSHR", "AFC",
         "Not reported",
         "No significant association"],

        [35, "FSHR", "CI",
         "Not reported",
         "No significant association"],

        [173, "IGF1", "AFC",
         "Mixed",
         "No significant association"],

        [29, "IGF1", "CI",
         "Mixed",
         "Not reported"],

        [173, "IGF1", "CI",
         "Significant",
         "Favourable"],

        [173, "IGF1", "DO",
         "Mixed",
         "Favourable"],

        [35, "LHCGR", "AFC",
         "Not reported",
         "No significant association"],

        [35, "LHCGR", "CI",
         "Not reported",
         "No significant association"],

        [81, "LHCGR", "CI",
         "Mixed",
         "Favourable"],
    ],
    columns=[
        "Study ID",
        "Candidate Gene",
        "Trait",
        "Significance Classification",
        "Final Direction",
    ],
)


# ============================================================
# 3. MERGE CLASSIFICATION WITH SOURCE
# ============================================================

df = df.merge(
    phase3_classification,
    on=["Study ID", "Candidate Gene", "Trait"],
    how="left",
)


# ============================================================
# 4. QC OF CLASSIFICATION RECOVERY
# ============================================================

if len(df) != 9:
    raise ValueError(
        f"Expected 9 direct-fertility records, found {len(df)}."
    )

if df[
    ["Study ID", "Candidate Gene", "Trait"]
].duplicated().any():
    raise ValueError(
        "Duplicate Study × Candidate × Trait records detected."
    )

classification_missing = df[
    "Significance Classification"
].isna().sum()

direction_missing = df[
    "Final Direction"
].isna().sum()

if classification_missing != 0:
    raise ValueError(
        f"Classification missing for {classification_missing} records."
    )

if direction_missing != 0:
    raise ValueError(
        f"Direction missing for {direction_missing} records."
    )


# ============================================================
# 5. BASIC EVIDENCE STRUCTURE
# ============================================================

rows = []


def add_result(
    criterion,
    observation,
    implication,
    quantitative_role,
):
    rows.append(
        {
            "Criterion": criterion,
            "Observation": observation,
            "Implication": implication,
            "Quantitative_Role": quantitative_role,
        }
    )


# ============================================================
# 6. RECORD-LEVEL COMPLETENESS
# ============================================================

n_records = len(df)

n_complete_strength = (
    df["Association Strength"].notna()
    & df["Strength of Evidence"].notna()
).sum()

n_missing_strength = n_records - n_complete_strength

add_result(
    "Record-level evidence completeness",
    f"{n_complete_strength} of {n_records} records have "
    "Association Strength and Strength of Evidence; "
    f"{n_missing_strength} record lacks these fields.",
    "A complete numerical representation cannot treat every "
    "candidate × trait record identically without explicitly "
    "handling unavailable evidence.",
    "Limitation",
)


# ============================================================
# 7. DIRECTIONAL EVIDENCE
# ============================================================

direction_counts = (
    df["Final Direction"]
    .value_counts()
    .to_dict()
)

add_result(
    "Direction availability",
    str(direction_counts),
    "Direction is categorical and heterogeneous across records. "
    "It should not automatically be converted to arbitrary "
    "positive/negative numerical values.",
    "Characterisation / possible later transformation",
)


# ============================================================
# 8. SIGNIFICANCE INFORMATION
# ============================================================

significance_counts = (
    df["Significance Classification"]
    .value_counts()
    .to_dict()
)

add_result(
    "Significance classification",
    str(significance_counts),
    "Significance information is available at record level, "
    "but includes Not reported and Mixed classifications. "
    "A universal numerical significance score would require "
    "additional assumptions.",
    "Evidence-state / strength determinant",
)


# ============================================================
# 9. ASSOCIATION STRENGTH
# ============================================================

association_counts = (
    df["Association Strength"]
    .fillna("Not recovered")
    .value_counts()
    .to_dict()
)

add_result(
    "Association strength",
    str(association_counts),
    "Association strength provides qualitative ordered "
    "information, but the source does not define numerical "
    "distances between Weak, Moderate and Strong.",
    "Potential ordinal representation; not yet numerical",
)


# ============================================================
# 10. STRENGTH OF EVIDENCE
# ============================================================

evidence_strength_counts = (
    df["Strength of Evidence"]
    .fillna("Not recovered")
    .value_counts()
    .to_dict()
)

add_result(
    "Strength of evidence",
    str(evidence_strength_counts),
    "Strength of Evidence provides qualitative ordered "
    "information, but the source does not define numerical "
    "distances between evidence categories.",
    "Potential ordinal representation; not yet numerical",
)


# ============================================================
# 11. STUDY COUNT
# ============================================================

study_counts = (
    df.groupby("Candidate Gene")["Study ID"]
    .nunique()
    .reindex(CANDIDATE_GENES, fill_value=0)
)

add_result(
    "Number of supporting studies",
    str(study_counts.to_dict()),
    "Study count represents evidence breadth and does not "
    "automatically establish evidence strength.",
    "Descriptive / breadth",
)


# ============================================================
# 12. TRAIT BREADTH
# ============================================================

trait_counts = (
    df.groupby("Candidate Gene")["Trait"]
    .nunique()
    .reindex(CANDIDATE_GENES, fill_value=0)
)

add_result(
    "Trait breadth",
    str(trait_counts.to_dict()),
    "AFC, CI and DO coverage differs between candidates. "
    "Trait breadth remains descriptive and should not "
    "automatically generate points.",
    "Descriptive / context",
)


# ============================================================
# 13. MULTI-STUDY CONSISTENCY
# ============================================================

multi_study = (
    df.groupby(["Candidate Gene", "Trait"])["Study ID"]
    .nunique()
)

multi_study_cases = multi_study[multi_study > 1]

add_result(
    "Multi-study consistency",
    str(multi_study_cases.to_dict()),
    "Multiple studies can provide concordant, discordant or "
    "incompletely characterised findings. Simple averaging "
    "could conceal this structure.",
    "Qualitative consistency determinant",
)


# ============================================================
# 14. UNAVAILABLE EVIDENCE
# ============================================================

missing_strength_records = df[
    df["Strength of Evidence"].isna()
]

add_result(
    "Unavailable record-level information",
    str(
        missing_strength_records[
            ["Study ID", "Candidate Gene", "Trait"]
        ].to_dict("records")
    ),
    "Unavailable information remains distinct from neutral "
    "or non-significant evidence.",
    "Availability / provenance",
)


# ============================================================
# 15. TEST REPRESENTATION OPTIONS
# ============================================================

add_result(
    "Option A — categorical representation",
    "State, direction, strength, consistency and breadth "
    "can be retained without numerical transformation.",
    "Fully supported by the current evidence structure.",
    "SUPPORTED",
)

add_result(
    "Option B — ordinal evidence-strength representation",
    "Association Strength and Strength of Evidence have "
    "ordered qualitative categories, but no documented "
    "numerical spacing.",
    "Potentially defensible if the ordinal mapping is "
    "explicitly justified independently of candidate ranking.",
    "CONDITIONALLY SUPPORTED",
)

add_result(
    "Option C — direct additive numerical score",
    "Would require numerical mapping of categorical "
    "direction, significance, association strength and/or "
    "evidence strength.",
    "Not currently supported without additional "
    "methodological assumptions.",
    "NOT YET SUPPORTED",
)

add_result(
    "Option D — significance/effect formula",
    "P-value and effect-size information contain NR and "
    "heterogeneous textual formats.",
    "A common mathematical transformation cannot be "
    "justified from the recovered source alone.",
    "NOT SUPPORTED",
)


add_result(
    "Option E — study-count score",
    str(study_counts.to_dict()),
    "Study count reflects breadth rather than necessarily "
    "stronger evidence. It should not be used as an automatic "
    "quantitative score.",
    "NOT SUPPORTED",
)

# ============================================================
# 16. CANDIDATE DISCRIMINATION
# ============================================================

discriminating = (
    df.groupby("Candidate Gene")
    .agg(
        Records=("Study ID", "size"),
        Studies=("Study ID", "nunique"),
        Traits=("Trait", "nunique"),
        Significant=(
            "Significance Classification",
            lambda x: (x == "Significant").sum(),
        ),
        Favourable=(
            "Final Direction",
            lambda x: (x == "Favourable").sum(),
        ),
        Moderate_or_Strong=(
            "Strength of Evidence",
            lambda x: x.isin(
                ["Moderate", "Strong"]
            ).sum(),
        ),
    )
    .reindex(CANDIDATE_GENES, fill_value=0)
)

add_result(
    "Candidate discrimination",
    str(discriminating.to_dict("index")),
    "The direct-fertility evidence layer discriminates "
    "among FSHR, LHCGR and IGF1. Four candidates have no "
    "qualifying systematic-review evidence. Absence of "
    "evidence is not interpreted as negative evidence.",
    "Evidence profile / candidate discrimination",
)


# ============================================================
# 17. FINAL AUDIT CONCLUSION
# ============================================================

add_result(
    "8.9.7.5 conclusion",
    "The evidence supports a structured direct-fertility "
    "evidence profile and potentially an ordinal "
    "representation of evidence strength, but does not "
    "independently justify an arbitrary additive numerical "
    "score or formula.",
    "Retain categorical evidence state, direction, strength, "
    "consistency and breadth. Evaluate any ordinal mapping "
    "separately before quantitative integration.",
    "DECISION",
)


# ============================================================
# 18. WRITE AUDIT
# ============================================================

OUTPUT_DIR.mkdir(parents=True, exist_ok=True)

audit = pd.DataFrame(rows)

audit.to_csv(AUDIT_FILE, index=False)


# ============================================================
# 19. REPORT
# ============================================================

print("=" * 75)
print("PHASE 8.9.7.5 — DIRECT FERTILITY QUANTIFICATION AUDIT")
print("=" * 75)

print()
print("Records:", n_records)
print(
    "Records with complete strength fields:",
    n_complete_strength,
)
print(
    "Records without complete strength fields:",
    n_missing_strength,
)

print()
print("Candidate-level structure:")
print(discriminating.to_string())

print()
print("Representation audit:")
print(
    audit[
        ["Criterion", "Quantitative_Role"]
    ].to_string(index=False)
)

print()
print("=" * 75)
print("8.9.7.5 AUDIT COMPLETED")
print("=" * 75)

print()
print("Output:", AUDIT_FILE)
