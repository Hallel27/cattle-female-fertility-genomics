#!/usr/bin/env python3

import pandas as pd
from pathlib import Path


# ============================================================
# PHASE 8 — DIRECT FERTILITY EVIDENCE SOURCE
# ============================================================

ROOT = Path.home() / "Msc_Bioinformatics/notebooks/thesis/Phase4_Bioinformatics"

INPUT_CORRECTED = (
    ROOT
    / "12_candidate_gene_characterization"
    / "phase8_candidate_level_evidence"
    / "candidate_level_review_evidence.csv"
)

OUTPUT_DIR = (
    ROOT
    / "12_candidate_gene_characterization"
    / "phase8_direct_fertility_evidence"
)

OUTPUT_FILE = OUTPUT_DIR / "phase8_direct_fertility_evidence_source.csv"
QC_FILE = OUTPUT_DIR / "phase8_direct_fertility_evidence_source_qc.csv"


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
# 1. AUTHORITATIVE PHASE 3 RECORD-LEVEL DATA
#    Recovered directly from Cell 616 output.
# ============================================================

phase3_records = [
    [35, "Abeygunawardana et al", "FSHR", "AFC",
     "NR", "NR",
     "No significant effect on AFC or CI",
     "Weak", "Moderate"],

    [35, "Abeygunawardana et al", "FSHR", "CI",
     "NR", "NR",
     "No significant effect on AFC or CI",
     "Weak", "Moderate"],

    [173, "Saleh et al", "IGF1", "AFC",
     "IGF-I genotype comparison: p = 0.312 (not significant)",
     "NR",
     "No significant difference among IGF-I genotypes",
     "Moderate", "Moderate"],

    [173, "Saleh et al", "IGF1", "CI",
     "IGF-I genotype comparison: p ≤ 0.01",
     "NR",
     "IGF-I TC genotype: shortest calving interval",
     "Moderate", "Moderate"],

    [173, "Saleh et al", "IGF1", "DO",
     "IGF-I genotype comparison: p ≤ 0.01",
     "NR",
     "IGF-I TC genotype: fewest days open",
     "Moderate", "Moderate"],

    [35, "Abeygunawardana et al", "LHCGR", "AFC",
     "NR", "NR",
     "No significant effect on AFC or CI",
     "Weak", "Moderate"],

    [35, "Abeygunawardana et al", "LHCGR", "CI",
     "NR", "NR",
     "No significant effect on AFC or CI",
     "Weak", "Moderate"],

    [81, "Hastings et al", "LHCGR", "CI",
     "P < 0.05 (all bulls and >30 daughters); P < 0.01 ...",
     "−2.58 days (All bulls), −2.97 days (>30 daughters) ...",
     "LHCGRZ decreased calving interval (favorable fertility ...)",
     "Moderate", "Strong"],
]

phase3_columns = [
    "Study ID",
    "Author",
    "Candidate Gene",
    "Trait",
    "P-value",
    "Effect size",
    "Effect Direction",
    "Association Strength",
    "Strength of Evidence",
]

phase3 = pd.DataFrame(
    phase3_records,
    columns=phase3_columns
)


# ============================================================
# 2. LOAD CORRECTED NINE-RECORD CANDIDATE EVIDENCE SET
# ============================================================

if not INPUT_CORRECTED.exists():
    raise FileNotFoundError(
        f"Corrected candidate evidence file not found:\n{INPUT_CORRECTED}"
    )

candidate = pd.read_csv(INPUT_CORRECTED)

candidate = candidate[
    [
        "Study ID",
        "Author",
        "Candidate Gene",
        "Trait",
        "Mapping Source",
        "Mapping Status",
    ]
].copy()

candidate["Candidate Gene"] = (
    candidate["Candidate Gene"]
    .astype(str)
    .str.strip()
    .replace({"IGF-I": "IGF1"})
)

candidate["Trait"] = candidate["Trait"].astype(str).str.strip()


# ============================================================
# 3. MERGE — DO NOT INVENT MISSING STUDY 29 VALUES
# ============================================================

merged = candidate.merge(
    phase3,
    on=["Study ID", "Candidate Gene", "Trait"],
    how="left",
    suffixes=("", "_Phase3")
)


# ============================================================
# 4. EXPLICIT PROVENANCE STATUS
# ============================================================

merged["Phase3_Record_Level_Characteristics"] = (
    merged["Association Strength"].notna()
    & merged["Strength of Evidence"].notna()
)

merged["Evidence_Data_Status"] = merged[
    "Phase3_Record_Level_Characteristics"
].map({
    True: "Recovered from Phase 3 candidate-analysis output",
    False: "Candidate mapping recovered; record-level Phase 3 characteristics not recovered"
})


# ============================================================
# 5. QC
# ============================================================

qc = []

qc.append(["Corrected candidate records", len(candidate), 9, "PASS"
           if len(candidate) == 9 else "FAIL"])

qc.append([
    "Phase 3 record-level records",
    len(phase3),
    8,
    "PASS" if len(phase3) == 8 else "FAIL"
])

qc.append([
    "Final merged records",
    len(merged),
    9,
    "PASS" if len(merged) == 9 else "FAIL"
])

qc.append([
    "Candidate genes represented",
    merged["Candidate Gene"].nunique(),
    3,
    "PASS" if merged["Candidate Gene"].nunique() == 3 else "FAIL"
])

qc.append([
    "Study 29 IGF1 CI record retained",
    int(
        (
            (merged["Study ID"] == 29)
            & (merged["Candidate Gene"] == "IGF1")
            & (merged["Trait"] == "CI")
        ).sum()
    ),
    1,
    "PASS"
    if (
        (
            (merged["Study ID"] == 29)
            & (merged["Candidate Gene"] == "IGF1")
            & (merged["Trait"] == "CI")
        ).sum() == 1
    )
    else "FAIL"
])

qc.append([
    "Records with recovered Phase 3 characteristics",
    int(merged["Phase3_Record_Level_Characteristics"].sum()),
    8,
    "PASS"
    if merged["Phase3_Record_Level_Characteristics"].sum() == 8
    else "FAIL"
])

qc.append([
    "Records without recovered Phase 3 characteristics",
    int((~merged["Phase3_Record_Level_Characteristics"]).sum()),
    1,
    "PASS"
    if (~merged["Phase3_Record_Level_Characteristics"]).sum() == 1
    else "FAIL"
])

qc.append([
    "Duplicate Study × Candidate × Trait records",
    int(
        merged[
            ["Study ID", "Candidate Gene", "Trait"]
        ].duplicated().sum()
    ),
    0,
    "PASS"
    if (
        merged[
            ["Study ID", "Candidate Gene", "Trait"]
        ].duplicated().sum() == 0
    )
    else "FAIL"
])


qc_df = pd.DataFrame(
    qc,
    columns=["QC_Check", "Observed", "Expected", "Status"]
)


# ============================================================
# 6. WRITE OUTPUTS
# ============================================================

OUTPUT_DIR.mkdir(parents=True, exist_ok=True)

merged.to_csv(OUTPUT_FILE, index=False)
qc_df.to_csv(QC_FILE, index=False)


# ============================================================
# 7. REPORT
# ============================================================

print("=" * 75)
print("PHASE 8 — DIRECT FERTILITY EVIDENCE SOURCE")
print("=" * 75)

print()
print("Final records:", len(merged))
print("Phase 3 characteristics recovered:", 
      int(merged["Phase3_Record_Level_Characteristics"].sum()))
print("Record-level characteristics not recovered:",
      int((~merged["Phase3_Record_Level_Characteristics"]).sum()))

print()
print("Evidence status:")
print(
    merged[
        [
            "Study ID",
            "Candidate Gene",
            "Trait",
            "Association Strength",
            "Strength of Evidence",
            "Evidence_Data_Status",
        ]
    ].to_string(index=False)
)

print()
print("QC:")
print(qc_df.to_string(index=False))

if not (qc_df["Status"] == "PASS").all():
    raise RuntimeError("QC FAILED — output should not be treated as valid.")

print()
print("PHASE 8 DIRECT FERTILITY EVIDENCE SOURCE QC — PASS")
print()
print("Output:", OUTPUT_FILE)
print("QC:", QC_FILE)
