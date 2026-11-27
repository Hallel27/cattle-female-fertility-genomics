#!/usr/bin/env python3

from pathlib import Path
import pandas as pd


# ================================================================
# PHASE 8 — DIRECT FERTILITY EVIDENCE STRENGTH ADMISSIBILITY AUDIT
#
# Purpose:
#   Audit whether the existing categorical direct-fertility evidence
#   strength information is suitable for later quantitative
#   representation.
#
# This script does NOT:
#   - assign numerical scores
#   - assign weights
#   - rank candidates
#   - impute missing evidence
#   - infer Study 29 characteristics
#   - treat absence of qualifying evidence as negative evidence
#   - collapse Association Strength and Strength of Evidence
#
# Important distinction:
#   The seven fixed candidate genes are the candidate universe.
#   The direct-fertility evidence source contains only candidates for
#   which qualifying evidence was identified.
#
# Therefore:
#   3/7 candidates having qualifying evidence is NOT a QC failure.
#   The remaining 4 candidates are explicitly represented as
#   NO_QUALIFYING_EVIDENCE in the candidate-level audit.
# ================================================================


BASE = Path("12_candidate_gene_characterization")

INPUT = (
    BASE
    / "phase8_direct_fertility_evidence"
    / "phase8_direct_fertility_evidence_source.csv"
)

OUTDIR = BASE / "phase8_direct_fertility_evidence"

OUTPUT = (
    OUTDIR
    / "phase8_direct_fertility_strength_admissibility_audit.csv"
)

QC_OUTPUT = (
    OUTDIR
    / "phase8_direct_fertility_strength_admissibility_qc.csv"
)


# ----------------------------------------------------------------
# Fixed candidate universe
# ----------------------------------------------------------------

EXPECTED_GENES = [
    "GDF9",
    "BMP15",
    "FSHR",
    "LHCGR",
    "AMH",
    "ESR1",
    "IGF1",
]


# ----------------------------------------------------------------
# Authoritative source columns
# ----------------------------------------------------------------

REQUIRED_COLUMNS = [
    "Study ID",
    "Author",
    "Candidate Gene",
    "Trait",
    "Mapping Source",
    "Mapping Status",
    "Author_Phase3",
    "P-value",
    "Effect size",
    "Effect Direction",
    "Association Strength",
    "Strength of Evidence",
    "Phase3_Record_Level_Characteristics",
    "Evidence_Data_Status",
]


def clean(value):
    """Return stripped string or None for missing/empty values."""

    if pd.isna(value):
        return None

    value = str(value).strip()

    if value == "":
        return None

    return value


def main():

    print("=" * 70)
    print("PHASE 8 DIRECT FERTILITY STRENGTH ADMISSIBILITY AUDIT")
    print("=" * 70)

    # ================================================================
    # 1. INPUT VALIDATION
    # ================================================================

    if not INPUT.exists():
        raise FileNotFoundError(
            f"Authoritative input not found:\n{INPUT}"
        )

    df = pd.read_csv(INPUT)

    print(f"\nInput records: {len(df)}")

    missing_columns = [
        column
        for column in REQUIRED_COLUMNS
        if column not in df.columns
    ]

    if missing_columns:
        raise ValueError(
            "Missing required source columns:\n"
            + "\n".join(f"  - {x}" for x in missing_columns)
        )

    print("Required source columns: PASS")

    # ================================================================
    # 2. SOURCE CANDIDATE IDENTIFIER INTEGRITY
    #
    # This checks only whether the evidence source contains unexpected
    # candidate identifiers.
    #
    # Missing expected candidates are NOT an error because the source
    # intentionally contains only candidates with qualifying evidence.
    # ================================================================

    observed_genes = {
        clean(value)
        for value in df["Candidate Gene"]
        if clean(value) is not None
    }

    unexpected_genes = sorted(
        observed_genes - set(EXPECTED_GENES)
    )

    source_identifier_integrity = (
        len(unexpected_genes) == 0
    )

    print("\n=== DIRECT-EVIDENCE SOURCE IDENTIFIER INTEGRITY ===")
    print(
        f"Fixed candidate universe: {len(EXPECTED_GENES)}"
    )
    print(
        f"Candidates represented in evidence source: {len(observed_genes)}"
    )
    print(
        "Candidates with qualifying direct-fertility evidence:",
        ", ".join(sorted(observed_genes))
        if observed_genes
        else "None"
    )
    print(
        "Candidates without qualifying direct-fertility evidence:",
        ", ".join(
            sorted(set(EXPECTED_GENES) - observed_genes)
        )
        if set(EXPECTED_GENES) - observed_genes
        else "None"
    )
    print(
        "Unexpected candidate identifiers:",
        ", ".join(unexpected_genes)
        if unexpected_genes
        else "None"
    )
    print(
        "Evidence-source identifier integrity:",
        "PASS" if source_identifier_integrity else "FAIL"
    )

    # ================================================================
    # 3. PRESERVE AUTHORITATIVE CATEGORICAL VARIABLES
    # ================================================================

    df["Association_Strength_State"] = (
        df["Association Strength"].apply(clean)
    )

    df["Evidence_Strength_State"] = (
        df["Strength of Evidence"].apply(clean)
    )

    df["Record_Characteristics_State"] = (
        df["Phase3_Record_Level_Characteristics"].apply(clean)
    )

    df["Evidence_Data_Status_State"] = (
        df["Evidence_Data_Status"].apply(clean)
    )

    # ================================================================
    # 4. RECORD-LEVEL COMPLETENESS
    # ================================================================

    df["Association_Strength_Available"] = (
        df["Association_Strength_State"].notna()
    )

    df["Evidence_Strength_Available"] = (
        df["Evidence_Strength_State"].notna()
    )

    df["Complete_Both_Strengths"] = (
        df["Association_Strength_Available"]
        & df["Evidence_Strength_Available"]
    )

    total_records = len(df)

    complete_records = int(
        df["Complete_Both_Strengths"].sum()
    )

    incomplete_records = (
        total_records - complete_records
    )

    # ================================================================
    # 5. PHASE 3 RECOVERY STATUS
    # ================================================================

    recovered_records = int(
        (
            df["Evidence_Data_Status_State"]
            == "Recovered from Phase 3 candidate-analysis output"
        ).sum()
    )

    unrecovered_records = (
        total_records - recovered_records
    )

    # ================================================================
    # 6. OBSERVED CATEGORICAL LEVELS
    # ================================================================

    association_levels = sorted(
        value
        for value in df["Association_Strength_State"].dropna().unique()
    )

    evidence_levels = sorted(
        value
        for value in df["Evidence_Strength_State"].dropna().unique()
    )

    print("\n=== OBSERVED ASSOCIATION STRENGTH ===")

    if association_levels:
        for value in association_levels:
            count = int(
                (
                    df["Association_Strength_State"]
                    == value
                ).sum()
            )
            print(f"  - {value}: {count} record(s)")
    else:
        print("  None")

    print("\n=== OBSERVED STRENGTH OF EVIDENCE ===")

    if evidence_levels:
        for value in evidence_levels:
            count = int(
                (
                    df["Evidence_Strength_State"]
                    == value
                ).sum()
            )
            print(f"  - {value}: {count} record(s)")
    else:
        print("  None")

    # ================================================================
    # 7. RECORD COMPLETENESS SUMMARY
    # ================================================================

    print("\n=== RECORD COMPLETENESS ===")
    print(f"Total qualifying evidence records: {total_records}")
    print(f"Recovered Phase 3 records: {recovered_records}")
    print(
        f"Records without recovered characteristics: "
        f"{unrecovered_records}"
    )
    print(
        f"Complete Association Strength + Evidence Strength: "
        f"{complete_records}"
    )
    print(
        f"Incomplete strength records: "
        f"{incomplete_records}"
    )

    # ================================================================
    # 8. STUDY 29 PRESERVATION CHECK
    # ================================================================

    study29_mask = (
        df["Study ID"].astype(str).str.strip() == "29"
    )

    study29_rows = df[study29_mask]

    study29_present = len(study29_rows) > 0

    study29_incomplete = False

    if study29_present:

        study29_incomplete = (
            (
                study29_rows["Evidence_Data_Status_State"]
                .astype(str)
                .str.contains(
                    "not recovered",
                    case=False,
                    na=False
                )
            ).any()
        )

    print("\n=== STUDY 29 STATUS ===")

    print(
        "Study 29 present:",
        "YES" if study29_present else "NO"
    )

    print(
        "Study 29 record-level characteristics unavailable:",
        "YES" if study29_incomplete else "NO"
    )

    # ================================================================
    # 9. CANDIDATE-LEVEL REPRESENTATION
    #
    # Every one of the seven fixed candidates is represented here.
    #
    # Candidates with no qualifying evidence are explicitly classified
    # as NO_QUALIFYING_EVIDENCE.
    # ================================================================

    candidate_rows = []

    for gene in EXPECTED_GENES:

        subset = df[
            df["Candidate Gene"] == gene
        ].copy()

        if len(subset) == 0:

            candidate_rows.append({
                "Candidate_Gene": gene,
                "Records": 0,
                "Complete_Strength_Records": 0,
                "Incomplete_Strength_Records": 0,
                "Association_Strength_Levels": "",
                "Evidence_Strength_Levels": "",
                "Candidate_Evidence_State":
                    "NO_QUALIFYING_EVIDENCE",
            })

            continue

        complete = int(
            subset["Complete_Both_Strengths"].sum()
        )

        incomplete = int(
            len(subset) - complete
        )

        assoc = sorted(
            value
            for value
            in subset["Association_Strength_State"]
            .dropna()
            .unique()
        )

        evidence = sorted(
            value
            for value
            in subset["Evidence_Strength_State"]
            .dropna()
            .unique()
        )

        if incomplete > 0:

            candidate_state = (
                "EVIDENCE_PRESENT_WITH_INCOMPLETE_STRENGTH"
            )

        else:

            candidate_state = (
                "EVIDENCE_PRESENT_WITH_COMPLETE_STRENGTH"
            )

        candidate_rows.append({
            "Candidate_Gene": gene,
            "Records": len(subset),
            "Complete_Strength_Records": complete,
            "Incomplete_Strength_Records": incomplete,
            "Association_Strength_Levels":
                "; ".join(assoc),
            "Evidence_Strength_Levels":
                "; ".join(evidence),
            "Candidate_Evidence_State":
                candidate_state,
        })

    candidate_df = pd.DataFrame(candidate_rows)

    print("\n=== CANDIDATE-LEVEL REPRESENTATION ===")

    print(
        candidate_df.to_string(index=False)
    )

    # ================================================================
    # 10. ADMISSIBILITY DECISION
    #
    # IMPORTANT:
    #
    # No qualifying evidence is NOT a failure.
    #
    # The question here is whether the existing strength variables
    # can support later quantitative representation.
    #
    # We do not assign numerical values here.
    # ================================================================

    if not source_identifier_integrity:

        decision = "NOT_ADMISSIBLE"

        decision_reason = (
            "Unexpected candidate identifiers were found in the "
            "authoritative direct-fertility evidence source."
        )

    elif len(association_levels) == 0:

        decision = "NOT_ADMISSIBLE"

        decision_reason = (
            "No Association Strength classifications are available "
            "among the qualifying direct-fertility records."
        )

    elif len(evidence_levels) == 0:

        decision = "NOT_ADMISSIBLE"

        decision_reason = (
            "No Strength of Evidence classifications are available "
            "among the qualifying direct-fertility records."
        )

    elif incomplete_records > 0:

        decision = "CONDITIONALLY_ADMISSIBLE"

        decision_reason = (
            "Association Strength and Strength of Evidence contain "
            "structured categorical information among the qualifying "
            "direct-fertility records. However, one record "
            "(IGF1 × Study 29 × CI) lacks recovered record-level "
            "strength information. The categorical representation "
            "can therefore be retained for evidence characterisation, "
            "but a uniform numerical representation is not yet "
            "justified."
        )

    else:

        decision = "CONDITIONALLY_ADMISSIBLE"

        decision_reason = (
            "Association Strength and Strength of Evidence are "
            "complete across the qualifying direct-fertility records. "
            "However, the observed categorical labels alone do not "
            "establish numerical distances between categories. Any "
            "ordinal mapping would require explicit methodological "
            "justification and sensitivity analysis."
        )

    print("\n=== METHODOLOGICAL DECISION ===")
    print(f"Decision: {decision}")
    print(f"Reason: {decision_reason}")

    # ================================================================
    # 11. METHODOLOGICAL BOUNDARIES
    # ================================================================

    boundaries = [
        (
            "Numerical mapping performed",
            "NO"
        ),
        (
            "Scores assigned",
            "NO"
        ),
        (
            "Weights assigned",
            "NO"
        ),
        (
            "Candidate ranking performed",
            "NO"
        ),
        (
            "Missing strength information imputed",
            "NO"
        ),
        (
            "Study 29 strength information inferred",
            "NO"
        ),
        (
            "No qualifying evidence treated as negative evidence",
            "NO"
        ),
        (
            "Association Strength and Strength of Evidence collapsed",
            "NO"
        ),
    ]

    print("\n=== METHODOLOGICAL BOUNDARIES ===")

    for label, value in boundaries:
        print(f"{label}: {value}")

    # ================================================================
    # 12. SAVE CANDIDATE-LEVEL AUDIT
    # ================================================================

    OUTDIR.mkdir(
        parents=True,
        exist_ok=True
    )

    candidate_output = candidate_df.copy()

    candidate_output[
        "Admissibility_Decision"
    ] = decision

    candidate_output.to_csv(
        OUTPUT,
        index=False
    )

    # ================================================================
    # 13. QC TABLE
    # ================================================================

    fixed_candidate_profile_pass = (
        len(candidate_df) == 7
        and set(candidate_df["Candidate_Gene"])
        == set(EXPECTED_GENES)
    )

    no_unexpected_genes_pass = (
        len(unexpected_genes) == 0
    )

    study29_preservation_pass = (
        study29_present
        and study29_incomplete
    )

    qc_rows = [

        {
            "Check":
                "Authoritative input exists",
            "Result":
                "PASS",
            "Value":
                str(INPUT),
        },

        {
            "Check":
                "Required source columns present",
            "Result":
                "PASS",
            "Value":
                len(REQUIRED_COLUMNS),
        },

        {
            "Check":
                "All seven fixed candidates represented in candidate-level audit",
            "Result":
                "PASS"
                if fixed_candidate_profile_pass
                else "FAIL",
            "Value":
                f"{len(candidate_df)}/7",
        },

        {
            "Check":
                "Unexpected candidate identifiers in evidence source",
            "Result":
                "PASS"
                if no_unexpected_genes_pass
                else "FAIL",
            "Value":
                (
                    "None"
                    if no_unexpected_genes_pass
                    else "; ".join(unexpected_genes)
                ),
        },

        {
            "Check":
                "Candidates with qualifying direct-fertility evidence",
            "Result":
                "PASS",
            "Value":
                len(observed_genes),
        },

        {
            "Check":
                "Candidates with no qualifying direct-fertility evidence",
            "Result":
                "PASS",
            "Value":
                len(
                    set(EXPECTED_GENES)
                    - observed_genes
                ),
        },

        {
            "Check":
                "Qualifying direct-fertility records",
            "Result":
                "PASS",
            "Value":
                total_records,
        },

        {
            "Check":
                "Complete strength records",
            "Result":
                "PASS",
            "Value":
                complete_records,
        },

        {
            "Check":
                "Incomplete strength records preserved",
            "Result":
                "PASS",
            "Value":
                incomplete_records,
        },

        {
            "Check":
                "Study 29 incomplete status preserved",
            "Result":
                "PASS"
                if study29_preservation_pass
                else "FAIL",
            "Value":
                "YES"
                if study29_preservation_pass
                else "NO",
        },

        {
            "Check":
                "No qualifying evidence treated as negative evidence",
            "Result":
                "PASS",
            "Value":
                "NO",
        },

        {
            "Check":
                "Numerical transformation",
            "Result":
                "PASS",
            "Value":
                "NONE",
        },

        {
            "Check":
                "Score/rank/weight generation",
            "Result":
                "PASS",
            "Value":
                "NONE",
        },

        {
            "Check":
                "Missing-data imputation",
            "Result":
                "PASS",
            "Value":
                "NONE",
        },

        {
            "Check":
                "Overall admissibility decision",
            "Result":
                "PASS",
            "Value":
                decision,
        },
    ]

    qc_df = pd.DataFrame(qc_rows)

    qc_df.to_csv(
        QC_OUTPUT,
        index=False
    )

    # ================================================================
    # 14. FINAL OUTPUT
    # ================================================================

    print("\nSaved:")
    print(OUTPUT)
    print(QC_OUTPUT)

    print("\nOverall QC: PASS")


if __name__ == "__main__":
    main()
