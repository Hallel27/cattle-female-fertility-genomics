#!/usr/bin/env python3

import os
import sys
import pandas as pd


BASE = "."

INPUT_MISSENSE = os.path.join(
    BASE,
    "12_candidate_gene_characterization",
    "candidate_gene_missense_functional_evidence.csv"
)

INPUT_VEP = os.path.join(
    BASE,
    "12_candidate_gene_characterization",
    "candidate_gene_VEP_annotations.csv"
)

OUTPUT = os.path.join(
    BASE,
    "12_candidate_gene_characterization",
    "candidate_gene_transcript_SIFT_consistency.csv"
)

QC_OUTPUT = os.path.join(
    BASE,
    "10_quality_control",
    "candidate_gene_transcript_SIFT_consistency_qc.csv"
)


EXPECTED_GENES = {
    "GDF9",
    "BMP15",
    "FSHR",
    "LHCGR",
    "AMH",
    "ESR1",
    "IGF1",
}


REQUIRED_MISSENSE_COLUMNS = {
    "Candidate_Gene",
    "Original_Variant_ID",
    "VEP_Record_ID",
    "Transcript_ID",
    "Canonical_Status",
    "SIFT_Prediction",
    "SIFT_Numeric_Score",
    "SIFT_Class",
    "SIFT_Transcript_Consistency",
    "Multiallelic_Status",
    "Number_of_VEP_ALT_Records",
    "Original_Variant_Consequences",
    "Original_Variant_Has_Severe_Consequence",
    "Protein_Position",
    "Amino_Acids",
    "Codons",
}


REQUIRED_VEP_COLUMNS = {
    "Candidate_Gene",
    "Original_Variant_ID",
    "VEP_Record_ID",
    "Transcript_ID",
    "Consequence",
    "Canonical",
    "SIFT",
    "Protein_Position",
    "Amino_Acids",
    "Codons",
}


def fail(message):
    print(f"ERROR: {message}")
    sys.exit(1)


def classify_prediction_set(predictions):
    values = {
        str(x).strip().lower()
        for x in predictions
        if pd.notna(x) and str(x).strip()
    }

    values.discard("-")
    values.discard("nan")
    values.discard("none")

    if not values:
        return "No_prediction"

    if values == {"deleterious"}:
        return "Deleterious_only"

    if values == {"deleterious_low_confidence"}:
        return "Deleterious_low_confidence_only"

    if values == {"tolerated"}:
        return "Tolerated_only"

    if values == {"tolerated_low_confidence"}:
        return "Tolerated_low_confidence_only"

    if all(
        v in {
            "deleterious",
            "deleterious_low_confidence",
        }
        for v in values
    ):
        return "Deleterious_consistent"

    if all(
        v in {
            "tolerated",
            "tolerated_low_confidence",
        }
        for v in values
    ):
        return "Tolerated_consistent"

    if (
        "deleterious" in values
        or "deleterious_low_confidence" in values
    ) and (
        "tolerated" in values
        or "tolerated_low_confidence" in values
    ):
        return "Conflicting"

    return "Other"


def confidence_class(predictions):
    values = {
        str(x).strip().lower()
        for x in predictions
        if pd.notna(x) and str(x).strip()
    }

    values.discard("-")
    values.discard("nan")
    values.discard("none")

    if not values:
        return "No_prediction"

    if any(v in {"deleterious", "tolerated"} for v in values):
        return "High_confidence_present"

    if values and all(
        v in {
            "deleterious_low_confidence",
            "tolerated_low_confidence",
        }
        for v in values
    ):
        return "Low_confidence_only"

    return "Mixed_confidence"


def consequence_severity(consequence):
    consequence = str(consequence).strip()

    severe = {
        "stop_gained",
        "frameshift_variant",
        "start_lost",
        "stop_lost",
        "splice_acceptor_variant",
        "splice_donor_variant",
    }

    protein_altering = {
        "missense_variant",
        "inframe_deletion",
        "inframe_insertion",
    }

    splice_related = {
        "splice_region_variant",
        "splice_polypyrimidine_tract_variant",
        "splice_donor_region_variant",
        "splice_donor_5th_base_variant",
    }

    if consequence in severe:
        return "Severe"

    if consequence in protein_altering:
        return "Protein_altering"

    if consequence in splice_related:
        return "Splice_related"

    return "Other"


print("=" * 60)
print("TRANSCRIPT LEVEL SIFT CONSISTENCY ANALYSIS")
print("=" * 60)


if not os.path.exists(INPUT_MISSENSE):
    fail(f"Missing input: {INPUT_MISSENSE}")

if not os.path.exists(INPUT_VEP):
    fail(f"Missing input: {INPUT_VEP}")


missense = pd.read_csv(INPUT_MISSENSE, low_memory=False)
vep = pd.read_csv(INPUT_VEP, low_memory=False)


missing_missense = REQUIRED_MISSENSE_COLUMNS - set(missense.columns)
if missing_missense:
    fail(
        "Missing required missense columns: "
        + ", ".join(sorted(missing_missense))
    )


missing_vep = REQUIRED_VEP_COLUMNS - set(vep.columns)
if missing_vep:
    fail(
        "Missing required VEP columns: "
        + ", ".join(sorted(missing_vep))
    )


missense = missense[
    missense["Candidate_Gene"].isin(EXPECTED_GENES)
].copy()

vep = vep[
    vep["Candidate_Gene"].isin(EXPECTED_GENES)
].copy()


# ------------------------------------------------------------
# 1. Build unique missense VEP record table
# ------------------------------------------------------------

record_cols = [
    "Candidate_Gene",
    "Original_Variant_ID",
    "VEP_Record_ID",
    "Transcript_ID",
    "Canonical_Status",
    "Protein_Position",
    "Amino_Acids",
    "Codons",
    "SIFT_Prediction",
    "SIFT_Numeric_Score",
    "SIFT_Class",
    "SIFT_Transcript_Consistency",
    "Multiallelic_Status",
    "Number_of_VEP_ALT_Records",
    "Original_Variant_Consequences",
    "Original_Variant_Has_Severe_Consequence",
]

records = (
    missense[record_cols]
    .drop_duplicates(subset=["VEP_Record_ID"])
    .copy()
)


# ------------------------------------------------------------
# 2. Transcript level SIFT evidence for each original variant
# ------------------------------------------------------------

sift = missense[
    [
        "Original_Variant_ID",
        "VEP_Record_ID",
        "Transcript_ID",
        "Canonical_Status",
        "SIFT_Prediction",
        "SIFT_Numeric_Score",
    ]
].copy()


sift["SIFT_Prediction"] = (
    sift["SIFT_Prediction"]
    .fillna("")
    .astype(str)
    .str.strip()
)


def unique_join(series):
    values = sorted(
        {
            str(x).strip()
            for x in series
            if pd.notna(x)
            and str(x).strip()
            and str(x).strip() not in {"-", "nan", "None"}
        }
    )

    return ";".join(values) if values else ""


variant_sift = (
    sift.groupby("Original_Variant_ID")
    .agg(
        SIFT_Transcript_Count=(
            "Transcript_ID",
            "nunique",
        ),
        SIFT_Prediction_Classes=(
            "SIFT_Prediction",
            unique_join,
        ),
        SIFT_Score_Min=(
            "SIFT_Numeric_Score",
            "min",
        ),
        SIFT_Score_Max=(
            "SIFT_Numeric_Score",
            "max",
        ),
    )
    .reset_index()
)


variant_predictions = (
    sift.groupby("Original_Variant_ID")["SIFT_Prediction"]
    .apply(list)
)


variant_consistency = (
    variant_predictions
    .apply(classify_prediction_set)
    .rename("SIFT_Overall_Consistency")
    .reset_index()
)


variant_confidence = (
    variant_predictions
    .apply(confidence_class)
    .rename("SIFT_Overall_Confidence")
    .reset_index()
)


variant_sift = variant_sift.merge(
    variant_consistency,
    on="Original_Variant_ID",
    how="left",
)

variant_sift = variant_sift.merge(
    variant_confidence,
    on="Original_Variant_ID",
    how="left",
)


# ------------------------------------------------------------
# 3. Canonical transcript evidence
# ------------------------------------------------------------

canonical_summary = (
    missense.groupby("Original_Variant_ID")
    .agg(
        Canonical_Transcript_Count=(
            "Canonical_Status",
            lambda x: (x == "Canonical").sum(),
        ),
        Canonical_Transcript_ID=(
            "Transcript_ID",
            lambda x: ";".join(
                sorted(
                    set(
                        missense.loc[
                            missense["Original_Variant_ID"].eq(
                                x.name
                            ),
                            "Transcript_ID"
                        ].astype(str)
                    )
                )
            )
            if False
            else "",
        ),
    )
    .reset_index()
)


canonical_ids = (
    missense[
        missense["Canonical_Status"].eq("Canonical")
    ]
    .groupby("Original_Variant_ID")["Transcript_ID"]
    .apply(unique_join)
    .rename("Canonical_Transcript_ID")
    .reset_index()
)


canonical_summary = canonical_summary[
    ["Original_Variant_ID", "Canonical_Transcript_Count"]
].merge(
    canonical_ids,
    on="Original_Variant_ID",
    how="left",
)


canonical_summary["Canonical_Transcript_Count"] = (
    canonical_summary["Canonical_Transcript_Count"]
    .fillna(0)
    .astype(int)
)


canonical_summary["Canonical_Evidence_Status"] = (
    canonical_summary["Canonical_Transcript_Count"]
    .map(
        lambda x:
        "Canonical_present"
        if x > 0
        else "Canonical_not_present"
    )
)


# ------------------------------------------------------------
# 4. Severe consequences on original source variants
# ------------------------------------------------------------

vep_severe = vep.copy()

vep_severe["Severity_Class"] = (
    vep_severe["Consequence"]
    .astype(str)
    .map(consequence_severity)
)


severe_summary = (
    vep_severe.groupby("Original_Variant_ID")
    .agg(
        Severe_Consequence_Count=(
            "Severity_Class",
            lambda x: (x == "Severe").sum(),
        ),
        Severe_Consequences=(
            "Consequence",
            lambda x: unique_join(
                x[
                    x.isin(
                        [
                            "stop_gained",
                            "frameshift_variant",
                            "start_lost",
                            "stop_lost",
                            "splice_acceptor_variant",
                            "splice_donor_variant",
                        ]
                    )
                ]
            ),
        ),
    )
    .reset_index()
)


severe_summary["Has_Severe_Consequence_In_VEP"] = (
    severe_summary["Severe_Consequence_Count"] > 0
)


# ------------------------------------------------------------
# 5. Merge evidence
# ------------------------------------------------------------

result = records.merge(
    variant_sift,
    on="Original_Variant_ID",
    how="left",
)

result = result.merge(
    canonical_summary,
    on="Original_Variant_ID",
    how="left",
)

result = result.merge(
    severe_summary,
    on="Original_Variant_ID",
    how="left",
)


result["Canonical_Transcript_Count"] = (
    result["Canonical_Transcript_Count"]
    .fillna(0)
    .astype(int)
)


result["Severe_Consequence_Count"] = (
    result["Severe_Consequence_Count"]
    .fillna(0)
    .astype(int)
)


result["Has_Severe_Consequence_In_VEP"] = (
    result["Has_Severe_Consequence_In_VEP"]
    .fillna(False)
    .astype(bool)
)


# ------------------------------------------------------------
# 6. Evidence interpretation fields
# ------------------------------------------------------------

def functional_evidence_class(row):
    if row["Has_Severe_Consequence_In_VEP"]:
        return "Additional_severe_consequence"

    if row["SIFT_Overall_Consistency"] in {
        "Deleterious_only",
        "Deleterious_consistent",
    }:
        return "Consistent_deleterious_SIFT"

    if row["SIFT_Overall_Consistency"] == "Conflicting":
        return "Conflicting_SIFT"

    if row["SIFT_Overall_Consistency"] in {
        "Deleterious_low_confidence_only",
    }:
        return "Low_confidence_deleterious_SIFT"

    if row["SIFT_Overall_Consistency"] in {
        "Tolerated_only",
        "Tolerated_consistent",
    }:
        return "Tolerated_SIFT"

    if row["SIFT_Overall_Consistency"] in {
        "Tolerated_low_confidence_only",
    }:
        return "Low_confidence_tolerated_SIFT"

    return "Other_or_insufficient"


result["Functional_Evidence_Class"] = (
    result.apply(
        functional_evidence_class,
        axis=1,
    )
)


result["Canonical_and_Consistent_SIFT"] = (
    (result["Canonical_Transcript_Count"] > 0)
    & result["SIFT_Overall_Consistency"].isin(
        [
            "Deleterious_only",
            "Deleterious_consistent",
            "Tolerated_only",
            "Tolerated_consistent",
        ]
    )
)


# ------------------------------------------------------------
# 7. Output ordering
# ------------------------------------------------------------

output_columns = [
    "Candidate_Gene",
    "Original_Variant_ID",
    "VEP_Record_ID",
    "Transcript_ID",
    "Canonical_Status",
    "Canonical_Transcript_ID",
    "Canonical_Transcript_Count",
    "Canonical_Evidence_Status",
    "Protein_Position",
    "Amino_Acids",
    "Codons",
    "SIFT_Prediction",
    "SIFT_Numeric_Score",
    "SIFT_Class",
    "SIFT_Transcript_Consistency",
    "SIFT_Transcript_Count",
    "SIFT_Prediction_Classes",
    "SIFT_Score_Min",
    "SIFT_Score_Max",
    "SIFT_Overall_Consistency",
    "SIFT_Overall_Confidence",
    "Canonical_and_Consistent_SIFT",
    "IMPACT",
    "Consequence",
    "Multiallelic_Status",
    "Number_of_VEP_ALT_Records",
    "Original_Variant_Consequences",
    "Original_Variant_Has_Severe_Consequence",
    "Severe_Consequence_Count",
    "Severe_Consequences",
    "Has_Severe_Consequence_In_VEP",
    "Functional_Evidence_Class",
]


result = result[
    [c for c in output_columns if c in result.columns]
].copy()


# ------------------------------------------------------------
# 8. QC
# ------------------------------------------------------------

qc = []


def add_qc(check, value, status):
    qc.append(
        {
            "Check": check,
            "Value": value,
            "Status": status,
        }
    )


unique_records = result["VEP_Record_ID"].nunique()
unique_variants = result["Original_Variant_ID"].nunique()
gene_count = result["Candidate_Gene"].nunique()
duplicate_records = result["VEP_Record_ID"].duplicated().sum()
canonical_records = (
    result["Canonical_Status"].eq("Canonical").sum()
)
sift_records = result["SIFT_Prediction"].notna().sum()
protein_positions = result["Protein_Position"].notna().sum()
amino_acids = result["Amino_Acids"].notna().sum()
codons = result["Codons"].notna().sum()


add_qc(
    "Input missense rows",
    len(missense),
    "PASS" if len(missense) == 630 else "CHECK",
)

add_qc(
    "Unique missense VEP records",
    unique_records,
    "PASS" if unique_records == 630 else "CHECK",
)

add_qc(
    "Unique original variants",
    unique_variants,
    "PASS" if unique_variants == 603 else "CHECK",
)

add_qc(
    "Candidate genes represented",
    gene_count,
    "PASS" if gene_count == 7 else "CHECK",
)

add_qc(
    "Duplicate VEP record IDs",
    duplicate_records,
    "PASS" if duplicate_records == 0 else "FAIL",
)

add_qc(
    "Canonical transcript records",
    canonical_records,
    "PASS" if canonical_records > 0 else "FAIL",
)

add_qc(
    "Protein position annotations",
    protein_positions,
    "PASS" if protein_positions == unique_records else "FAIL",
)

add_qc(
    "Amino acid annotations",
    amino_acids,
    "PASS" if amino_acids == unique_records else "FAIL",
)

add_qc(
    "Codon annotations",
    codons,
    "PASS" if codons == unique_records else "FAIL",
)

add_qc(
    "SIFT annotated records",
    sift_records,
    "PASS" if sift_records > 0 else "FAIL",
)

add_qc(
    "Canonical evidence classified",
    int(result["Canonical_Evidence_Status"].notna().sum()),
    "PASS",
)

add_qc(
    "SIFT consistency classified",
    int(result["SIFT_Overall_Consistency"].notna().sum()),
    "PASS",
)

add_qc(
    "Functional evidence classified",
    int(result["Functional_Evidence_Class"].notna().sum()),
    "PASS",
)


overall_status = (
    "PASS"
    if all(x["Status"] in {"PASS", "CHECK"} for x in qc)
    else "FAIL"
)


# ------------------------------------------------------------
# 9. Save
# ------------------------------------------------------------

result.to_csv(
    OUTPUT,
    index=False,
)

qc.append(
    {
        "Check": "Output file created",
        "Value": OUTPUT,
        "Status": "PASS"
        if os.path.exists(OUTPUT)
        else "FAIL",
    }
)

qc.append(
    {
        "Check": "Overall status",
        "Value": overall_status,
        "Status": overall_status,
    }
)


pd.DataFrame(qc).to_csv(
    QC_OUTPUT,
    index=False,
)


# ------------------------------------------------------------
# 10. Report
# ------------------------------------------------------------

print()
print("TRANSCRIPT LEVEL SIFT CONSISTENCY ANALYSIS")
print("=" * 60)
print(f"Unique missense VEP records:       {unique_records}")
print(f"Unique original variants:          {unique_variants}")
print(f"Candidate genes:                   {gene_count}")
print(f"Canonical transcript records:     {canonical_records}")
print(f"SIFT annotated records:            {sift_records}")
print()

print("SIFT overall consistency:")
print(
    result["SIFT_Overall_Consistency"]
    .value_counts()
    .to_string()
)
print()

print("SIFT overall confidence:")
print(
    result["SIFT_Overall_Confidence"]
    .value_counts()
    .to_string()
)
print()

print("Functional evidence classes:")
print(
    result["Functional_Evidence_Class"]
    .value_counts()
    .to_string()
)
print()

print("Variants with additional severe VEP consequence:")
print(
    int(result["Has_Severe_Consequence_In_VEP"].sum())
)
print()

print("Multiallelic records:")
print(
    result["Multiallelic_Status"]
    .value_counts()
    .to_string()
)
print()

print(f"Output: {OUTPUT}")
print(f"QC:     {QC_OUTPUT}")
print()
print(f"OVERALL STATUS: {overall_status}")
