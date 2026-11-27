#!/usr/bin/env python3

import pandas as pd
from pathlib import Path


BASE = Path.home() / "Msc_Bioinformatics/notebooks/thesis/Phase4_Bioinformatics"

MISSENSE_INPUT = (
    BASE
    / "12_candidate_gene_characterization"
    / "candidate_gene_missense_variants.csv"
)

VEP_INPUT = (
    BASE
    / "12_candidate_gene_characterization"
    / "candidate_gene_VEP_annotations.csv"
)

OUTPUT = (
    BASE
    / "12_candidate_gene_characterization"
    / "candidate_gene_missense_functional_evidence.csv"
)

QC_OUTPUT = (
    BASE
    / "10_quality_control"
    / "candidate_gene_missense_functional_evidence_qc.csv"
)

CANDIDATE_GENES = {
    "GDF9",
    "BMP15",
    "FSHR",
    "LHCGR",
    "AMH",
    "ESR1",
    "IGF1",
}

SEVERE_CONSEQUENCES = {
    "stop_gained",
    "frameshift_variant",
    "start_lost",
    "stop_lost",
}


def classify_sift(value):
    if pd.isna(value):
        return "Missing"

    text = str(value).strip()

    if text == "" or text == "-":
        return "Missing"

    if text.startswith("deleterious_low_confidence"):
        return "Deleterious_low_confidence"

    if text.startswith("deleterious"):
        return "Deleterious"

    if text.startswith("tolerated_low_confidence"):
        return "Tolerated_low_confidence"

    if text.startswith("tolerated"):
        return "Tolerated"

    return "Other"


def extract_sift_score(value):
    if pd.isna(value):
        return None

    text = str(value).strip()

    if text == "" or text == "-":
        return None

    if "(" not in text or ")" not in text:
        return None

    try:
        score_text = text.split("(", 1)[1].split(")", 1)[0]
        return float(score_text)
    except (ValueError, IndexError):
        return None


def summarize_sift(values):
    classes = set()

    for value in values:
        classification = classify_sift(value)

        if classification != "Missing":
            classes.add(classification)

    if not classes:
        return "No_SIFT_prediction"

    damaging = {
        "Deleterious",
        "Deleterious_low_confidence",
    }

    tolerated = {
        "Tolerated",
        "Tolerated_low_confidence",
    }

    has_damaging = bool(classes.intersection(damaging))
    has_tolerated = bool(classes.intersection(tolerated))

    if has_damaging and has_tolerated:
        return "Conflicting"

    if has_damaging:
        return "Deleterious_only"

    if has_tolerated:
        return "Tolerated_only"

    return "Other"


def main():

    # ---------------------------------------------------------
    # 1. Check input files
    # ---------------------------------------------------------

    if not MISSENSE_INPUT.exists():
        raise FileNotFoundError(
            f"Missense input not found: {MISSENSE_INPUT}"
        )

    if not VEP_INPUT.exists():
        raise FileNotFoundError(
            f"VEP annotation input not found: {VEP_INPUT}"
        )

    missense = pd.read_csv(MISSENSE_INPUT)
    vep = pd.read_csv(VEP_INPUT)

    # ---------------------------------------------------------
    # 2. Validate input schemas
    # ---------------------------------------------------------

    required_missense = [
        "Candidate_Gene",
        "Original_Variant_ID",
        "VEP_Record_ID",
        "VEP_Location",
        "VEP_Allele",
        "Gene_ID",
        "Transcript_ID",
        "Consequence",
        "IMPACT",
        "Protein_Position",
        "Amino_Acids",
        "Codons",
        "Protein_ID",
        "SIFT",
        "SIFT_Prediction",
        "SIFT_Score",
        "Canonical",
        "Biotype",
        "Variant_Class",
        "Reference_Allele",
        "Alternate_Allele",
        "Representation",
        "Transcript_Annotation_Count",
        "Multiple_Transcript_Annotations",
    ]

    required_vep = [
        "Candidate_Gene",
        "Original_Variant_ID",
        "VEP_Record_ID",
        "VEP_Location",
        "VEP_Allele",
        "Gene_ID",
        "Transcript_ID",
        "Feature_Type",
        "Consequence",
        "IMPACT",
        "Distance",
        "Strand",
        "Variant_Class",
        "Symbol",
        "Biotype",
        "Canonical",
        "Protein_ID",
        "SIFT",
        "Reference_Allele",
        "Alternate_Allele",
        "Alternate_Index",
        "Representation",
    ]

    missing_missense = [
        column
        for column in required_missense
        if column not in missense.columns
    ]

    missing_vep = [
        column
        for column in required_vep
        if column not in vep.columns
    ]

    if missing_missense:
        raise ValueError(
            "Required missense columns missing: "
            + ", ".join(missing_missense)
        )

    if missing_vep:
        raise ValueError(
            "Required VEP columns missing: "
            + ", ".join(missing_vep)
        )

    # ---------------------------------------------------------
    # 3. Restrict to the seven candidate genes
    # ---------------------------------------------------------

    missense = missense[
        missense["Candidate_Gene"].isin(CANDIDATE_GENES)
    ].copy()

    vep = vep[
        vep["Candidate_Gene"].isin(CANDIDATE_GENES)
    ].copy()

    # ---------------------------------------------------------
    # 4. One row per unique allele-specific missense record
    # ---------------------------------------------------------

    missense = missense.drop_duplicates(
        subset=["VEP_Record_ID"]
    ).copy()

    # ---------------------------------------------------------
    # 5. Determine multiallelic status
    # ---------------------------------------------------------

    alt_counts = (
        vep.groupby("Original_Variant_ID")["Alternate_Index"]
        .nunique()
        .reset_index()
    )

    alt_counts = alt_counts.rename(
        columns={
            "Alternate_Index": "Number_of_VEP_ALT_Records"
        }
    )

    missense = missense.merge(
        alt_counts,
        on="Original_Variant_ID",
        how="left",
    )

    missense["Number_of_VEP_ALT_Records"] = (
        missense["Number_of_VEP_ALT_Records"]
        .fillna(1)
        .astype(int)
    )

    missense["Multiallelic_Status"] = "Biallelic_or_single_ALT"

    missense.loc[
        missense["Number_of_VEP_ALT_Records"] > 1,
        "Multiallelic_Status"
    ] = "Multiallelic_source_variant"

    # ---------------------------------------------------------
    # 6. Canonical transcript status
    # ---------------------------------------------------------

    missense["Canonical_Status"] = "Non_canonical"

    missense.loc[
        missense["Canonical"]
        .fillna("")
        .astype(str)
        .str.upper()
        .eq("YES"),
        "Canonical_Status"
    ] = "Canonical"

    # ---------------------------------------------------------
    # 7. SIFT classification
    # ---------------------------------------------------------

    missense["SIFT_Class"] = missense["SIFT"].apply(
        classify_sift
    )

    missense["SIFT_Numeric_Score"] = missense["SIFT"].apply(
        extract_sift_score
    )

    # ---------------------------------------------------------
    # 8. SIFT consistency across transcript annotations
    # ---------------------------------------------------------

    sift_consistency = (
        missense.groupby("VEP_Record_ID")["SIFT"]
        .apply(summarize_sift)
        .reset_index()
    )

    sift_consistency = sift_consistency.rename(
        columns={
            "SIFT": "SIFT_Transcript_Consistency"
        }
    )

    missense = missense.merge(
        sift_consistency,
        on="VEP_Record_ID",
        how="left",
    )

    # ---------------------------------------------------------
    # 9. Severe consequences for original variants
    # ---------------------------------------------------------

    vep["Severe_Consequence"] = (
        vep["Consequence"]
        .astype(str)
        .isin(SEVERE_CONSEQUENCES)
    )

    severe_by_source = (
        vep.groupby("Original_Variant_ID")["Severe_Consequence"]
        .any()
        .reset_index()
    )

    severe_by_source = severe_by_source.rename(
        columns={
            "Severe_Consequence":
            "Original_Variant_Has_Severe_Consequence"
        }
    )

    missense = missense.merge(
        severe_by_source,
        on="Original_Variant_ID",
        how="left",
    )

    missense[
        "Original_Variant_Has_Severe_Consequence"
    ] = (
        missense[
            "Original_Variant_Has_Severe_Consequence"
        ]
        .fillna(False)
        .astype(bool)
    )

    # ---------------------------------------------------------
    # 10. All candidate-gene consequences for each source variant
    # ---------------------------------------------------------

    consequence_summary = (
        vep.groupby("Original_Variant_ID")["Consequence"]
        .apply(
            lambda values: ";".join(
                sorted(
                    set(
                        values
                        .dropna()
                        .astype(str)
                    )
                )
            )
        )
        .reset_index()
    )

    consequence_summary = consequence_summary.rename(
        columns={
            "Consequence":
            "Original_Variant_Consequences"
        }
    )

    missense = missense.merge(
        consequence_summary,
        on="Original_Variant_ID",
        how="left",
    )

    # ---------------------------------------------------------
    # 11. Whether canonical transcript is affected
    # ---------------------------------------------------------

    canonical_by_record = (
        missense.groupby("VEP_Record_ID")["Canonical_Status"]
        .apply(
            lambda values:
            (values == "Canonical").any()
        )
        .reset_index()
    )

    canonical_by_record = canonical_by_record.rename(
        columns={
            "Canonical_Status":
            "Canonical_Transcript_Affected"
        }
    )

    missense = missense.merge(
        canonical_by_record,
        on="VEP_Record_ID",
        how="left",
    )

    # ---------------------------------------------------------
    # 12. Final column organization
    # ---------------------------------------------------------

    output_columns = [
        "Candidate_Gene",
        "Original_Variant_ID",
        "VEP_Record_ID",
        "VEP_Location",
        "Reference_Allele",
        "Alternate_Allele",
        "VEP_Allele",
        "Gene_ID",
        "Transcript_ID",
        "Canonical",
        "Canonical_Status",
        "Canonical_Transcript_Affected",
        "Protein_ID",
        "Protein_Position",
        "Amino_Acids",
        "Codons",
        "SIFT",
        "SIFT_Prediction",
        "SIFT_Score",
        "SIFT_Class",
        "SIFT_Numeric_Score",
        "SIFT_Transcript_Consistency",
        "IMPACT",
        "Consequence",
        "Transcript_Annotation_Count",
        "Multiple_Transcript_Annotations",
        "Variant_Class",
        "Representation",
        "Number_of_VEP_ALT_Records",
        "Multiallelic_Status",
        "Original_Variant_Consequences",
        "Original_Variant_Has_Severe_Consequence",
        "Biotype",
    ]

    output_columns = [
        column
        for column in output_columns
        if column in missense.columns
    ]

    result = missense[output_columns].copy()

    result = result.sort_values(
        by=[
            "Candidate_Gene",
            "VEP_Location",
            "VEP_Record_ID",
        ]
    ).reset_index(drop=True)

    # ---------------------------------------------------------
    # 13. Save output
    # ---------------------------------------------------------

    OUTPUT.parent.mkdir(
        parents=True,
        exist_ok=True
    )

    result.to_csv(
        OUTPUT,
        index=False
    )

    # ---------------------------------------------------------
    # 14. QC
    # ---------------------------------------------------------

    qc = []

    def add_qc(check, value, status):
        qc.append(
            {
                "Check": check,
                "Value": value,
                "Status": status,
            }
        )

    unique_records = result[
        "VEP_Record_ID"
    ].nunique()

    unique_source_variants = result[
        "Original_Variant_ID"
    ].nunique()

    candidate_gene_count = result[
        "Candidate_Gene"
    ].nunique()

    duplicate_count = result[
        "VEP_Record_ID"
    ].duplicated().sum()

    canonical_count = (
        result["Canonical_Status"]
        == "Canonical"
    ).sum()

    protein_position_count = result[
        "Protein_Position"
    ].notna().sum()

    amino_acid_count = result[
        "Amino_Acids"
    ].notna().sum()

    codon_count = result[
        "Codons"
    ].notna().sum()

    sift_count = result[
        "SIFT"
    ].notna().sum()

    add_qc(
        "Missense input rows",
        len(missense),
        "PASS" if len(missense) > 0 else "FAIL"
    )

    add_qc(
        "Unique missense VEP records",
        unique_records,
        "PASS" if unique_records == 630 else "REVIEW"
    )

    add_qc(
        "Unique original variants represented",
        unique_source_variants,
        "PASS"
        if unique_source_variants > 0
        else "FAIL"
    )

    add_qc(
        "Candidate genes represented",
        candidate_gene_count,
        "PASS"
        if candidate_gene_count == 7
        else "FAIL"
    )

    add_qc(
        "Duplicate VEP record IDs",
        duplicate_count,
        "PASS"
        if duplicate_count == 0
        else "FAIL"
    )

    add_qc(
        "Canonical transcript records",
        canonical_count,
        "PASS"
        if canonical_count > 0
        else "REVIEW"
    )

    add_qc(
        "Protein position annotations",
        protein_position_count,
        "PASS"
        if protein_position_count == unique_records
        else "FAIL"
    )

    add_qc(
        "Amino acid annotations",
        amino_acid_count,
        "PASS"
        if amino_acid_count == unique_records
        else "FAIL"
    )

    add_qc(
        "Codon annotations",
        codon_count,
        "PASS"
        if codon_count == unique_records
        else "FAIL"
    )

    add_qc(
        "SIFT annotated records",
        sift_count,
        "PASS"
        if sift_count > 0
        else "REVIEW"
    )

    add_qc(
        "Output file created",
        str(OUTPUT),
        "PASS"
        if OUTPUT.exists()
        else "FAIL"
    )

    overall_status = "PASS"

    for row in qc:
        if row["Status"] == "FAIL":
            overall_status = "FAIL"

    qc.append(
        {
            "Check": "OVERALL STATUS",
            "Value": overall_status,
            "Status": overall_status,
        }
    )

    pd.DataFrame(qc).to_csv(
        QC_OUTPUT,
        index=False
    )

    # ---------------------------------------------------------
    # 15. Terminal summary
    # ---------------------------------------------------------

    print()
    print("MISSENSE FUNCTIONAL EVIDENCE ANALYSIS")
    print("=" * 55)
    print(
        f"Missense input rows:              {len(missense)}"
    )
    print(
        f"Unique missense VEP records:      {unique_records}"
    )
    print(
        f"Unique original variants:         {unique_source_variants}"
    )
    print(
        f"Candidate genes represented:      {candidate_gene_count}"
    )
    print(
        f"Canonical transcript records:     {canonical_count}"
    )
    print(
        f"SIFT annotated records:           {sift_count}"
    )
    print()
    print(f"Output: {OUTPUT}")
    print(f"QC:     {QC_OUTPUT}")
    print()
    print(f"OVERALL STATUS: {overall_status}")


if __name__ == "__main__":
    main()
