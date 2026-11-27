#!/usr/bin/env python3

from pathlib import Path
import pandas as pd


BASE = Path(
    "."
)

INPUT = BASE / (
    "12_candidate_gene_characterization/"
    "candidate_gene_functional_variant_evidence_allele_corrected.csv"
)

OUTPUT = BASE / (
    "12_candidate_gene_characterization/"
    "candidate_gene_functional_variant_prioritization_allele_corrected.csv"
)

QC_OUTPUT = BASE / (
    "10_quality_control/"
    "candidate_gene_functional_variant_prioritization_allele_corrected_qc.csv"
)


def assign_tier(row):
    evidence = str(row["Functional_Evidence_Class"])

    if evidence == "Severe_consequence_evidence":
        return "Tier_1_High_functional_consequence"

    if evidence == "Missense_plus_splice_region_deleterious_SIFT":
        return "Tier_1_High_functional_consequence"

    if evidence == "Missense_plus_deleterious_SIFT":
        return "Tier_2_Deleterious_protein_altering"

    if evidence == "Missense_plus_low_confidence_deleterious_SIFT":
        return "Tier_3_Low_confidence_potentially_deleterious"

    if evidence in {
        "Missense_plus_tolerated_SIFT",
        "Missense_plus_low_confidence_tolerated_SIFT",
        "Missense_plus_splice_region_tolerated_SIFT",
    }:
        return "Tier_4_Non_deleterious_prediction"

    if evidence == "Missense_without_SIFT_prediction":
        return "Tier_5_No_SIFT_prediction"

    return "Unclassified"


def main():

    print("=" * 70)
    print("CANDIDATE GENE FUNCTIONAL VARIANT PRIORITIZATION")
    print("=" * 70)

    if not INPUT.exists():
        raise FileNotFoundError(f"Input file not found: {INPUT}")

    df = pd.read_csv(INPUT)

    input_records = len(df)
    unique_vep = df["VEP_Record_ID"].nunique()
    unique_original = df["Original_Variant_ID"].nunique()
    candidate_genes = df["Candidate_Gene"].nunique()

    print(f"Input records:             {input_records}")
    print(f"Unique VEP records:        {unique_vep}")
    print(f"Unique original variants:  {unique_original}")
    print(f"Candidate genes:           {candidate_genes}")

    df["Functional_Evidence_Tier"] = df.apply(assign_tier, axis=1)

    tier_order = [
        "Tier_1_High_functional_consequence",
        "Tier_2_Deleterious_protein_altering",
        "Tier_3_Low_confidence_potentially_deleterious",
        "Tier_4_Non_deleterious_prediction",
        "Tier_5_No_SIFT_prediction",
        "Unclassified",
    ]

    df["Functional_Evidence_Tier"] = pd.Categorical(
        df["Functional_Evidence_Tier"],
        categories=tier_order,
        ordered=True,
    )

    df = df.sort_values(
        [
            "Functional_Evidence_Tier",
            "Candidate_Gene",
            "Original_Variant_ID",
            "VEP_Record_ID",
        ],
        na_position="last",
    ).reset_index(drop=True)

    OUTPUT.parent.mkdir(parents=True, exist_ok=True)
    QC_OUTPUT.parent.mkdir(parents=True, exist_ok=True)

    df.to_csv(OUTPUT, index=False)

    tier_counts = (
        df["Functional_Evidence_Tier"]
        .value_counts()
        .reindex(tier_order, fill_value=0)
    )

    qc_rows = []

    def add(metric, value, status):
        qc_rows.append(
            {
                "Metric": metric,
                "Value": value,
                "Status": status,
            }
        )

    add(
        "Input_records",
        input_records,
        "PASS" if input_records == 630 else "FAIL",
    )

    add(
        "Output_records",
        len(df),
        "PASS" if len(df) == input_records else "FAIL",
    )

    add(
        "Unique_VEP_Record_IDs",
        unique_vep,
        "PASS" if unique_vep == input_records else "FAIL",
    )

    add(
        "Unique_original_variants",
        unique_original,
        "PASS" if unique_original == 603 else "FAIL",
    )

    add(
        "Candidate_genes",
        candidate_genes,
        "PASS" if candidate_genes == 7 else "FAIL",
    )

    add(
        "Duplicate_VEP_Record_IDs",
        int(df["VEP_Record_ID"].duplicated().sum()),
        "PASS"
        if df["VEP_Record_ID"].duplicated().sum() == 0
        else "FAIL",
    )

    add(
        "Missing_functional_evidence_class",
        int(df["Functional_Evidence_Class"].isna().sum()),
        "PASS"
        if df["Functional_Evidence_Class"].isna().sum() == 0
        else "FAIL",
    )

    add(
        "Unclassified_records",
        int((df["Functional_Evidence_Tier"] == "Unclassified").sum()),
        "PASS"
        if (df["Functional_Evidence_Tier"] == "Unclassified").sum() == 0
        else "FAIL",
    )

    add(
        "Tier_1_records",
        int(tier_counts["Tier_1_High_functional_consequence"]),
        "INFO",
    )

    add(
        "Tier_2_records",
        int(tier_counts["Tier_2_Deleterious_protein_altering"]),
        "INFO",
    )

    add(
        "Tier_3_records",
        int(tier_counts["Tier_3_Low_confidence_potentially_deleterious"]),
        "INFO",
    )

    add(
        "Tier_4_records",
        int(tier_counts["Tier_4_Non_deleterious_prediction"]),
        "INFO",
    )

    add(
        "Tier_5_records",
        int(tier_counts["Tier_5_No_SIFT_prediction"]),
        "INFO",
    )

    add(
        "Output_created",
        OUTPUT.exists(),
        "PASS" if OUTPUT.exists() else "FAIL",
    )

    substantive_statuses = [
        row["Status"]
        for row in qc_rows
        if row["Status"] in {"PASS", "FAIL"}
    ]

    overall_status = (
        "PASS" if all(status == "PASS" for status in substantive_statuses)
        else "FAIL"
    )

    add("OVERALL_STATUS", overall_status, overall_status)

    qc_df = pd.DataFrame(qc_rows)
    qc_df.to_csv(QC_OUTPUT, index=False)

    print("\nFunctional evidence tiers:")
    for tier, count in tier_counts.items():
        print(f"  {tier}: {count}")

    print(f"\nOverall QC: {overall_status}")
    print(f"Output: {OUTPUT}")
    print(f"QC:     {QC_OUTPUT}")


if __name__ == "__main__":
    main()
