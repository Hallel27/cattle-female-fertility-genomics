#!/usr/bin/env python3

import csv
from pathlib import Path
from collections import defaultdict


BASE = Path.home() / "Msc_Bioinformatics/notebooks/thesis/Phase4_Bioinformatics"

INPUT = (
    BASE / "12_candidate_gene_characterization"
    / "candidate_gene_missense_functional_evidence.csv"
)

CONSISTENCY_INPUT = (
    BASE / "12_candidate_gene_characterization"
    / "candidate_gene_transcript_SIFT_consistency_allele_corrected.csv"
)

OUTPUT = (
    BASE / "12_candidate_gene_characterization"
    / "candidate_gene_functional_variant_evidence_allele_corrected.csv"
)

QC_OUTPUT = (
    BASE / "10_quality_control"
    / "candidate_gene_functional_variant_evidence_allele_corrected_qc.csv"
)


SEVERE_CONSEQUENCES = {
    "stop_gained",
    "stop_lost",
    "start_lost",
    "frameshift_variant",
    "inframe_deletion",
    "splice_acceptor_variant",
    "splice_donor_variant",
}

MODERATE_CONSEQUENCES = {
    "missense_variant",
}

SPLICE_CONSEQUENCES = {
    "splice_acceptor_variant",
    "splice_donor_variant",
    "splice_region_variant",
    "splice_polypyrimidine_tract_variant",
    "splice_donor_5th_base_variant",
    "splice_donor_region_variant",
}


def classify_sift(row):
    consistency = row["SIFT_Overall_Consistency"]
    prediction = row["SIFT_Prediction"]
    sift_class = row["SIFT_Class"]

    if consistency == "Conflicting":
        return "Conflicting"

    if sift_class == "Deleterious":
        return "Deleterious"

    if sift_class == "Deleterious_low_confidence":
        return "Deleterious_low_confidence"

    if sift_class == "Tolerated":
        return "Tolerated"

    if sift_class == "Tolerated_low_confidence":
        return "Tolerated_low_confidence"

    if prediction in ("", "-", "NA", "nan"):
        return "No_prediction"

    return "Other_or_insufficient"


def consequence_class(consequence):
    consequence = consequence.strip()

    if consequence in SEVERE_CONSEQUENCES:
        return "Severe"

    if consequence in MODERATE_CONSEQUENCES:
        return "Moderate"

    if consequence in SPLICE_CONSEQUENCES:
        return "Splice_related"

    if consequence in {
        "synonymous_variant",
        "5_prime_UTR_variant",
        "3_prime_UTR_variant",
        "intron_variant",
    }:
        return "Non_protein_altering"

    return "Other"


def main():
    if not INPUT.exists():
        raise FileNotFoundError(f"Input file not found: {INPUT}")

    with INPUT.open("r", newline="", encoding="utf-8") as f:
        reader = csv.DictReader(f)
        rows = list(reader)
        input_columns = reader.fieldnames

    if not CONSISTENCY_INPUT.exists():
        raise FileNotFoundError(
            f"Corrected consistency file not found: {CONSISTENCY_INPUT}"
        )

    with CONSISTENCY_INPUT.open("r", newline="", encoding="utf-8") as f:
        consistency_rows = list(csv.DictReader(f))

    consistency_by_id = {}
    severe_by_id = {}

    for item in consistency_rows:
        vid = item["VEP_Record_ID"]

        if vid in consistency_by_id:
            raise ValueError(f"Duplicate VEP_Record_ID in corrected consistency file: {vid}")

        consistency_by_id[vid] = item["SIFT_Overall_Consistency"]
        severe_by_id[vid] = item["Has_Severe_Consequence_In_VEP"]

    original_ids = {row["VEP_Record_ID"] for row in rows}
    corrected_ids = set(consistency_by_id)

    if original_ids != corrected_ids:
        raise ValueError(
            f"VEP record mismatch: original={len(original_ids)}, "
            f"corrected={len(corrected_ids)}, "
            f"missing={len(original_ids - corrected_ids)}, "
            f"extra={len(corrected_ids - original_ids)}"
        )

    for row in rows:
        vid = row["VEP_Record_ID"]
        row["SIFT_Overall_Consistency"] = consistency_by_id[vid]
        row["VEP_Record_Has_Severe_Consequence"] = severe_by_id[vid]

    input_columns = list(input_columns) + [
        "SIFT_Overall_Consistency",
        "VEP_Record_Has_Severe_Consequence",
    ]

    required = [
        "Candidate_Gene",
        "Original_Variant_ID",
        "VEP_Record_ID",
        "VEP_Location",
        "Reference_Allele",
        "Alternate_Allele",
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
        "SIFT_Overall_Consistency",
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

    missing = [x for x in required if x not in input_columns]

    if missing:
        raise ValueError(
            "Missing required columns: " + ", ".join(missing)
        )

    # The input is already the unique allele-specific missense evidence table.
    # Keep one record per VEP Record ID.
    by_vep = {}

    for row in rows:
        vid = row["VEP_Record_ID"]

        if vid in by_vep:
            raise ValueError(
                f"Duplicate VEP_Record_ID encountered: {vid}"
            )

        by_vep[vid] = row

    output_rows = []

    for row in rows:
        consequence = row["Consequence"]

        sift_evidence = classify_sift(row)
        consequence_evidence = consequence_class(consequence)

        severe_allele = (
            str(row["VEP_Record_Has_Severe_Consequence"]).strip().lower()
            == "true"
        )

        consequence_lower = consequence.lower()

        is_missense = "missense_variant" in consequence_lower
        is_splice_region = "splice_region_variant" in consequence_lower

        if consequence_evidence == "Severe" or severe_allele:
            overall = "Severe_consequence_evidence"

        elif is_missense and is_splice_region:
            if sift_evidence == "Conflicting":
                overall = "Missense_plus_splice_region_conflicting_SIFT"
            elif sift_evidence == "Deleterious":
                overall = "Missense_plus_splice_region_deleterious_SIFT"
            elif sift_evidence == "Deleterious_low_confidence":
                overall = "Missense_plus_splice_region_low_confidence_deleterious_SIFT"
            elif sift_evidence == "Tolerated":
                overall = "Missense_plus_splice_region_tolerated_SIFT"
            elif sift_evidence == "Tolerated_low_confidence":
                overall = "Missense_plus_splice_region_low_confidence_tolerated_SIFT"
            else:
                overall = "Missense_plus_splice_region_without_SIFT_prediction"

        elif consequence_evidence == "Moderate":
            if sift_evidence == "Conflicting":
                overall = "Missense_plus_conflicting_SIFT"
            elif sift_evidence == "Deleterious":
                overall = "Missense_plus_deleterious_SIFT"
            elif sift_evidence == "Deleterious_low_confidence":
                overall = "Missense_plus_low_confidence_deleterious_SIFT"
            elif sift_evidence == "Tolerated":
                overall = "Missense_plus_tolerated_SIFT"
            elif sift_evidence == "Tolerated_low_confidence":
                overall = "Missense_plus_low_confidence_tolerated_SIFT"
            else:
                overall = "Missense_without_SIFT_prediction"

        elif consequence_evidence == "Splice_related":
            overall = "Splice_related_consequence"

        else:
            overall = "Other_functional_evidence"

        output_rows.append({
            "Candidate_Gene": row["Candidate_Gene"],
            "Original_Variant_ID": row["Original_Variant_ID"],
            "VEP_Record_ID": row["VEP_Record_ID"],
            "VEP_Location": row["VEP_Location"],
            "Reference_Allele": row["Reference_Allele"],
            "Alternate_Allele": row["Alternate_Allele"],
            "Gene_ID": row["Gene_ID"],
            "Transcript_ID": row["Transcript_ID"],
            "Canonical": row["Canonical"],
            "Canonical_Status": row["Canonical_Status"],
            "Canonical_Transcript_Affected": row[
                "Canonical_Transcript_Affected"
            ],
            "Protein_ID": row["Protein_ID"],
            "Protein_Position": row["Protein_Position"],
            "Amino_Acids": row["Amino_Acids"],
            "Codons": row["Codons"],
            "Consequence": consequence,
            "Consequence_Evidence_Class": consequence_evidence,
            "IMPACT": row["IMPACT"],
            "SIFT_Prediction": row["SIFT_Prediction"],
            "SIFT_Score": row["SIFT_Score"],
            "SIFT_Class": row["SIFT_Class"],
            "SIFT_Overall_Consistency": row[
                "SIFT_Overall_Consistency"
            ],
            "SIFT_Evidence_Class": sift_evidence,
            "Transcript_Annotation_Count": row[
                "Transcript_Annotation_Count"
            ],
            "Multiple_Transcript_Annotations": row[
                "Multiple_Transcript_Annotations"
            ],
            "Variant_Class": row["Variant_Class"],
            "Representation": row["Representation"],
            "Number_of_VEP_ALT_Records": row[
                "Number_of_VEP_ALT_Records"
            ],
            "Multiallelic_Status": row["Multiallelic_Status"],
            "Original_Variant_Consequences": row[
                "Original_Variant_Consequences"
            ],
            "VEP_Record_Has_Severe_Consequence": row[
                "VEP_Record_Has_Severe_Consequence"
            ],
            "Biotype": row["Biotype"],
            "Functional_Evidence_Class": overall,
        })

    OUTPUT.parent.mkdir(parents=True, exist_ok=True)

    fieldnames = list(output_rows[0].keys())

    with OUTPUT.open("w", newline="", encoding="utf-8") as f:
        writer = csv.DictWriter(f, fieldnames=fieldnames)
        writer.writeheader()
        writer.writerows(output_rows)

    # QC
    unique_vep = len(set(r["VEP_Record_ID"] for r in output_rows))
    unique_original = len(set(r["Original_Variant_ID"] for r in output_rows))
    genes = sorted(set(r["Candidate_Gene"] for r in output_rows))

    duplicate_ids = len(output_rows) - unique_vep
    missing_gene = sum(
        1 for r in output_rows if not r["Candidate_Gene"].strip()
    )
    missing_consequence = sum(
        1 for r in output_rows if not r["Consequence"].strip()
    )
    missing_sift_class = sum(
        1 for r in output_rows if not r["SIFT_Evidence_Class"].strip()
    )

    class_counts = defaultdict(int)

    for r in output_rows:
        class_counts[r["Functional_Evidence_Class"]] += 1

    qc_rows = [
        ["Metric", "Value", "Status"],
        ["Input_records", len(rows), "PASS" if len(rows) == 630 else "CHECK"],
        ["Output_records", len(output_rows), "PASS" if len(output_rows) == 630 else "CHECK"],
        ["Unique_VEP_Record_IDs", unique_vep, "PASS" if unique_vep == 630 else "CHECK"],
        ["Unique_original_variants", unique_original, "PASS" if unique_original == 603 else "CHECK"],
        ["Candidate_genes", len(genes), "PASS" if len(genes) == 7 else "CHECK"],
        ["Duplicate_VEP_Record_IDs", duplicate_ids, "PASS" if duplicate_ids == 0 else "FAIL"],
        ["Missing_candidate_gene", missing_gene, "PASS" if missing_gene == 0 else "FAIL"],
        ["Missing_consequence", missing_consequence, "PASS" if missing_consequence == 0 else "FAIL"],
        ["Missing_SIFT_evidence_class", missing_sift_class, "PASS" if missing_sift_class == 0 else "FAIL"],
        ["Output_created", OUTPUT.exists(), "PASS" if OUTPUT.exists() else "FAIL"],
    ]

    for key in sorted(class_counts):
        qc_rows.append([
            f"Functional_class_{key}",
            class_counts[key],
            "INFO"
        ])

    statuses = [r[2] for r in qc_rows[1:11]]

    overall = "PASS" if all(x == "PASS" for x in statuses) else "CHECK"

    qc_rows.append(["OVERALL_STATUS", overall, overall])

    with QC_OUTPUT.open("w", newline="", encoding="utf-8") as f:
        writer = csv.writer(f)
        writer.writerows(qc_rows)

    print("=" * 70)
    print("FINAL FUNCTIONAL VARIANT EVIDENCE")
    print("=" * 70)
    print(f"Input records:              {len(rows)}")
    print(f"Output records:             {len(output_rows)}")
    print(f"Unique VEP records:         {unique_vep}")
    print(f"Unique original variants:   {unique_original}")
    print(f"Candidate genes:            {len(genes)}")
    print(f"Duplicate VEP IDs:          {duplicate_ids}")
    print()
    print("Functional evidence classes:")
    for key in sorted(class_counts):
        print(f"  {key}: {class_counts[key]}")
    print()
    print(f"Overall QC:                 {overall}")
    print(f"Output: {OUTPUT}")
    print(f"QC:     {QC_OUTPUT}")


if __name__ == "__main__":
    main()
