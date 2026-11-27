#!/usr/bin/env python3

from pathlib import Path
import csv
import math


BASE = Path(__file__).resolve().parent.parent

MATRIX = (
    BASE
    / "12_candidate_gene_characterization"
    / "GSE74076_full_count_matrix.csv"
)

METADATA = (
    BASE
    / "12_candidate_gene_characterization"
    / "GSE74076_full_count_metadata.csv"
)

OUTPUT = (
    BASE
    / "12_candidate_gene_characterization"
    / "GSE74076_count_quality_assessment.csv"
)

QC_OUTPUT = (
    BASE
    / "10_quality_control"
    / "GSE74076_count_quality_assessment_qc.csv"
)


def median(values):
    values = sorted(values)
    n = len(values)

    if n % 2:
        return values[n // 2]

    return (values[n // 2 - 1] + values[n // 2]) / 2


def main():

    # Read metadata
    metadata = {}

    with METADATA.open() as handle:
        reader = csv.DictReader(handle)

        for row in reader:
            metadata[row["Sample"]] = row

    # Read full count matrix
    with MATRIX.open() as handle:
        reader = csv.reader(handle)

        header = next(reader)
        sample_names = header[1:]

        sample_counts = {sample: [] for sample in sample_names}

        for row in reader:
            gene_id = row[0]

            for i, sample in enumerate(sample_names, start=1):
                sample_counts[sample].append(int(row[i]))

    # Sample-level metrics
    records = []

    for sample in sample_names:

        counts = sample_counts[sample]

        total_counts = sum(counts)
        genes_detected = sum(c > 0 for c in counts)
        zero_genes = sum(c == 0 for c in counts)

        positive_counts = [c for c in counts if c > 0]

        records.append(
            {
                "Sample": sample,
                "Tissue": metadata[sample]["Tissue"],
                "Fertility_Group": metadata[sample]["Fertility_Group"],
                "Total_Read_Counts": total_counts,
                "Genes_Detected": genes_detected,
                "Genes_Zero_Count": zero_genes,
                "Detection_Rate_Percent": (
                    genes_detected / len(counts) * 100
                ),
                "Mean_Count": (
                    sum(counts) / len(counts)
                ),
                "Median_Nonzero_Count": (
                    median(positive_counts)
                    if positive_counts
                    else 0
                ),
                "Maximum_Count": max(counts),
            }
        )

    # Write assessment table
    fieldnames = [
        "Sample",
        "Tissue",
        "Fertility_Group",
        "Total_Read_Counts",
        "Genes_Detected",
        "Genes_Zero_Count",
        "Detection_Rate_Percent",
        "Mean_Count",
        "Median_Nonzero_Count",
        "Maximum_Count",
    ]

    with OUTPUT.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fieldnames)

        writer.writeheader()
        writer.writerows(records)

    # Summary metrics
    total_counts = [r["Total_Read_Counts"] for r in records]
    detected = [r["Genes_Detected"] for r in records]

    qc_rows = []

    qc_rows.append(
        {
            "QC_Item": "Samples assessed",
            "Value": len(records),
            "Expected": 26,
            "Status": "PASS" if len(records) == 26 else "FAIL",
        }
    )

    qc_rows.append(
        {
            "QC_Item": "Genes per sample",
            "Value": len(sample_counts[sample_names[0]]),
            "Expected": 24616,
            "Status": (
                "PASS"
                if len(sample_counts[sample_names[0]]) == 24616
                else "FAIL"
            ),
        }
    )

    qc_rows.append(
        {
            "QC_Item": "Samples with zero total counts",
            "Value": sum(v == 0 for v in total_counts),
            "Expected": 0,
            "Status": (
                "PASS"
                if sum(v == 0 for v in total_counts) == 0
                else "FAIL"
            ),
        }
    )

    qc_rows.append(
        {
            "QC_Item": "Samples with detected genes",
            "Value": sum(v > 0 for v in detected),
            "Expected": 26,
            "Status": (
                "PASS"
                if sum(v > 0 for v in detected) == 26
                else "FAIL"
            ),
        }
    )

    qc_rows.append(
        {
            "QC_Item": "Minimum total counts",
            "Value": min(total_counts),
            "Expected": ">0",
            "Status": (
                "PASS"
                if min(total_counts) > 0
                else "FAIL"
            ),
        }
    )

    qc_rows.append(
        {
            "QC_Item": "Maximum total counts",
            "Value": max(total_counts),
            "Expected": ">0",
            "Status": (
                "PASS"
                if max(total_counts) > 0
                else "FAIL"
            ),
        }
    )

    overall = all(row["Status"] == "PASS" for row in qc_rows)

    qc_rows.append(
        {
            "QC_Item": "Overall count quality assessment",
            "Value": "PASS" if overall else "FAIL",
            "Expected": "PASS",
            "Status": "PASS" if overall else "FAIL",
        }
    )

    with QC_OUTPUT.open("w", newline="") as handle:
        writer = csv.DictWriter(
            handle,
            fieldnames=["QC_Item", "Value", "Expected", "Status"],
        )

        writer.writeheader()
        writer.writerows(qc_rows)

    print("=== GSE74076 COUNT QUALITY ASSESSMENT ===")
    print(f"Samples assessed: {len(records)}")
    print(f"Genes per sample: {len(sample_counts[sample_names[0]])}")
    print()

    print("Library size range:")
    print(f"  Minimum: {min(total_counts):,}")
    print(f"  Median:  {median(total_counts):,.0f}")
    print(f"  Maximum: {max(total_counts):,}")

    print()
    print("Genes detected range:")
    print(f"  Minimum: {min(detected):,}")
    print(f"  Median:  {median(detected):,.0f}")
    print(f"  Maximum: {max(detected):,}")

    print()
    print(f"Assessment: {OUTPUT}")
    print(f"QC: {QC_OUTPUT}")
    print(f"Overall QC: {'PASS' if overall else 'FAIL'}")


if __name__ == "__main__":
    main()
