#!/usr/bin/env python3

import csv
from collections import defaultdict
from pathlib import Path


PROJECT_ROOT = Path(
    "."
)

INVENTORY_FILE = (
    PROJECT_ROOT
    / "12_candidate_gene_characterization"
    / "candidate_gene_variant_inventory.csv"
)

CONSEQUENCE_FILE = (
    PROJECT_ROOT
    / "12_candidate_gene_characterization"
    / "candidate_gene_variant_consequence_summary.csv"
)

OUTPUT_FILE = (
    PROJECT_ROOT
    / "12_candidate_gene_characterization"
    / "candidate_gene_variant_consequence_characterization.csv"
)

QC_FILE = (
    PROJECT_ROOT
    / "10_quality_control"
    / "candidate_gene_variant_consequence_characterization_qc.csv"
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


def main():

    if not INVENTORY_FILE.exists():
        raise FileNotFoundError(
            f"Inventory file not found: {INVENTORY_FILE}"
        )

    if not CONSEQUENCE_FILE.exists():
        raise FileNotFoundError(
            f"Consequence summary not found: {CONSEQUENCE_FILE}"
        )

    # Read total variant counts per gene
    with INVENTORY_FILE.open(
        "r", newline="", encoding="utf-8"
    ) as handle:

        reader = csv.DictReader(handle)

        total_variants = {}

        for row in reader:
            gene = row["Candidate_Gene"]
            total_variants[gene] = int(
                row["Total_Variant_Records"]
            )

    # Read consequence counts
    with CONSEQUENCE_FILE.open(
        "r", newline="", encoding="utf-8"
    ) as handle:

        reader = csv.DictReader(handle)

        consequence_data = []

        for row in reader:
            consequence_data.append({
                "Candidate_Gene": row["Candidate_Gene"],
                "Consequence_Type": row["Consequence_Type"],
                "Variant_Record_Count": int(
                    row["Variant_Record_Count"]
                ),
            })

    output_rows = []

    for row in consequence_data:

        gene = row["Candidate_Gene"]
        consequence = row["Consequence_Type"]
        count = row["Variant_Record_Count"]

        denominator = total_variants[gene]

        percentage = (count / denominator) * 100

        output_rows.append({
            "Candidate_Gene": gene,
            "Consequence_Type": consequence,
            "Variant_Record_Count": count,
            "Total_Variant_Records": denominator,
            "Percentage_of_Gene_Variants": round(
                percentage, 4
            ),
        })

    # Sort by candidate gene and descending variant count
    gene_order = {
        gene: index
        for index, gene in enumerate(EXPECTED_GENES)
    }

    output_rows.sort(
        key=lambda row: (
            gene_order[row["Candidate_Gene"]],
            -row["Variant_Record_Count"],
            row["Consequence_Type"],
        )
    )

    OUTPUT_FILE.parent.mkdir(
        parents=True,
        exist_ok=True
    )

    with OUTPUT_FILE.open(
        "w", newline="", encoding="utf-8"
    ) as handle:

        fieldnames = [
            "Candidate_Gene",
            "Consequence_Type",
            "Variant_Record_Count",
            "Total_Variant_Records",
            "Percentage_of_Gene_Variants",
        ]

        writer = csv.DictWriter(
            handle,
            fieldnames=fieldnames
        )

        writer.writeheader()
        writer.writerows(output_rows)

    # -------------------------
    # QC
    # -------------------------

    qc_rows = []

    qc_rows.append({
        "QC_Check": "All seven candidate genes represented",
        "Status": (
            "PASS"
            if set(total_variants.keys()) == set(EXPECTED_GENES)
            else "FAIL"
        ),
        "Details": (
            f"{len(total_variants)}/7 genes represented"
        ),
    })

    qc_rows.append({
        "QC_Check": "Consequence records present",
        "Status": (
            "PASS"
            if len(consequence_data) > 0
            else "FAIL"
        ),
        "Details": (
            f"{len(consequence_data)} consequence categories"
        ),
    })

    qc_rows.append({
        "QC_Check": "No zero denominators",
        "Status": (
            "PASS"
            if all(
                total_variants.get(gene, 0) > 0
                for gene in EXPECTED_GENES
            )
            else "FAIL"
        ),
        "Details": "All genes have non-zero variant totals",
    })

    percentages_valid = all(
        0 <= row["Percentage_of_Gene_Variants"] <= 100
        for row in output_rows
    )

    qc_rows.append({
        "QC_Check": "Percentages within valid range",
        "Status": "PASS" if percentages_valid else "FAIL",
        "Details": (
            "All consequence percentages are between 0 and 100"
        ),
    })

    # Verify that consequence counts sum to total variants
    counts_by_gene = defaultdict(int)

    for row in consequence_data:
        counts_by_gene[row["Candidate_Gene"]] += (
            row["Variant_Record_Count"]
        )

    counts_match = all(
        counts_by_gene[gene] == total_variants[gene]
        for gene in EXPECTED_GENES
    )

    qc_rows.append({
        "QC_Check": "Consequence counts equal gene variant totals",
        "Status": "PASS" if counts_match else "FAIL",
        "Details": (
            "Consequence counts reconcile with inventory totals"
        ),
    })

    # Verify percentage totals
    percentage_by_gene = defaultdict(float)

    for row in output_rows:
        percentage_by_gene[row["Candidate_Gene"]] += (
            row["Percentage_of_Gene_Variants"]
        )

    percentages_reconcile = all(
        abs(percentage_by_gene[gene] - 100.0) <= 0.01
        for gene in EXPECTED_GENES
    )

    qc_rows.append({
        "QC_Check": "Consequence percentages sum to approximately 100 percent",
        "Status": (
            "PASS"
            if percentages_reconcile
            else "FAIL"
        ),
        "Details": (
            "Each gene's consequence distribution sums to approximately 100%"
        ),
    })

    qc_rows.append({
        "QC_Check": "Output file created",
        "Status": "PASS" if OUTPUT_FILE.exists() else "FAIL",
        "Details": str(OUTPUT_FILE),
    })

    overall_status = all(
        row["Status"] == "PASS"
        for row in qc_rows
    )

    qc_rows.append({
        "QC_Check": "OVERALL STATUS",
        "Status": "PASS" if overall_status else "FAIL",
        "Details": (
            "Variant consequence characterization passed all QC checks"
            if overall_status
            else "One or more QC checks failed"
        ),
    })

    with QC_FILE.open(
        "w", newline="", encoding="utf-8"
    ) as handle:

        fieldnames = [
            "QC_Check",
            "Status",
            "Details",
        ]

        writer = csv.DictWriter(
            handle,
            fieldnames=fieldnames
        )

        writer.writeheader()
        writer.writerows(qc_rows)

    print("Variant consequence characterization complete.")
    print(f"Output: {OUTPUT_FILE}")
    print(f"QC:     {QC_FILE}")
    print(f"Consequence categories: {len(output_rows)}")
    print(
        "Overall status:",
        "PASS" if overall_status else "FAIL"
    )


if __name__ == "__main__":
    main()
