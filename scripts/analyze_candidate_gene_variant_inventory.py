#!/usr/bin/env python3

import csv
from collections import Counter, defaultdict
from pathlib import Path


PROJECT_ROOT = Path(
    "."
)

INPUT_FILE = PROJECT_ROOT / "06_variants" / "candidate_gene_variants.csv"

OUTPUT_DIR = PROJECT_ROOT / "12_candidate_gene_characterization"
QC_DIR = PROJECT_ROOT / "10_quality_control"

INVENTORY_FILE = OUTPUT_DIR / "candidate_gene_variant_inventory.csv"
CONSEQUENCE_FILE = OUTPUT_DIR / "candidate_gene_variant_consequence_summary.csv"
SOURCE_FILE = OUTPUT_DIR / "candidate_gene_variant_source_summary.csv"
QC_FILE = QC_DIR / "candidate_gene_variant_inventory_qc.csv"


EXPECTED_GENES = [
    "GDF9",
    "BMP15",
    "FSHR",
    "LHCGR",
    "AMH",
    "ESR1",
    "IGF1",
]

EXPECTED_ASSEMBLY = "ARS-UCD2.0"
EXPECTED_RELEASE = "116"


def safe_int(value):
    try:
        return int(value)
    except (TypeError, ValueError):
        return None


def main():

    OUTPUT_DIR.mkdir(parents=True, exist_ok=True)
    QC_DIR.mkdir(parents=True, exist_ok=True)

    if not INPUT_FILE.exists():
        raise FileNotFoundError(f"Input file not found: {INPUT_FILE}")

    with INPUT_FILE.open("r", newline="", encoding="utf-8") as handle:
        reader = csv.DictReader(handle)

        required_columns = [
            "Candidate_Gene",
            "Variant_ID",
            "Variant_Chromosome",
            "Variant_Start",
            "Variant_End",
            "Alleles",
            "Consequence_Type",
            "Clinical_Significance",
            "Source",
            "Feature_Type",
            "Assembly",
            "Reference_Genome",
            "Ensembl_Release",
        ]

        missing_columns = [
            column for column in required_columns
            if column not in reader.fieldnames
        ]

        if missing_columns:
            raise ValueError(
                "Missing required columns: "
                + ", ".join(missing_columns)
            )

        records = list(reader)

    total_records = len(records)

    gene_records = defaultdict(list)
    consequence_counts = defaultdict(Counter)
    source_counts = defaultdict(Counter)

    for record in records:
        gene = record["Candidate_Gene"]

        gene_records[gene].append(record)

        consequence = record["Consequence_Type"].strip()
        if not consequence:
            consequence = "MISSING"

        consequence_counts[gene][consequence] += 1

        source = record["Source"].strip()
        if not source:
            source = "MISSING"

        source_counts[gene][source] += 1

    inventory_rows = []

    for gene in EXPECTED_GENES:

        gene_rows = gene_records.get(gene, [])

        variant_ids = [
            row["Variant_ID"].strip()
            for row in gene_rows
            if row["Variant_ID"].strip()
        ]

        coordinate_types = Counter()

        for row in gene_rows:

            start = safe_int(row["Variant_Start"])
            end = safe_int(row["Variant_End"])

            if start is None or end is None:
                coordinate_type = "missing"
            elif start == end:
                coordinate_type = "single_position"
            else:
                coordinate_type = "interval"

            coordinate_types[coordinate_type] += 1

        unique_variant_ids = len(set(variant_ids))

        clinical_annotated = sum(
            1
            for row in gene_rows
            if row["Clinical_Significance"].strip()
        )

        missing_variant_ids = sum(
            1
            for row in gene_rows
            if not row["Variant_ID"].strip()
        )

        missing_alleles = sum(
            1
            for row in gene_rows
            if not row["Alleles"].strip()
        )

        missing_consequences = sum(
            1
            for row in gene_rows
            if not row["Consequence_Type"].strip()
        )

        assembly_values = sorted(
            set(
                row["Assembly"].strip()
                for row in gene_rows
                if row["Assembly"].strip()
            )
        )

        release_values = sorted(
            set(
                row["Ensembl_Release"].strip()
                for row in gene_rows
                if row["Ensembl_Release"].strip()
            )
        )

        inventory_rows.append({
            "Candidate_Gene": gene,
            "Total_Variant_Records": len(gene_rows),
            "Unique_Variant_IDs": unique_variant_ids,
            "Duplicate_Variant_ID_Records": (
                len(variant_ids) - unique_variant_ids
            ),
            "Single_Position_Records": coordinate_types["single_position"],
            "Interval_Records": coordinate_types["interval"],
            "Missing_Coordinate_Records": coordinate_types["missing"],
            "Distinct_Consequence_Types": len(
                consequence_counts[gene]
            ),
            "Clinical_Significance_Annotated_Records": clinical_annotated,
            "Missing_Variant_ID_Records": missing_variant_ids,
            "Missing_Allele_Records": missing_alleles,
            "Missing_Consequence_Records": missing_consequences,
            "Assembly": ";".join(assembly_values),
            "Ensembl_Release": ";".join(release_values),
        })

    with INVENTORY_FILE.open("w", newline="", encoding="utf-8") as handle:
        fieldnames = list(inventory_rows[0].keys())
        writer = csv.DictWriter(handle, fieldnames=fieldnames)
        writer.writeheader()
        writer.writerows(inventory_rows)

    consequence_rows = []

    for gene in EXPECTED_GENES:
        for consequence, count in sorted(
            consequence_counts[gene].items(),
            key=lambda item: (-item[1], item[0])
        ):
            consequence_rows.append({
                "Candidate_Gene": gene,
                "Consequence_Type": consequence,
                "Variant_Record_Count": count,
            })

    with CONSEQUENCE_FILE.open(
        "w", newline="", encoding="utf-8"
    ) as handle:

        fieldnames = [
            "Candidate_Gene",
            "Consequence_Type",
            "Variant_Record_Count",
        ]

        writer = csv.DictWriter(handle, fieldnames=fieldnames)
        writer.writeheader()
        writer.writerows(consequence_rows)

    source_rows = []

    for gene in EXPECTED_GENES:
        for source, count in sorted(
            source_counts[gene].items(),
            key=lambda item: (-item[1], item[0])
        ):
            source_rows.append({
                "Candidate_Gene": gene,
                "Source": source,
                "Variant_Record_Count": count,
            })

    with SOURCE_FILE.open(
        "w", newline="", encoding="utf-8"
    ) as handle:

        fieldnames = [
            "Candidate_Gene",
            "Source",
            "Variant_Record_Count",
        ]

        writer = csv.DictWriter(handle, fieldnames=fieldnames)
        writer.writeheader()
        writer.writerows(source_rows)

    qc_rows = []

    checks = []

    checks.append((
        "Input file exists",
        INPUT_FILE.exists()
    ))

    checks.append((
        "Total records equals expected Phase 4 variant inventory",
        total_records == 24896
    ))

    observed_genes = set(gene_records.keys())

    checks.append((
        "All seven candidate genes represented",
        set(EXPECTED_GENES).issubset(observed_genes)
    ))

    checks.append((
        "No unexpected candidate gene labels",
        observed_genes.issubset(set(EXPECTED_GENES))
    ))

    checks.append((
        "No duplicate Variant_ID records within genes",
        all(
            row["Duplicate_Variant_ID_Records"] == 0
            for row in inventory_rows
        )
    ))

    checks.append((
        "No missing Variant_ID records",
        all(
            row["Missing_Variant_ID_Records"] == 0
            for row in inventory_rows
        )
    ))

    checks.append((
        "No missing allele records",
        all(
            row["Missing_Allele_Records"] == 0
            for row in inventory_rows
        )
    ))

    checks.append((
        "No missing consequence records",
        all(
            row["Missing_Consequence_Records"] == 0
            for row in inventory_rows
        )
    ))

    checks.append((
        "All records use ARS-UCD2.0",
        all(
            row["Assembly"] == EXPECTED_ASSEMBLY
            for row in inventory_rows
        )
    ))

    checks.append((
        "All records use Ensembl Release 116",
        all(
            row["Ensembl_Release"] == EXPECTED_RELEASE
            for row in inventory_rows
        )
    ))

    checks.append((
        "Inventory output created",
        INVENTORY_FILE.exists()
    ))

    checks.append((
        "Consequence summary output created",
        CONSEQUENCE_FILE.exists()
    ))

    checks.append((
        "Source summary output created",
        SOURCE_FILE.exists()
    ))

    overall_pass = all(status for _, status in checks)

    for check_name, status in checks:
        qc_rows.append({
            "QC_Check": check_name,
            "Status": "PASS" if status else "FAIL",
        })

    qc_rows.append({
        "QC_Check": "Overall QC status",
        "Status": "PASS" if overall_pass else "FAIL",
    })

    with QC_FILE.open("w", newline="", encoding="utf-8") as handle:

        fieldnames = ["QC_Check", "Status"]

        writer = csv.DictWriter(handle, fieldnames=fieldnames)
        writer.writeheader()
        writer.writerows(qc_rows)

    print("Candidate gene variant inventory analysis complete.")
    print(f"Input records: {total_records}")
    print(f"Inventory: {INVENTORY_FILE}")
    print(f"Consequence summary: {CONSEQUENCE_FILE}")
    print(f"Source summary: {SOURCE_FILE}")
    print(f"QC: {QC_FILE}")
    print(
        "Overall QC:",
        "PASS" if overall_pass else "FAIL"
    )


if __name__ == "__main__":
    main()
