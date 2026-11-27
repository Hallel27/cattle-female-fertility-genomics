#!/usr/bin/env python3

import csv
from pathlib import Path
from collections import Counter


BASE = Path(
    "."
)

INPUT = BASE / "06_variants/candidate_gene_variants.csv"

OUTPUT = (
    BASE
    / "06_variants/vep_input/candidate_gene_variants_VEP116_input.tsv"
)

TRACE = (
    BASE
    / "06_variants/vep_input/candidate_gene_variants_VEP116_traceability.tsv"
)

QC = (
    BASE
    / "10_quality_control/candidate_gene_variants_VEP116_input_qc.csv"
)


REQUIRED_COLUMNS = [
    "Candidate_Gene",
    "Variant_ID",
    "Variant_Chromosome",
    "Variant_Start",
    "Variant_End",
    "Variant_Strand",
    "Alleles",
]


def convert_strand(value):
    value = str(value).strip()

    if value in {"1", "+", "+1"}:
        return "+"

    if value in {"-1", "-"}:
        return "-"

    raise ValueError(f"Unsupported strand value: {value}")


def split_alleles(value):
    """
    Ensembl Variation represents alleles as:
        REF|ALT1|ALT2|...

    Return:
        REF, [ALT1, ALT2, ...]
    """

    value = str(value).strip()

    parts = value.split("|")

    if len(parts) < 2:
        raise ValueError(
            f"Allele field does not contain a reference/alternate structure: {value}"
        )

    reference = parts[0].strip()
    alternates = [x.strip() for x in parts[1:]]

    if not reference:
        raise ValueError(f"Missing reference allele: {value}")

    if any(not alt for alt in alternates):
        raise ValueError(f"Empty alternate allele in: {value}")

    return reference, alternates


OUTPUT.parent.mkdir(parents=True, exist_ok=True)
QC.parent.mkdir(parents=True, exist_ok=True)


# ---------------------------------------------------------------------
# Read source dataset
# ---------------------------------------------------------------------

with INPUT.open("r", newline="", encoding="utf-8") as fh:
    reader = csv.DictReader(fh)

    missing = [
        column for column in REQUIRED_COLUMNS
        if column not in reader.fieldnames
    ]

    if missing:
        raise ValueError(
            "Missing required columns: " + ", ".join(missing)
        )

    source_rows = list(reader)


source_count = len(source_rows)


# ---------------------------------------------------------------------
# Convert source variants into VEP allele records
# ---------------------------------------------------------------------

vep_rows = []
trace_rows = []

source_status = Counter()
source_allele_counts = Counter()

failed_sources = []


for source_row_number, row in enumerate(source_rows, start=2):

    gene = row["Candidate_Gene"].strip()
    variant_id = row["Variant_ID"].strip()
    chromosome = row["Variant_Chromosome"].strip()
    start_raw = row["Variant_Start"].strip()
    end_raw = row["Variant_End"].strip()
    source_strand = row["Variant_Strand"].strip()
    source_alleles = row["Alleles"].strip()

    try:

        start = int(start_raw)
        end = int(end_raw)

        if start < 1:
            raise ValueError(f"Invalid start coordinate: {start}")

        if end < 1:
            raise ValueError(f"Invalid end coordinate: {end}")

        strand = convert_strand(source_strand)

        reference, alternates = split_alleles(source_alleles)

        source_allele_count = len(alternates)

        if source_allele_count == 1:
            representation = "biallelic"

        else:
            representation = "multiallelic"

        source_allele_counts[representation] += 1
        source_allele_counts[f"{source_allele_count}_alternate_alleles"] += 1

        # Create one VEP record per alternate allele.
        for alt_index, alternate in enumerate(alternates, start=1):

            vep_record_id = (
                f"{variant_id}__ALT{alt_index}"
                if source_allele_count > 1
                else variant_id
            )

            vep_rows.append(
                [
                    chromosome,
                    start,
                    end,
                    f"{reference}/{alternate}",
                    strand,
                    vep_record_id,
                ]
            )

            trace_rows.append(
                [
                    source_row_number,
                    gene,
                    variant_id,
                    vep_record_id,
                    chromosome,
                    start,
                    end,
                    source_alleles,
                    reference,
                    alternate,
                    alt_index,
                    source_allele_count,
                    representation,
                    strand,
                    "PASS",
                    "",
                ]
            )

        source_status["PASS"] += 1

    except Exception as exc:

        source_status["FAIL"] += 1

        failed_sources.append(
            {
                "source_row": source_row_number,
                "variant_id": variant_id,
                "reason": str(exc),
            }
        )

        trace_rows.append(
            [
                source_row_number,
                gene,
                variant_id,
                "",
                chromosome,
                start_raw,
                end_raw,
                source_alleles,
                "",
                "",
                "",
                "",
                "unresolved",
                source_strand,
                "FAIL",
                str(exc),
            ]
        )


# ---------------------------------------------------------------------
# Write VEP input
# ---------------------------------------------------------------------

with OUTPUT.open("w", newline="", encoding="utf-8") as fh:

    writer = csv.writer(
        fh,
        delimiter="\t",
        lineterminator="\n"
    )

    writer.writerows(vep_rows)


# ---------------------------------------------------------------------
# Write traceability
# ---------------------------------------------------------------------

trace_header = [
    "Source_Row",
    "Candidate_Gene",
    "Source_Variant_ID",
    "VEP_Record_ID",
    "Variant_Chromosome",
    "Variant_Start",
    "Variant_End",
    "Source_Alleles",
    "Reference_Allele",
    "Alternate_Allele",
    "Alternate_Index",
    "Source_Alternate_Count",
    "Representation",
    "VEP_Strand",
    "Status",
    "Reason",
]


with TRACE.open("w", newline="", encoding="utf-8") as fh:

    writer = csv.writer(
        fh,
        delimiter="\t",
        lineterminator="\n"
    )

    writer.writerow(trace_header)
    writer.writerows(trace_rows)


# ---------------------------------------------------------------------
# QC calculations
# ---------------------------------------------------------------------

source_variant_ids = [
    row["Variant_ID"].strip()
    for row in source_rows
]

unique_source_variant_ids = len(set(source_variant_ids))

vep_record_ids = [
    row[5]
    for row in vep_rows
]

unique_vep_record_ids = len(set(vep_record_ids))

multiallelic_source_count = sum(
    1
    for row in source_rows
    if len(row["Alleles"].split("|")) > 2
)

biallelic_source_count = source_count - multiallelic_source_count

expected_vep_records = sum(
    max(0, len(row["Alleles"].split("|")) - 1)
    for row in source_rows
)

actual_vep_records = len(vep_rows)

# Number of VEP records generated from multiallelic sources
multiallelic_vep_records = sum(
    len(row["Alleles"].split("|")) - 1
    for row in source_rows
    if len(row["Alleles"].split("|")) > 2
)


qc_rows = [
    [
        "Metric",
        "Value",
        "Status",
    ],
    [
        "Source records",
        source_count,
        "PASS" if source_count == 24896 else "FAIL",
    ],
    [
        "Unique source Variant_ID",
        unique_source_variant_ids,
        "PASS" if unique_source_variant_ids == source_count else "FAIL",
    ],
    [
        "Biallelic source variants",
        biallelic_source_count,
        "PASS",
    ],
    [
        "Multiallelic source variants",
        multiallelic_source_count,
        "PASS",
    ],
    [
        "Expected VEP allele records",
        expected_vep_records,
        "PASS",
    ],
    [
        "Actual VEP allele records",
        actual_vep_records,
        "PASS" if actual_vep_records == expected_vep_records else "FAIL",
    ],
    [
        "VEP records from multiallelic sources",
        multiallelic_vep_records,
        "PASS",
    ],
    [
        "Failed source conversions",
        len(failed_sources),
        "PASS" if len(failed_sources) == 0 else "FAIL",
    ],
    [
        "Unique VEP record IDs",
        unique_vep_record_ids,
        "PASS" if unique_vep_record_ids == actual_vep_records else "FAIL",
    ],
    [
        "VEP input created",
        OUTPUT.exists(),
        "PASS" if OUTPUT.exists() else "FAIL",
    ],
    [
        "Traceability created",
        TRACE.exists(),
        "PASS" if TRACE.exists() else "FAIL",
    ],
]


with QC.open("w", newline="", encoding="utf-8") as fh:

    writer = csv.writer(fh)
    writer.writerows(qc_rows)


overall_status = (
    "PASS"
    if all(row[2] == "PASS" for row in qc_rows[1:])
    else "FAIL"
)


# ---------------------------------------------------------------------
# Console summary
# ---------------------------------------------------------------------

print("=" * 70)
print("VEP 116 INPUT PREPARATION")
print("=" * 70)
print(f"Source variants:                    {source_count}")
print(f"Unique source Variant_IDs:          {unique_source_variant_ids}")
print(f"Biallelic source variants:          {biallelic_source_count}")
print(f"Multiallelic source variants:       {multiallelic_source_count}")
print(f"Expected VEP allele records:        {expected_vep_records}")
print(f"Actual VEP allele records:          {actual_vep_records}")
print(f"VEP records from multiallelics:     {multiallelic_vep_records}")
print(f"Failed source conversions:          {len(failed_sources)}")
print(f"Unique VEP record IDs:              {unique_vep_record_ids}")
print()
print(f"VEP input:                           {OUTPUT}")
print(f"Traceability:                       {TRACE}")
print(f"QC:                                 {QC}")
print()
print(f"OVERALL STATUS:                     {overall_status}")
print("=" * 70)


if overall_status != "PASS":
    raise SystemExit(1)
