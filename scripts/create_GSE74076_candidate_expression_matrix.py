from pathlib import Path
import csv
import gzip


BASE = Path(__file__).resolve().parents[1]

EXPRESSION_DIR = BASE / "08_public_datasets" / "GSE74076"
OUTPUT_DIR = BASE / "12_candidate_gene_characterization"
QC_DIR = BASE / "10_quality_control"

EXPRESSION_OUTPUT = (
    OUTPUT_DIR / "GSE74076_candidate_gene_expression_matrix.csv"
)

METADATA_OUTPUT = (
    OUTPUT_DIR / "GSE74076_candidate_gene_expression_metadata.csv"
)

QC_OUTPUT = (
    QC_DIR / "GSE74076_candidate_gene_expression_matrix_qc.csv"
)


# Current thesis candidate gene names and their identifiers
# used in the GSE74076 expression files.
#
# Six identifiers are directly shared with the current Ensembl
# Release 116 identifiers. AMH uses its historical Ensembl
# Release 73 identifier, formally reconciled in the preceding step.
CANDIDATE_GENES = [
    ("GDF9", "ENSBTAG00000009478"),
    ("BMP15", "ENSBTAG00000045782"),
    ("FSHR", "ENSBTAG00000032424"),
    ("LHCGR", "ENSBTAG00000016573"),
    ("AMH", "ENSBTAG00000014955"),
    ("ESR1", "ENSBTAG00000007159"),
    ("IGF1", "ENSBTAG00000011082"),
]


EXPECTED_SAMPLES = 26


def read_expression_file(path):
    values = {}

    with gzip.open(path, "rt") as handle:
        header = next(handle).rstrip("\n").split("\t")

        if len(header) != 2:
            raise ValueError(
                f"Unexpected header structure in {path.name}: {header}"
            )

        gene_column = header[0]
        sample_column = header[1]

        for line_number, line in enumerate(handle, start=2):
            fields = line.rstrip("\n").split("\t")

            if len(fields) != 2:
                raise ValueError(
                    f"Unexpected number of columns in {path.name}, "
                    f"line {line_number}: {fields}"
                )

            gene_id = fields[0]
            expression_value = fields[1]

            if gene_id in values:
                raise ValueError(
                    f"Duplicate gene ID {gene_id} in {path.name}"
                )

            values[gene_id] = expression_value

    return sample_column, values


def classify_sample(sample_name):
    if sample_name.startswith("Endo_H"):
        return "Endometrium", "High fertility"

    if sample_name.startswith("Endo_L"):
        return "Endometrium", "Low fertility"

    if sample_name.startswith("CL_H"):
        return "Corpus luteum", "High fertility"

    if sample_name.startswith("CL_L"):
        return "Corpus luteum", "Low fertility"

    raise ValueError(f"Unrecognized sample name: {sample_name}")


def main():
    OUTPUT_DIR.mkdir(parents=True, exist_ok=True)
    QC_DIR.mkdir(parents=True, exist_ok=True)

    expression_files = sorted(
        EXPRESSION_DIR.glob("*_raw_counts.txt.gz")
    )

    if len(expression_files) != EXPECTED_SAMPLES:
        raise RuntimeError(
            f"Expected {EXPECTED_SAMPLES} expression files, "
            f"found {len(expression_files)}"
        )

    expression_records = []
    metadata_records = []

    for path in expression_files:
        sample_name, values = read_expression_file(path)

        missing_candidates = [
            gene_symbol
            for gene_symbol, historical_id in CANDIDATE_GENES
            if historical_id not in values
        ]

        if missing_candidates:
            raise RuntimeError(
                f"Missing candidate genes in {path.name}: "
                f"{missing_candidates}"
            )

        record = {
            "Sample": sample_name,
        }

        for gene_symbol, historical_id in CANDIDATE_GENES:
            record[gene_symbol] = values[historical_id]

        expression_records.append(record)

        tissue, fertility_group = classify_sample(sample_name)

        metadata_records.append(
            {
                "Sample": sample_name,
                "Tissue": tissue,
                "Fertility_Group": fertility_group,
                "Source_Dataset": "GSE74076",
            }
        )

    expression_fields = (
        ["Sample"] +
        [gene_symbol for gene_symbol, _ in CANDIDATE_GENES]
    )

    with EXPRESSION_OUTPUT.open("w", newline="") as handle:
        writer = csv.DictWriter(
            handle,
            fieldnames=expression_fields,
        )
        writer.writeheader()
        writer.writerows(expression_records)

    metadata_fields = [
        "Sample",
        "Tissue",
        "Fertility_Group",
        "Source_Dataset",
    ]

    with METADATA_OUTPUT.open("w", newline="") as handle:
        writer = csv.DictWriter(
            handle,
            fieldnames=metadata_fields,
        )
        writer.writeheader()
        writer.writerows(metadata_records)

    qc_rows = []

    qc_rows.append(
        {
            "QC_Item": "Expression sample records",
            "Value": len(expression_records),
            "Expected": EXPECTED_SAMPLES,
            "Status": (
                "PASS"
                if len(expression_records) == EXPECTED_SAMPLES
                else "FAIL"
            ),
        }
    )

    qc_rows.append(
        {
            "QC_Item": "Candidate genes",
            "Value": len(CANDIDATE_GENES),
            "Expected": 7,
            "Status": (
                "PASS"
                if len(CANDIDATE_GENES) == 7
                else "FAIL"
            ),
        }
    )

    for gene_symbol, _ in CANDIDATE_GENES:
        present = sum(
            record[gene_symbol] != ""
            for record in expression_records
        )

        qc_rows.append(
            {
                "QC_Item": f"{gene_symbol} expression values present",
                "Value": present,
                "Expected": EXPECTED_SAMPLES,
                "Status": (
                    "PASS"
                    if present == EXPECTED_SAMPLES
                    else "FAIL"
                ),
            }
        )

    tissue_counts = {}
    fertility_counts = {}

    for record in metadata_records:
        tissue_counts[record["Tissue"]] = (
            tissue_counts.get(record["Tissue"], 0) + 1
        )

        fertility_counts[record["Fertility_Group"]] = (
            fertility_counts.get(record["Fertility_Group"], 0) + 1
        )

    qc_rows.append(
        {
            "QC_Item": "Endometrium samples",
            "Value": tissue_counts.get("Endometrium", 0),
            "Expected": 14,
            "Status": (
                "PASS"
                if tissue_counts.get("Endometrium", 0) == 14
                else "FAIL"
            ),
        }
    )

    qc_rows.append(
        {
            "QC_Item": "Corpus luteum samples",
            "Value": tissue_counts.get("Corpus luteum", 0),
            "Expected": 12,
            "Status": (
                "PASS"
                if tissue_counts.get("Corpus luteum", 0) == 12
                else "FAIL"
            ),
        }
    )

    qc_rows.append(
        {
            "QC_Item": "High fertility samples",
            "Value": fertility_counts.get("High fertility", 0),
            "Expected": 15,
            "Status": (
                "PASS"
                if fertility_counts.get("High fertility", 0) == 15
                else "FAIL"
            ),
        }
    )

    qc_rows.append(
        {
            "QC_Item": "Low fertility samples",
            "Value": fertility_counts.get("Low fertility", 0),
            "Expected": 11,
            "Status": (
                "PASS"
                if fertility_counts.get("Low fertility", 0) == 11
                else "FAIL"
            ),
        }
    )

    overall = all(row["Status"] == "PASS" for row in qc_rows)

    qc_rows.append(
        {
            "QC_Item": "Overall candidate expression matrix QC",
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

    print("=== GSE74076 CANDIDATE GENE EXPRESSION MATRIX ===")
    print(f"Samples: {len(expression_records)}")
    print(f"Candidate genes: {len(CANDIDATE_GENES)}")
    print()

    for gene_symbol, _ in CANDIDATE_GENES:
        print(
            f"{gene_symbol}: "
            f"{sum(record[gene_symbol] != '' for record in expression_records)}/"
            f"{EXPECTED_SAMPLES}"
        )

    print()
    print("Tissue distribution:")
    for tissue, count in tissue_counts.items():
        print(f"  {tissue}: {count}")

    print()
    print("Fertility group distribution:")
    for group, count in fertility_counts.items():
        print(f"  {group}: {count}")

    print()
    print(f"Expression matrix: {EXPRESSION_OUTPUT}")
    print(f"Metadata: {METADATA_OUTPUT}")
    print(f"QC: {QC_OUTPUT}")
    print(f"Overall QC: {'PASS' if overall else 'FAIL'}")


if __name__ == "__main__":
    main()
