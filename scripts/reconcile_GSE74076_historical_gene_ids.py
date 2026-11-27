from pathlib import Path
import csv
import gzip


BASE = Path(__file__).resolve().parents[1]

EXPRESSION_DIR = BASE / "08_public_datasets" / "GSE74076"
OUTPUT_DIR = BASE / "12_candidate_gene_characterization"
QC_DIR = BASE / "10_quality_control"

OUTPUT_FILE = OUTPUT_DIR / "GSE74076_candidate_gene_identifier_reconciliation.csv"
QC_FILE = QC_DIR / "GSE74076_candidate_gene_identifier_reconciliation_qc.csv"


# Current thesis master identifiers: Ensembl Release 116, ARS-UCD2.0
# Historical identifiers: Ensembl Release 73 annotation used for GSE74076
RECONCILIATION = [
    {
        "Candidate_Gene": "GDF9",
        "Current_Ensembl_Release": "116",
        "Current_Ensembl_Gene_ID": "ENSBTAG00000009478",
        "Historical_Ensembl_Release": "73",
        "Historical_Ensembl_Gene_ID": "ENSBTAG00000009478",
        "Reconciliation_Basis": "Identifier directly present in GSE74076 expression files",
    },
    {
        "Candidate_Gene": "BMP15",
        "Current_Ensembl_Release": "116",
        "Current_Ensembl_Gene_ID": "ENSBTAG00000045782",
        "Historical_Ensembl_Release": "73",
        "Historical_Ensembl_Gene_ID": "ENSBTAG00000045782",
        "Reconciliation_Basis": "Identifier directly present in GSE74076 expression files",
    },
    {
        "Candidate_Gene": "FSHR",
        "Current_Ensembl_Release": "116",
        "Current_Ensembl_Gene_ID": "ENSBTAG00000032424",
        "Historical_Ensembl_Release": "73",
        "Historical_Ensembl_Gene_ID": "ENSBTAG00000032424",
        "Reconciliation_Basis": "Identifier directly present in GSE74076 expression files",
    },
    {
        "Candidate_Gene": "LHCGR",
        "Current_Ensembl_Release": "116",
        "Current_Ensembl_Gene_ID": "ENSBTAG00000016573",
        "Historical_Ensembl_Release": "73",
        "Historical_Ensembl_Gene_ID": "ENSBTAG00000016573",
        "Reconciliation_Basis": "Identifier directly present in GSE74076 expression files",
    },
    {
        "Candidate_Gene": "AMH",
        "Current_Ensembl_Release": "116",
        "Current_Ensembl_Gene_ID": "ENSBTAG00000073397",
        "Historical_Ensembl_Release": "73",
        "Historical_Ensembl_Gene_ID": "ENSBTAG00000014955",
        "Reconciliation_Basis": "Historical Release 73 GTF gene_name AMH; identifier confirmed in all GSE74076 expression files",
    },
    {
        "Candidate_Gene": "ESR1",
        "Current_Ensembl_Release": "116",
        "Current_Ensembl_Gene_ID": "ENSBTAG00000007159",
        "Historical_Ensembl_Release": "73",
        "Historical_Ensembl_Gene_ID": "ENSBTAG00000007159",
        "Reconciliation_Basis": "Identifier directly present in GSE74076 expression files",
    },
    {
        "Candidate_Gene": "IGF1",
        "Current_Ensembl_Release": "116",
        "Current_Ensembl_Gene_ID": "ENSBTAG00000011082",
        "Historical_Ensembl_Release": "73",
        "Historical_Ensembl_Gene_ID": "ENSBTAG00000011082",
        "Reconciliation_Basis": "Identifier directly present in GSE74076 expression files",
    },
]


def count_identifier_in_file(path, gene_id):
    count = 0

    with gzip.open(path, "rt") as handle:
        next(handle)

        for line in handle:
            fields = line.rstrip("\n").split("\t")

            if fields and fields[0] == gene_id:
                count += 1

    return count


def main():
    OUTPUT_DIR.mkdir(parents=True, exist_ok=True)
    QC_DIR.mkdir(parents=True, exist_ok=True)

    expression_files = sorted(EXPRESSION_DIR.glob("*.txt.gz"))

    if len(expression_files) != 26:
        raise RuntimeError(
            f"Expected 26 GSE74076 expression files, found {len(expression_files)}"
        )

    results = []

    for record in RECONCILIATION:
        historical_id = record["Historical_Ensembl_Gene_ID"]

        file_counts = []

        for expression_file in expression_files:
            count = count_identifier_in_file(expression_file, historical_id)

            file_counts.append(count)

        files_with_identifier = sum(count > 0 for count in file_counts)
        total_occurrences = sum(file_counts)

        result = dict(record)
        result["Expression_Files_Checked"] = len(expression_files)
        result["Expression_Files_With_Historical_ID"] = files_with_identifier
        result["Total_Historical_ID_Occurrences"] = total_occurrences
        result["Expression_Mapping_Status"] = (
            "PASS"
            if files_with_identifier == len(expression_files)
            and all(count == 1 for count in file_counts)
            else "CHECK"
        )

        results.append(result)

    fieldnames = list(results[0].keys())

    with OUTPUT_FILE.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fieldnames)
        writer.writeheader()
        writer.writerows(results)

    qc_rows = []

    qc_rows.append(
        {
            "QC_Item": "Candidate genes",
            "Value": len(results),
            "Expected": 7,
            "Status": "PASS" if len(results) == 7 else "FAIL",
        }
    )

    qc_rows.append(
        {
            "QC_Item": "GSE74076 expression files",
            "Value": len(expression_files),
            "Expected": 26,
            "Status": "PASS" if len(expression_files) == 26 else "FAIL",
        }
    )

    all_ids_present = all(
        row["Expression_Files_With_Historical_ID"] == 26
        for row in results
    )

    qc_rows.append(
        {
            "QC_Item": "Candidate historical IDs present in all samples",
            "Value": sum(
                row["Expression_Files_With_Historical_ID"] == 26
                for row in results
            ),
            "Expected": 7,
            "Status": "PASS" if all_ids_present else "FAIL",
        }
    )

    amh_row = next(row for row in results if row["Candidate_Gene"] == "AMH")

    qc_rows.append(
        {
            "QC_Item": "AMH historical identifier",
            "Value": amh_row["Historical_Ensembl_Gene_ID"],
            "Expected": "ENSBTAG00000014955",
            "Status": (
                "PASS"
                if amh_row["Historical_Ensembl_Gene_ID"]
                == "ENSBTAG00000014955"
                else "FAIL"
            ),
        }
    )

    qc_rows.append(
        {
            "QC_Item": "AMH historical ID sample coverage",
            "Value": amh_row["Expression_Files_With_Historical_ID"],
            "Expected": 26,
            "Status": (
                "PASS"
                if amh_row["Expression_Files_With_Historical_ID"] == 26
                else "FAIL"
            ),
        }
    )

    overall = all(row["Status"] == "PASS" for row in qc_rows)

    qc_rows.append(
        {
            "QC_Item": "Overall GSE74076 identifier reconciliation",
            "Value": "PASS" if overall else "FAIL",
            "Expected": "PASS",
            "Status": "PASS" if overall else "FAIL",
        }
    )

    with QC_FILE.open("w", newline="") as handle:
        writer = csv.DictWriter(
            handle,
            fieldnames=["QC_Item", "Value", "Expected", "Status"],
        )
        writer.writeheader()
        writer.writerows(qc_rows)

    print("=== GSE74076 HISTORICAL IDENTIFIER RECONCILIATION ===")
    print(f"Expression files checked: {len(expression_files)}")
    print()

    for row in results:
        print(
            f"{row['Candidate_Gene']}: "
            f"{row['Historical_Ensembl_Gene_ID']} -> "
            f"{row['Current_Ensembl_Gene_ID']} | "
            f"{row['Expression_Files_With_Historical_ID']}/26 | "
            f"{row['Expression_Mapping_Status']}"
        )

    print()
    print(f"Output: {OUTPUT_FILE}")
    print(f"QC: {QC_FILE}")
    print(f"Overall status: {'PASS' if overall else 'FAIL'}")


if __name__ == "__main__":
    main()
