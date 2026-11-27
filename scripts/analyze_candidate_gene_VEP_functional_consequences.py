#!/usr/bin/env python3

import csv
from collections import Counter, defaultdict
from pathlib import Path


BASE_DIR = Path(
    "."
)

INPUT_FILE = (
    BASE_DIR
    / "12_candidate_gene_characterization"
    / "candidate_gene_VEP_annotations.csv"
)

OUTPUT_FILE = (
    BASE_DIR
    / "12_candidate_gene_characterization"
    / "candidate_gene_VEP_functional_consequences.csv"
)

QC_FILE = (
    BASE_DIR
    / "10_quality_control"
    / "candidate_gene_VEP_functional_consequences_qc.csv"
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

PROTEIN_ALTERING_CONSEQUENCES = {
    "missense_variant",
    "stop_gained",
    "stop_lost",
    "start_lost",
    "frameshift_variant",
    "inframe_insertion",
    "inframe_deletion",
}

SPLICE_CONSEQUENCES = {
    "splice_acceptor_variant",
    "splice_donor_variant",
    "splice_region_variant",
    "splice_polypyrimidine_tract_variant",
    "splice_donor_region_variant",
    "splice_donor_5th_base_variant",
}

OUTPUT_FIELDS = [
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
    "Canonical",
    "Biotype",
    "Variant_Class",
    "Reference_Allele",
    "Alternate_Allele",
    "Representation",
]


def split_consequences(value):
    if not value:
        return []

    return [
        item.strip()
        for item in value.split(",")
        if item.strip()
    ]


def classify_annotation(consequence):
    consequences = set(split_consequences(consequence))

    protein_altering = bool(
        consequences.intersection(PROTEIN_ALTERING_CONSEQUENCES)
    )

    splice_affecting = bool(
        consequences.intersection(SPLICE_CONSEQUENCES)
    )

    missense = "missense_variant" in consequences

    high_impact = "HIGH" in consequence

    return {
        "protein_altering": protein_altering,
        "splice_affecting": splice_affecting,
        "missense": missense,
        "high_impact": high_impact,
    }


def read_annotations():
    rows = []

    with INPUT_FILE.open(
        "r",
        encoding="utf-8",
        newline=""
    ) as handle:
        reader = csv.DictReader(handle)

        required = {
            "Candidate_Gene",
            "Original_Variant_ID",
            "VEP_Record_ID",
            "VEP_Location",
            "VEP_Allele",
            "Consequence",
            "IMPACT",
            "Protein_Position",
            "Amino_Acids",
            "Codons",
            "Protein_ID",
            "SIFT",
            "Canonical",
            "Biotype",
            "Variant_Class",
            "Reference_Allele",
            "Alternate_Allele",
            "Representation",
        }

        missing = required - set(reader.fieldnames or [])

        if missing:
            raise RuntimeError(
                "VEP annotation file is missing required columns: "
                + ", ".join(sorted(missing))
            )

        for row in reader:
            gene = row["Candidate_Gene"].strip()

            if gene in CANDIDATE_GENES:
                rows.append(row)

    return rows


def main():

    if not INPUT_FILE.exists():
        raise FileNotFoundError(
            f"Input file not found: {INPUT_FILE}"
        )

    rows = read_annotations()

    functional_rows = []

    gene_counts = Counter()
    consequence_counts = Counter()
    sift_counts = Counter()

    unique_all_records = set()
    unique_functional_records = set()
    unique_missense_records = set()
    unique_splice_records = set()

    protein_annotated_records = set()

    for row in rows:

        record_id = row["VEP_Record_ID"]
        gene = row["Candidate_Gene"]
        consequence = row["Consequence"]

        unique_all_records.add(record_id)

        classification = classify_annotation(consequence)

        if classification["protein_altering"]:
            functional_rows.append(row)
            unique_functional_records.add(record_id)
            gene_counts[gene] += 1

            for consequence_term in split_consequences(consequence):
                consequence_counts[consequence_term] += 1

        if classification["missense"]:
            unique_missense_records.add(record_id)

        if classification["splice_affecting"]:
            unique_splice_records.add(record_id)

        if row["Protein_ID"].strip():
            protein_annotated_records.add(record_id)

        sift = row["SIFT"].strip()

        if sift:
            sift_counts[sift] += 1

    with OUTPUT_FILE.open(
        "w",
        encoding="utf-8",
        newline=""
    ) as handle:

        writer = csv.DictWriter(
            handle,
            fieldnames=OUTPUT_FIELDS
        )

        writer.writeheader()

        for row in functional_rows:
            writer.writerow(
                {
                    field: row.get(field, "")
                    for field in OUTPUT_FIELDS
                }
            )

    qc_rows = []

    qc_rows.append(
        {
            "QC_Item": "Input VEP annotation file exists",
            "Expected": "Yes",
            "Observed": "Yes",
            "Status": "PASS",
        }
    )

    qc_rows.append(
        {
            "QC_Item": "Candidate gene annotation rows",
            "Expected": ">0",
            "Observed": str(len(rows)),
            "Status": "PASS" if rows else "FAIL",
        }
    )

    qc_rows.append(
        {
            "QC_Item": "Unique VEP records",
            "Expected": ">0",
            "Observed": str(len(unique_all_records)),
            "Status": (
                "PASS"
                if unique_all_records
                else "FAIL"
            ),
        }
    )

    qc_rows.append(
        {
            "QC_Item": "Unique protein altering VEP records",
            "Expected": ">0",
            "Observed": str(len(unique_functional_records)),
            "Status": (
                "PASS"
                if unique_functional_records
                else "FAIL"
            ),
        }
    )

    qc_rows.append(
        {
            "QC_Item": "Unique missense VEP records",
            "Expected": ">0",
            "Observed": str(len(unique_missense_records)),
            "Status": (
                "PASS"
                if unique_missense_records
                else "FAIL"
            ),
        }
    )

    qc_rows.append(
        {
            "QC_Item": "Unique splice affecting VEP records",
            "Expected": ">0",
            "Observed": str(len(unique_splice_records)),
            "Status": (
                "PASS"
                if unique_splice_records
                else "FAIL"
            ),
        }
    )

    qc_rows.append(
        {
            "QC_Item": "Protein annotated VEP records",
            "Expected": ">0",
            "Observed": str(len(protein_annotated_records)),
            "Status": (
                "PASS"
                if protein_annotated_records
                else "FAIL"
            ),
        }
    )

    qc_rows.append(
        {
            "QC_Item": "Functional output file created",
            "Expected": "Yes",
            "Observed": "Yes" if OUTPUT_FILE.exists() else "No",
            "Status": "PASS" if OUTPUT_FILE.exists() else "FAIL",
        }
    )

    overall_status = (
        "PASS"
        if all(row["Status"] == "PASS" for row in qc_rows)
        else "FAIL"
    )

    qc_rows.append(
        {
            "QC_Item": "OVERALL STATUS",
            "Expected": "PASS",
            "Observed": overall_status,
            "Status": overall_status,
        }
    )

    with QC_FILE.open(
        "w",
        encoding="utf-8",
        newline=""
    ) as handle:

        writer = csv.DictWriter(
            handle,
            fieldnames=[
                "QC_Item",
                "Expected",
                "Observed",
                "Status",
            ],
        )

        writer.writeheader()
        writer.writerows(qc_rows)

    print("VEP FUNCTIONAL CONSEQUENCE ANALYSIS")
    print("=" * 55)
    print(f"Candidate gene annotation rows:       {len(rows)}")
    print(f"Unique VEP records:                   {len(unique_all_records)}")
    print(
        f"Unique protein altering records:      "
        f"{len(unique_functional_records)}"
    )
    print(
        f"Unique missense records:              "
        f"{len(unique_missense_records)}"
    )
    print(
        f"Unique splice affecting records:      "
        f"{len(unique_splice_records)}"
    )
    print(
        f"Protein annotated records:            "
        f"{len(protein_annotated_records)}"
    )
    print()

    print("Protein altering consequence counts:")
    for consequence, count in consequence_counts.most_common():
        print(f"  {consequence}: {count}")

    print()

    print("Protein altering records by candidate gene:")
    for gene in sorted(CANDIDATE_GENES):
        print(
            f"  {gene}: {gene_counts.get(gene, 0)}"
        )

    print()

    print("SIFT annotations in VEP annotation set:")
    for value, count in sift_counts.most_common():
        print(f"  {value}: {count}")

    print()

    print(f"Output: {OUTPUT_FILE}")
    print(f"QC:     {QC_FILE}")
    print(f"OVERALL STATUS: {overall_status}")


if __name__ == "__main__":
    main()
