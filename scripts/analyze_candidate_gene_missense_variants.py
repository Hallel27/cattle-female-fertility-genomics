#!/usr/bin/env python3

import csv
import re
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
    / "candidate_gene_missense_variants.csv"
)

QC_FILE = (
    BASE_DIR
    / "10_quality_control"
    / "candidate_gene_missense_variants_qc.csv"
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


def parse_sift(value):
    value = value.strip()

    if not value or value == "-":
        return "", ""

    match = re.match(
        r"^(.+?)\(([-+]?(?:\d+(?:\.\d*)?|\.\d+))\)$",
        value,
    )

    if not match:
        return value, ""

    return match.group(1), match.group(2)


def read_missense_annotations():

    if not INPUT_FILE.exists():
        raise FileNotFoundError(
            f"Input file not found: {INPUT_FILE}"
        )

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
        }

        missing = required - set(reader.fieldnames or [])

        if missing:
            raise RuntimeError(
                "VEP annotation file is missing required columns: "
                + ", ".join(sorted(missing))
            )

        for row in reader:

            gene = row["Candidate_Gene"].strip()

            consequences = {
                item.strip()
                for item in row["Consequence"].split(",")
                if item.strip()
            }

            if (
                gene in CANDIDATE_GENES
                and "missense_variant" in consequences
            ):
                rows.append(row)

    return rows


def main():

    missense_rows = read_missense_annotations()

    record_rows = defaultdict(list)

    for row in missense_rows:
        record_rows[row["VEP_Record_ID"]].append(row)

    unique_records = set(record_rows)

    output_rows = []

    gene_counts = Counter()
    sift_prediction_counts = Counter()
    transcript_count_distribution = Counter()

    for record_id in sorted(record_rows):

        rows = record_rows[record_id]

        transcript_count = len(rows)

        transcript_count_distribution[
            transcript_count
        ] += 1

        for row in rows:

            sift_prediction, sift_score = parse_sift(
                row["SIFT"]
            )

            output_rows.append(
                {
                    "Candidate_Gene": row["Candidate_Gene"],
                    "Original_Variant_ID": row[
                        "Original_Variant_ID"
                    ],
                    "VEP_Record_ID": record_id,
                    "VEP_Location": row["VEP_Location"],
                    "VEP_Allele": row["VEP_Allele"],
                    "Gene_ID": row["Gene_ID"],
                    "Transcript_ID": row["Transcript_ID"],
                    "Consequence": row["Consequence"],
                    "IMPACT": row["IMPACT"],
                    "Protein_Position": row[
                        "Protein_Position"
                    ],
                    "Amino_Acids": row["Amino_Acids"],
                    "Codons": row["Codons"],
                    "Protein_ID": row["Protein_ID"],
                    "SIFT": row["SIFT"],
                    "SIFT_Prediction": sift_prediction,
                    "SIFT_Score": sift_score,
                    "Canonical": row["Canonical"],
                    "Biotype": row["Biotype"],
                    "Variant_Class": row["Variant_Class"],
                    "Reference_Allele": row[
                        "Reference_Allele"
                    ],
                    "Alternate_Allele": row[
                        "Alternate_Allele"
                    ],
                    "Representation": row[
                        "Representation"
                    ],
                    "Transcript_Annotation_Count": (
                        transcript_count
                    ),
                    "Multiple_Transcript_Annotations": (
                        "Yes"
                        if transcript_count > 1
                        else "No"
                    ),
                }
            )

            gene_counts[row["Candidate_Gene"]] += 1

            if sift_prediction:
                sift_prediction_counts[
                    sift_prediction
                ] += 1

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
        writer.writerows(output_rows)

    unique_original_variants = {
        row["Original_Variant_ID"]
        for row in output_rows
    }

    protein_annotated = {
        row["VEP_Record_ID"]
        for row in output_rows
        if row["Protein_ID"].strip()
    }

    amino_acid_annotated = {
        row["VEP_Record_ID"]
        for row in output_rows
        if row["Amino_Acids"].strip()
    }

    codon_annotated = {
        row["VEP_Record_ID"]
        for row in output_rows
        if row["Codons"].strip()
    }

    sift_records = {
        row["VEP_Record_ID"]
        for row in output_rows
        if row["SIFT_Prediction"].strip()
    }

    canonical_records = {
        row["VEP_Record_ID"]
        for row in output_rows
        if row["Canonical"].strip() == "YES"
    }

    qc_rows = [
        {
            "QC_Item": "Input VEP annotation file exists",
            "Expected": "Yes",
            "Observed": "Yes",
            "Status": "PASS",
        },
        {
            "QC_Item": "Missense annotation rows",
            "Expected": ">0",
            "Observed": str(len(missense_rows)),
            "Status": (
                "PASS"
                if missense_rows
                else "FAIL"
            ),
        },
        {
            "QC_Item": "Unique missense VEP records",
            "Expected": ">0",
            "Observed": str(len(unique_records)),
            "Status": (
                "PASS"
                if unique_records
                else "FAIL"
            ),
        },
        {
            "QC_Item": "Candidate genes represented",
            "Expected": "7",
            "Observed": str(len(gene_counts)),
            "Status": (
                "PASS"
                if len(gene_counts) == 7
                else "FAIL"
            ),
        },
        {
            "QC_Item": "Unique original variants represented",
            "Expected": ">0",
            "Observed": str(len(unique_original_variants)),
            "Status": (
                "PASS"
                if unique_original_variants
                else "FAIL"
            ),
        },
        {
            "QC_Item": "Protein annotations",
            "Expected": ">0",
            "Observed": str(len(protein_annotated)),
            "Status": (
                "PASS"
                if protein_annotated
                else "FAIL"
            ),
        },
        {
            "QC_Item": "Amino acid annotations",
            "Expected": ">0",
            "Observed": str(len(amino_acid_annotated)),
            "Status": (
                "PASS"
                if amino_acid_annotated
                else "FAIL"
            ),
        },
        {
            "QC_Item": "Codon annotations",
            "Expected": ">0",
            "Observed": str(len(codon_annotated)),
            "Status": (
                "PASS"
                if codon_annotated
                else "FAIL"
            ),
        },
        {
            "QC_Item": "SIFT annotations",
            "Expected": ">0",
            "Observed": str(len(sift_records)),
            "Status": (
                "PASS"
                if sift_records
                else "FAIL"
            ),
        },
        {
            "QC_Item": "Functional output file created",
            "Expected": "Yes",
            "Observed": (
                "Yes"
                if OUTPUT_FILE.exists()
                else "No"
            ),
            "Status": (
                "PASS"
                if OUTPUT_FILE.exists()
                else "FAIL"
            ),
        },
    ]

    overall_status = (
        "PASS"
        if all(
            row["Status"] == "PASS"
            for row in qc_rows
        )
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

    unique_gene_counts = Counter()

    for record_id in unique_records:
        gene = record_rows[record_id][0]["Candidate_Gene"]
        unique_gene_counts[gene] += 1

    print("CANDIDATE GENE MISSENSE VARIANT ANALYSIS")
    print("=" * 55)

    print(
        f"Missense annotation rows:              "
        f"{len(missense_rows)}"
    )

    print(
        f"Unique missense VEP records:            "
        f"{len(unique_records)}"
    )

    print(
        f"Unique original variants:               "
        f"{len(unique_original_variants)}"
    )

    print(
        f"Protein annotated records:              "
        f"{len(protein_annotated)}"
    )

    print(
        f"Amino acid annotated records:           "
        f"{len(amino_acid_annotated)}"
    )

    print(
        f"Codon annotated records:                "
        f"{len(codon_annotated)}"
    )

    print(
        f"SIFT annotated records:                 "
        f"{len(sift_records)}"
    )

    print(
        f"Canonical transcript records:           "
        f"{len(canonical_records)}"
    )

    print()

    print("Unique missense records by candidate gene:")

    for gene in sorted(CANDIDATE_GENES):
        print(
            f"  {gene}: "
            f"{unique_gene_counts.get(gene, 0)}"
        )

    print()

    print("SIFT predictions:")

    for prediction, count in sorted(
        sift_prediction_counts.items()
    ):
        print(
            f"  {prediction}: {count}"
        )

    print()

    print(
        "Transcript annotation distribution "
        "among unique missense records:"
    )

    for count, number in sorted(
        transcript_count_distribution.items()
    ):
        print(
            f"  {count} transcript annotation(s): "
            f"{number} VEP record(s)"
        )

    print()

    print(f"Output: {OUTPUT_FILE}")
    print(f"QC:     {QC_FILE}")
    print(f"OVERALL STATUS: {overall_status}")


if __name__ == "__main__":
    main()
