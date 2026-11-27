#!/usr/bin/env python3

import csv
from pathlib import Path

BASE = Path(__file__).resolve().parent.parent

INPUT_FILE = (
    BASE
    / "12_candidate_gene_characterization"
    / "master_candidate_gene_characterization.csv"
)

OUTPUT_DIR = BASE / "12_candidate_gene_characterization"

OUTPUT_FILE = (
    OUTPUT_DIR
    / "candidate_gene_genomic_architecture.csv"
)

QC_FILE = (
    BASE
    / "10_quality_control"
    / "candidate_gene_genomic_architecture_qc.csv"
)

GENES = [
    "GDF9",
    "BMP15",
    "FSHR",
    "LHCGR",
    "AMH",
    "ESR1",
    "IGF1",
]


def read_csv(path):
    with path.open("r", newline="", encoding="utf-8") as f:
        return list(csv.DictReader(f))


rows = read_csv(INPUT_FILE)

by_gene = {row["Candidate_Gene"]: row for row in rows}

architecture_rows = []

for gene in GENES:
    row = by_gene[gene]

    start = int(row["Gene_Start"])
    end = int(row["Gene_End"])
    length = int(row["Gene_Length_bp"])

    architecture_rows.append(
        {
            "Candidate_Gene": gene,
            "Release116_Ensembl_Gene_ID": row[
                "Release116_Ensembl_Gene_ID"
            ],
            "Chromosome": row["Chromosome"],
            "Gene_Start": start,
            "Gene_End": end,
            "Gene_Length_bp": length,
            "Strand": row["Strand"],
            "Gene_Biotype": row["Gene_Biotype"],
            "Reference_Genome": row["Reference_Genome"],
            "Assembly_INSDC": row["Assembly_INSDC"],
            "Ensembl_Release": row["Ensembl_Release"],
        }
    )


# Sort by chromosome and genomic start for positional interpretation.
def chromosome_sort_key(row):
    chrom = row["Chromosome"]

    if chrom.isdigit():
        return (0, int(chrom))

    if chrom == "X":
        return (1, 0)

    if chrom == "Y":
        return (2, 0)

    return (3, chrom)


architecture_rows = sorted(
    architecture_rows,
    key=chromosome_sort_key,
)

# Add genomic length rank.
length_sorted = sorted(
    architecture_rows,
    key=lambda x: x["Gene_Length_bp"],
    reverse=True,
)

length_rank = {
    row["Candidate_Gene"]: rank
    for rank, row in enumerate(length_sorted, start=1)
}

for row in architecture_rows:
    row["Gene_Length_Rank_Longest_to_Shortest"] = length_rank[
        row["Candidate_Gene"]
    ]


# Write output.
fieldnames = list(architecture_rows[0].keys())

with OUTPUT_FILE.open("w", newline="", encoding="utf-8") as f:
    writer = csv.DictWriter(f, fieldnames=fieldnames)
    writer.writeheader()
    writer.writerows(architecture_rows)


# -------------------------------------------------------------------
# QC
# -------------------------------------------------------------------

qc_rows = []

qc_rows.append(
    {
        "Check": "Seven candidate genes represented",
        "Status": (
            "PASS"
            if len(architecture_rows) == 7
            else "FAIL"
        ),
        "Details": f"{len(architecture_rows)}/7 genes represented",
    }
)

qc_rows.append(
    {
        "Check": "Candidate gene uniqueness",
        "Status": (
            "PASS"
            if len(
                {
                    row["Candidate_Gene"]
                    for row in architecture_rows
                }
            ) == 7
            else "FAIL"
        ),
        "Details": "Candidate gene names are unique",
    }
)

qc_rows.append(
    {
        "Check": "Coordinates valid",
        "Status": (
            "PASS"
            if all(
                int(row["Gene_Start"]) <= int(row["Gene_End"])
                for row in architecture_rows
            )
            else "FAIL"
        ),
        "Details": "Start coordinates do not exceed end coordinates",
    }
)

qc_rows.append(
    {
        "Check": "Gene length calculation",
        "Status": (
            "PASS"
            if all(
                int(row["Gene_Length_bp"])
                == int(row["Gene_End"])
                - int(row["Gene_Start"])
                + 1
                for row in architecture_rows
            )
            else "FAIL"
        ),
        "Details": "Gene length equals End - Start + 1",
    }
)

qc_rows.append(
    {
        "Check": "Strand values",
        "Status": (
            "PASS"
            if all(
                row["Strand"] in {"+", "-"}
                for row in architecture_rows
            )
            else "FAIL"
        ),
        "Details": "All genes have valid strand orientation",
    }
)

qc_rows.append(
    {
        "Check": "Reference genome",
        "Status": (
            "PASS"
            if all(
                row["Reference_Genome"] == "ARS-UCD2.0"
                for row in architecture_rows
            )
            else "FAIL"
        ),
        "Details": "All genes use ARS-UCD2.0",
    }
)

qc_rows.append(
    {
        "Check": "Assembly accession",
        "Status": (
            "PASS"
            if all(
                row["Assembly_INSDC"] == "GCA_002263795.4"
                for row in architecture_rows
            )
            else "FAIL"
        ),
        "Details": "All genes use GCA_002263795.4",
    }
)

qc_rows.append(
    {
        "Check": "Ensembl release",
        "Status": (
            "PASS"
            if all(
                row["Ensembl_Release"] == "116"
                for row in architecture_rows
            )
            else "FAIL"
        ),
        "Details": "All genes use Ensembl Release 116",
    }
)

qc_rows.append(
    {
        "Check": "Gene length ranks",
        "Status": (
            "PASS"
            if sorted(
                row["Gene_Length_Rank_Longest_to_Shortest"]
                for row in architecture_rows
            ) == list(range(1, 8))
            else "FAIL"
        ),
        "Details": "Seven unique gene length ranks assigned",
    }
)

overall_status = all(
    row["Status"] == "PASS"
    for row in qc_rows
)

qc_rows.append(
    {
        "Check": "OVERALL STATUS",
        "Status": "PASS" if overall_status else "FAIL",
        "Details": (
            "Genomic architecture characterization passed all QC checks"
            if overall_status
            else "One or more genomic architecture QC checks failed"
        ),
    }
)

with QC_FILE.open("w", newline="", encoding="utf-8") as f:
    writer = csv.DictWriter(
        f,
        fieldnames=["Check", "Status", "Details"],
    )
    writer.writeheader()
    writer.writerows(qc_rows)


print("Genomic architecture characterization complete.")
print(f"Output: {OUTPUT_FILE}")
print(f"QC:     {QC_FILE}")
print(f"Genes:  {len(architecture_rows)}")
print(
    "Overall status:",
    "PASS" if overall_status else "FAIL",
)
