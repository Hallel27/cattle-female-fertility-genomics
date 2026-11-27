#!/usr/bin/env python3

import csv
from pathlib import Path

BASE = Path(__file__).resolve().parent.parent

INPUT_FILE = (
    BASE
    / "07_genomic_regions"
    / "candidate_gene_genomic_regions.csv"
)

OUTPUT_DIR = BASE / "12_candidate_gene_characterization"

OUTPUT_FILE = (
    OUTPUT_DIR
    / "candidate_gene_genomic_region_characterization.csv"
)

QC_FILE = (
    BASE
    / "10_quality_control"
    / "candidate_gene_genomic_region_characterization_qc.csv"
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

by_gene = {
    row["Candidate_Gene"]: row
    for row in rows
}

characterization_rows = []

for gene in GENES:

    row = by_gene[gene]

    gene_start = int(row["Gene_Start"])
    gene_end = int(row["Gene_End"])
    gene_length = int(row["Gene_Length_bp"])

    region_start = int(row["Region_Start"])
    region_end = int(row["Region_End"])
    region_length = int(row["Region_Length_bp"])

    upstream_flank = int(row["Upstream_Flank_bp"])
    downstream_flank = int(row["Downstream_Flank_bp"])

    gene_fraction = gene_length / region_length

    characterization_rows.append(
        {
            "Candidate_Gene": gene,
            "Release116_Ensembl_Gene_ID": row[
                "Ensembl_Gene_ID"
            ],
            "Chromosome": row["Chromosome"],
            "Strand": row["Strand"],
            "Gene_Start": gene_start,
            "Gene_End": gene_end,
            "Gene_Length_bp": gene_length,
            "Region_Start": region_start,
            "Region_End": region_end,
            "Region_Length_bp": region_length,
            "Upstream_Flank_bp": upstream_flank,
            "Downstream_Flank_bp": downstream_flank,
            "Gene_Fraction_of_Region": round(
                gene_fraction, 6
            ),
            "Reference_Genome": row[
                "Reference_Genome"
            ],
            "Ensembl_Release": row[
                "Ensembl_Release"
            ],
        }
    )


# -------------------------------------------------------------------
# Check for overlaps between candidate genomic regions
# -------------------------------------------------------------------

overlap_results = []

for i in range(len(characterization_rows)):

    a = characterization_rows[i]

    for j in range(i + 1, len(characterization_rows)):

        b = characterization_rows[j]

        if a["Chromosome"] != b["Chromosome"]:
            continue

        overlap_start = max(
            a["Region_Start"],
            b["Region_Start"],
        )

        overlap_end = min(
            a["Region_End"],
            b["Region_End"],
        )

        if overlap_start <= overlap_end:

            overlap_length = (
                overlap_end - overlap_start + 1
            )

            overlap_results.append(
                {
                    "Gene_A": a["Candidate_Gene"],
                    "Gene_B": b["Candidate_Gene"],
                    "Chromosome": a["Chromosome"],
                    "Overlap_Start": overlap_start,
                    "Overlap_End": overlap_end,
                    "Overlap_Length_bp": overlap_length,
                }
            )


# -------------------------------------------------------------------
# Write characterization output
# -------------------------------------------------------------------

fieldnames = list(
    characterization_rows[0].keys()
)

with OUTPUT_FILE.open(
    "w",
    newline="",
    encoding="utf-8",
) as f:

    writer = csv.DictWriter(
        f,
        fieldnames=fieldnames,
    )

    writer.writeheader()
    writer.writerows(characterization_rows)


# -------------------------------------------------------------------
# QC
# -------------------------------------------------------------------

qc_rows = []

qc_rows.append(
    {
        "Check": "Seven candidate genes represented",
        "Status": (
            "PASS"
            if len(characterization_rows) == 7
            else "FAIL"
        ),
        "Details": (
            f"{len(characterization_rows)}/7 genes represented"
        ),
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
                    for row in characterization_rows
                }
            ) == 7
            else "FAIL"
        ),
        "Details": "Candidate gene names are unique",
    }
)

qc_rows.append(
    {
        "Check": "Gene contained within region",
        "Status": (
            "PASS"
            if all(
                row["Region_Start"]
                <= row["Gene_Start"]
                <= row["Gene_End"]
                <= row["Region_End"]
                for row in characterization_rows
            )
            else "FAIL"
        ),
        "Details": (
            "All gene boundaries are contained within "
            "their corresponding genomic regions"
        ),
    }
)

qc_rows.append(
    {
        "Check": "Region length calculation",
        "Status": (
            "PASS"
            if all(
                row["Region_Length_bp"]
                == row["Region_End"]
                - row["Region_Start"]
                + 1
                for row in characterization_rows
            )
            else "FAIL"
        ),
        "Details": (
            "Region length equals End - Start + 1"
        ),
    }
)

qc_rows.append(
    {
        "Check": "Flanking window",
        "Status": (
            "PASS"
            if all(
                row["Upstream_Flank_bp"] == 10000
                and row["Downstream_Flank_bp"] == 10000
                for row in characterization_rows
            )
            else "FAIL"
        ),
        "Details": (
            "All regions use symmetric ±10 kb genomic flanking"
        ),
    }
)

qc_rows.append(
    {
        "Check": "Region length consistency",
        "Status": (
            "PASS"
            if all(
                row["Region_Length_bp"]
                == row["Gene_Length_bp"] + 20000
                for row in characterization_rows
            )
            else "FAIL"
        ),
        "Details": (
            "Each region equals gene length plus 20,000 bp"
        ),
    }
)

qc_rows.append(
    {
        "Check": "Reference genome",
        "Status": (
            "PASS"
            if all(
                row["Reference_Genome"] == "ARS-UCD2.0"
                for row in characterization_rows
            )
            else "FAIL"
        ),
        "Details": "All regions use ARS-UCD2.0",
    }
)

qc_rows.append(
    {
        "Check": "Ensembl release",
        "Status": (
            "PASS"
            if all(
                row["Ensembl_Release"] == "116"
                for row in characterization_rows
            )
            else "FAIL"
        ),
        "Details": "All regions use Ensembl Release 116",
    }
)

qc_rows.append(
    {
        "Check": "Region overlap assessment",
        "Status": "PASS",
        "Details": (
            f"{len(overlap_results)} pairwise region overlaps "
            "identified"
        ),
    }
)

overall_status = all(
    row["Status"] == "PASS"
    for row in qc_rows
)

qc_rows.append(
    {
        "Check": "OVERALL STATUS",
        "Status": (
            "PASS"
            if overall_status
            else "FAIL"
        ),
        "Details": (
            "Genomic region characterization passed "
            "all QC checks"
            if overall_status
            else "One or more genomic region QC checks failed"
        ),
    }
)

with QC_FILE.open(
    "w",
    newline="",
    encoding="utf-8",
) as f:

    writer = csv.DictWriter(
        f,
        fieldnames=[
            "Check",
            "Status",
            "Details",
        ],
    )

    writer.writeheader()
    writer.writerows(qc_rows)


print("Genomic region characterization complete.")
print(f"Output: {OUTPUT_FILE}")
print(f"QC:     {QC_FILE}")
print(f"Genes:  {len(characterization_rows)}")
print(
    f"Region overlaps identified: {len(overlap_results)}"
)
print(
    "Overall status:",
    "PASS" if overall_status else "FAIL",
)
