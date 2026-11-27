#!/usr/bin/env python3

import csv
from pathlib import Path

BASE = Path(__file__).resolve().parent.parent

PROTEIN_FILE = (
    BASE
    / "05_proteins"
    / "candidate_proteins.csv"
)

TRANSCRIPT_FILE = (
    BASE
    / "04_gene_structure"
    / "candidate_transcripts.csv"
)

OUTPUT_DIR = BASE / "12_candidate_gene_characterization"

OUTPUT_FILE = (
    OUTPUT_DIR
    / "candidate_gene_protein_characterization.csv"
)

QC_FILE = (
    BASE
    / "10_quality_control"
    / "candidate_gene_protein_characterization_qc.csv"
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


proteins = read_csv(PROTEIN_FILE)
transcripts = read_csv(TRANSCRIPT_FILE)

protein_by_gene = {}

for row in proteins:
    protein_by_gene.setdefault(
        row["Candidate_Gene"], []
    ).append(row)

transcript_by_gene = {}

for row in transcripts:
    transcript_by_gene.setdefault(
        row["Candidate_Gene"], []
    ).append(row)


output_rows = []

for gene in GENES:

    gene_proteins = protein_by_gene.get(gene, [])
    gene_transcripts = transcript_by_gene.get(gene, [])

    canonical_proteins = [
        row for row in gene_proteins
        if row["Canonical"] == "Yes"
    ]

    canonical_transcripts = [
        row for row in gene_transcripts
        if row["Canonical"] == "Yes"
    ]

    if canonical_proteins:
        protein = canonical_proteins[0]
    else:
        protein = {}

    if canonical_transcripts:
        transcript = canonical_transcripts[0]
    else:
        transcript = {}

    sequence = protein.get("Protein_Sequence", "")

    reported_length = (
        int(protein["Protein_Length_aa"])
        if protein.get("Protein_Length_aa")
        else ""
    )

    actual_length = len(sequence) if sequence else ""

    output_rows.append(
        {
            "Candidate_Gene": gene,
            "Canonical_Transcript_ID": transcript.get(
                "Transcript_ID", ""
            ),
            "Canonical_Transcript_Name": transcript.get(
                "Transcript_Name", ""
            ),
            "Canonical_Protein_ID": protein.get(
                "Protein_ID", ""
            ),
            "Protein_Version": protein.get(
                "Protein_Version", ""
            ),
            "Protein_Length_Reported_aa": reported_length,
            "Protein_Length_Sequence_aa": actual_length,
            "Protein_Length_Match": (
                "Yes"
                if reported_length == actual_length
                and reported_length != ""
                else "No"
            ),
            "Protein_Sequence": sequence,
            "Reference_Genome": protein.get(
                "Reference_Genome", ""
            ),
            "Ensembl_Release": protein.get(
                "Ensembl_Release", ""
            ),
            "Protein_Source": protein.get(
                "Protein_Source", ""
            ),
        }
    )


# -------------------------------------------------------------------
# Protein length ranking
# -------------------------------------------------------------------

length_sorted = sorted(
    output_rows,
    key=lambda x: x["Protein_Length_Reported_aa"],
    reverse=True,
)

length_rank = {
    row["Candidate_Gene"]: rank
    for rank, row in enumerate(length_sorted, start=1)
}

for row in output_rows:
    row["Protein_Length_Rank_Longest_to_Shortest"] = (
        length_rank[row["Candidate_Gene"]]
    )


# -------------------------------------------------------------------
# Write output
# -------------------------------------------------------------------

fieldnames = list(output_rows[0].keys())

with OUTPUT_FILE.open("w", newline="", encoding="utf-8") as f:
    writer = csv.DictWriter(f, fieldnames=fieldnames)
    writer.writeheader()
    writer.writerows(output_rows)


# -------------------------------------------------------------------
# QC
# -------------------------------------------------------------------

qc_rows = []

qc_rows.append(
    {
        "Check": "Seven candidate genes represented",
        "Status": (
            "PASS"
            if len(output_rows) == 7
            else "FAIL"
        ),
        "Details": f"{len(output_rows)}/7 genes represented",
    }
)

qc_rows.append(
    {
        "Check": "Exactly one canonical protein per gene",
        "Status": (
            "PASS"
            if all(
                len(
                    [
                        p for p in protein_by_gene.get(gene, [])
                        if p["Canonical"] == "Yes"
                    ]
                ) == 1
                for gene in GENES
            )
            else "FAIL"
        ),
        "Details": (
            "Each candidate gene has exactly one "
            "canonical protein record"
        ),
    }
)

qc_rows.append(
    {
        "Check": "Canonical proteins present",
        "Status": (
            "PASS"
            if all(
                row["Canonical_Protein_ID"]
                for row in output_rows
            )
            else "FAIL"
        ),
        "Details": (
            "All seven candidate genes have canonical "
            "protein identifiers"
        ),
    }
)

qc_rows.append(
    {
        "Check": "Protein sequences present",
        "Status": (
            "PASS"
            if all(
                row["Protein_Sequence"]
                for row in output_rows
            )
            else "FAIL"
        ),
        "Details": (
            "All seven canonical proteins have sequences"
        ),
    }
)

qc_rows.append(
    {
        "Check": "Reported and sequence lengths agree",
        "Status": (
            "PASS"
            if all(
                row["Protein_Length_Match"] == "Yes"
                for row in output_rows
            )
            else "FAIL"
        ),
        "Details": (
            "Reported protein lengths match actual "
            "sequence lengths"
        ),
    }
)

qc_rows.append(
    {
        "Check": "Protein IDs unique",
        "Status": (
            "PASS"
            if len(
                {
                    row["Canonical_Protein_ID"]
                    for row in output_rows
                }
            ) == 7
            else "FAIL"
        ),
        "Details": "Seven unique canonical protein IDs",
    }
)

qc_rows.append(
    {
        "Check": "Valid amino acid sequences",
        "Status": (
            "PASS"
            if all(
                set(row["Protein_Sequence"])
                <= set("ACDEFGHIKLMNPQRSTVWY")
                for row in output_rows
            )
            else "FAIL"
        ),
        "Details": (
            "Sequences contain standard amino acid "
            "characters only"
        ),
    }
)

qc_rows.append(
    {
        "Check": "Reference genome consistency",
        "Status": (
            "PASS"
            if all(
                row["Reference_Genome"] == "ARS-UCD2.0"
                for row in output_rows
            )
            else "FAIL"
        ),
        "Details": "All protein records use ARS-UCD2.0",
    }
)

qc_rows.append(
    {
        "Check": "Ensembl release consistency",
        "Status": (
            "PASS"
            if all(
                row["Ensembl_Release"] == "116"
                for row in output_rows
            )
            else "FAIL"
        ),
        "Details": "All protein records use Ensembl Release 116",
    }
)

qc_rows.append(
    {
        "Check": "Protein length ranks",
        "Status": (
            "PASS"
            if sorted(
                row[
                    "Protein_Length_Rank_Longest_to_Shortest"
                ]
                for row in output_rows
            ) == list(range(1, 8))
            else "FAIL"
        ),
        "Details": "Seven unique protein length ranks assigned",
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
            "Protein characterization passed all QC checks"
            if overall_status
            else "One or more protein characterization QC checks failed"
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


print("Protein characterization complete.")
print(f"Output: {OUTPUT_FILE}")
print(f"QC:     {QC_FILE}")
print(f"Genes:  {len(output_rows)}")
print(
    "Overall status:",
    "PASS" if overall_status else "FAIL",
)
