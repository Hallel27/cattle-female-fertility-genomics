#!/usr/bin/env python3

import csv
from pathlib import Path

BASE = Path(__file__).resolve().parent.parent

TRANSCRIPT_FILE = (
    BASE / "04_gene_structure" / "candidate_transcripts.csv"
)

EXON_CDS_FILE = (
    BASE / "04_gene_structure" / "candidate_exons_cds.csv"
)

OUTPUT_DIR = BASE / "12_candidate_gene_characterization"

OUTPUT_FILE = (
    OUTPUT_DIR
    / "candidate_gene_transcript_exon_architecture.csv"
)

QC_FILE = (
    BASE / "10_quality_control"
    / "candidate_gene_transcript_exon_architecture_qc.csv"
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


transcripts = read_csv(TRANSCRIPT_FILE)
exons_cds = read_csv(EXON_CDS_FILE)

transcript_by_gene = {}
feature_by_gene = {}

for row in transcripts:
    transcript_by_gene.setdefault(
        row["Candidate_Gene"], []
    ).append(row)

for row in exons_cds:
    feature_by_gene.setdefault(
        row["Candidate_Gene"], []
    ).append(row)


output_rows = []

for gene in GENES:

    gene_transcripts = transcript_by_gene.get(gene, [])
    gene_features = feature_by_gene.get(gene, [])

    canonical_transcripts = [
        row for row in gene_transcripts
        if row["Canonical"] == "Yes"
    ]

    exon_rows = [
        row for row in gene_features
        if row["Feature_Type"] == "exon"
    ]

    cds_rows = [
        row for row in gene_features
        if row["Feature_Type"] == "CDS"
    ]

    transcript_ids = {
        row["Transcript_ID"]
        for row in gene_transcripts
    }

    exon_transcript_ids = {
        row["Transcript_ID"]
        for row in exon_rows
    }

    cds_transcript_ids = {
        row["Transcript_ID"]
        for row in cds_rows
    }

    transcript_biotypes = sorted(
        {
            row["Transcript_Biotype"]
            for row in gene_transcripts
        }
    )

    output_rows.append(
        {
            "Candidate_Gene": gene,
            "Transcript_Count": len(gene_transcripts),
            "Canonical_Transcript_Count": len(
                canonical_transcripts
            ),
            "Canonical_Transcript_ID": (
                canonical_transcripts[0]["Transcript_ID"]
                if canonical_transcripts
                else ""
            ),
            "Canonical_Transcript_Name": (
                canonical_transcripts[0]["Transcript_Name"]
                if canonical_transcripts
                else ""
            ),
            "Transcript_Biotypes": ";".join(
                transcript_biotypes
            ),
            "Exon_Record_Count": len(exon_rows),
            "CDS_Record_Count": len(cds_rows),
            "Transcripts_With_Exon_Records": len(
                transcript_ids & exon_transcript_ids
            ),
            "Transcripts_With_CDS_Records": len(
                transcript_ids & cds_transcript_ids
            ),
            "Reference_Genome": (
                gene_transcripts[0]["Reference_Genome"]
                if gene_transcripts
                else ""
            ),
            "Ensembl_Release": (
                gene_transcripts[0]["Ensembl_Release"]
                if gene_transcripts
                else ""
            ),
        }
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
        "Check": "All genes have transcript records",
        "Status": (
            "PASS"
            if all(
                int(row["Transcript_Count"]) > 0
                for row in output_rows
            )
            else "FAIL"
        ),
        "Details": "Every candidate gene has transcript records",
    }
)

qc_rows.append(
    {
        "Check": "Exactly one canonical transcript per gene",
        "Status": (
            "PASS"
            if all(
                int(row["Canonical_Transcript_Count"]) == 1
                for row in output_rows
            )
            else "FAIL"
        ),
        "Details": "Each candidate gene has exactly one canonical transcript",
    }
)

qc_rows.append(
    {
        "Check": "All transcripts have exon records",
        "Status": (
            "PASS"
            if all(
                int(row["Transcripts_With_Exon_Records"])
                == int(row["Transcript_Count"])
                for row in output_rows
            )
            else "FAIL"
        ),
        "Details": "Every transcript is represented in exon records",
    }
)

qc_rows.append(
    {
        "Check": "All protein-coding transcripts have CDS records",
        "Status": (
            "PASS"
            if all(
                int(row["Transcripts_With_CDS_Records"])
                == int(row["Transcript_Count"])
                for row in output_rows
            )
            else "FAIL"
        ),
        "Details": (
            "Every transcript has corresponding CDS records "
            "in the existing annotation"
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
        "Details": "Transcript records use ARS-UCD2.0",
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
        "Details": "Transcript records use Ensembl Release 116",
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
            "Transcript and exon architecture passed all QC checks"
            if overall_status
            else "One or more transcript/exon QC checks failed"
        ),
    }
)

with QC_FILE.open("w", newline="", encoding="utf-8") as f:
    writer = csv.DictWriter(
        f,
        fieldnames=["Check", "Status", "Details"]
    )
    writer.writeheader()
    writer.writerows(qc_rows)


print("Transcript and exon architecture analysis complete.")
print(f"Output: {OUTPUT_FILE}")
print(f"QC:     {QC_FILE}")
print(f"Genes:  {len(output_rows)}")
print(
    "Overall status:",
    "PASS" if overall_status else "FAIL",
)
