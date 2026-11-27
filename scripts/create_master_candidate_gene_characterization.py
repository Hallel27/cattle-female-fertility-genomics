#!/usr/bin/env python3

import csv
from pathlib import Path

BASE = Path(__file__).resolve().parent.parent

# -------------------------------------------------------------------
# Input files
# -------------------------------------------------------------------

identity_file = (
    BASE / "01_gene_identity" /
    "candidate_gene_identifier_reconciliation.csv"
)

annotation_file = (
    BASE / "02_gene_annotations" /
    "candidate_gene_annotations.csv"
)

transcript_file = (
    BASE / "04_gene_structure" /
    "candidate_transcripts.csv"
)

exon_cds_file = (
    BASE / "04_gene_structure" /
    "candidate_exons_cds.csv"
)

protein_file = (
    BASE / "05_proteins" /
    "candidate_proteins.csv"
)

region_file = (
    BASE / "07_genomic_regions" /
    "candidate_gene_genomic_regions.csv"
)

# -------------------------------------------------------------------
# Output files
# -------------------------------------------------------------------

output_dir = BASE / "12_candidate_gene_characterization"
output_dir.mkdir(parents=True, exist_ok=True)

output_file = (
    output_dir /
    "master_candidate_gene_characterization.csv"
)

qc_file = (
    BASE / "10_quality_control" /
    "master_candidate_gene_characterization_qc.csv"
)

# -------------------------------------------------------------------
# Fixed candidate gene list
# -------------------------------------------------------------------

genes = [
    "GDF9",
    "BMP15",
    "FSHR",
    "LHCGR",
    "AMH",
    "ESR1",
    "IGF1",
]

# -------------------------------------------------------------------
# Helper functions
# -------------------------------------------------------------------

def read_csv(path):
    with path.open("r", newline="", encoding="utf-8") as f:
        return list(csv.DictReader(f))


def group_by_gene(rows):
    grouped = {}
    for row in rows:
        gene = row["Candidate_Gene"]
        grouped.setdefault(gene, []).append(row)
    return grouped


def unique_values(rows, column):
    values = {
        row[column]
        for row in rows
        if row.get(column, "") != ""
    }
    return sorted(values)


# -------------------------------------------------------------------
# Read existing Phase 4 outputs
# -------------------------------------------------------------------

identity_rows = read_csv(identity_file)
annotation_rows = read_csv(annotation_file)
transcript_rows = read_csv(transcript_file)
exon_cds_rows = read_csv(exon_cds_file)
protein_rows = read_csv(protein_file)
region_rows = read_csv(region_file)

identity = {r["Candidate_Gene"]: r for r in identity_rows}
annotation = {r["Candidate_Gene"]: r for r in annotation_rows}
region = {r["Candidate_Gene"]: r for r in region_rows}

transcripts = group_by_gene(transcript_rows)
exons_cds = group_by_gene(exon_cds_rows)
proteins = group_by_gene(protein_rows)

# -------------------------------------------------------------------
# Build master characterization table
# -------------------------------------------------------------------

master_rows = []

for gene in genes:

    ann = annotation.get(gene, {})
    ident = identity.get(gene, {})
    reg = region.get(gene, {})

    gene_transcripts = transcripts.get(gene, [])
    gene_exons_cds = exons_cds.get(gene, [])
    gene_proteins = proteins.get(gene, [])

    canonical_transcripts = [
        r for r in gene_transcripts
        if r.get("Canonical") == "Yes"
    ]

    canonical_proteins = [
        r for r in gene_proteins
        if r.get("Canonical") == "Yes"
    ]

    exon_rows = [
        r for r in gene_exons_cds
        if r.get("Feature_Type") == "exon"
    ]

    cds_rows = [
        r for r in gene_exons_cds
        if r.get("Feature_Type") == "CDS"
    ]

    master_rows.append(
        {
            "Candidate_Gene": gene,

            # Identity
            "Official_Symbol": ident.get("Official_Symbol", ""),
            "Official_Full_Name": ident.get("Official_Full_Name", ""),
            "NCBI_Gene_ID": ident.get("NCBI_Gene_ID", ""),
            "Release116_Ensembl_Gene_ID": ann.get(
                "Ensembl_Gene_ID", ""
            ),

            # Genomic annotation
            "Chromosome": ann.get("Chromosome", ""),
            "Gene_Start": ann.get("Start", ""),
            "Gene_End": ann.get("End", ""),
            "Gene_Length_bp": (
                int(ann["End"]) - int(ann["Start"]) + 1
                if ann.get("Start") and ann.get("End")
                else ""
            ),
            "Strand": ann.get("Strand", ""),
            "Gene_Biotype": ann.get("Gene_Biotype", ""),
            "Gene_Source": ann.get("Gene_Source", ""),

            # Transcript characterization
            "Transcript_Count": len(gene_transcripts),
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
            "Exon_Count": len(exon_rows),
            "CDS_Count": len(cds_rows),

            # Protein characterization
            "Protein_Record_Count": len(gene_proteins),
            "Canonical_Protein_ID": (
                canonical_proteins[0]["Protein_ID"]
                if canonical_proteins
                else ""
            ),
            "Canonical_Protein_Length_aa": (
                canonical_proteins[0]["Protein_Length_aa"]
                if canonical_proteins
                else ""
            ),

            # Genomic region
            "Region_Start": reg.get("Region_Start", ""),
            "Region_End": reg.get("Region_End", ""),
            "Region_Length_bp": reg.get("Region_Length_bp", ""),
            "Flanking_Window_bp": reg.get("Flanking_Window_bp", ""),

            # Reference/provenance
            "Reference_Genome": ann.get("Reference_Genome", ""),
            "Assembly_INSDC": ann.get("Assembly_INSDC", ""),
            "Ensembl_Release": ann.get("Ensembl_Release", ""),
        }
    )

# -------------------------------------------------------------------
# Write master table
# -------------------------------------------------------------------

fieldnames = list(master_rows[0].keys())

with output_file.open("w", newline="", encoding="utf-8") as f:
    writer = csv.DictWriter(f, fieldnames=fieldnames)
    writer.writeheader()
    writer.writerows(master_rows)

# -------------------------------------------------------------------
# QC
# -------------------------------------------------------------------

qc_rows = []

qc_rows.append(
    {
        "Check": "Candidate gene count",
        "Status": "PASS" if len(master_rows) == 7 else "FAIL",
        "Details": f"{len(master_rows)}/7 candidate genes represented",
    }
)

qc_rows.append(
    {
        "Check": "Candidate gene uniqueness",
        "Status": (
            "PASS"
            if len({r["Candidate_Gene"] for r in master_rows}) == 7
            else "FAIL"
        ),
        "Details": "Candidate_Gene values are unique",
    }
)

qc_rows.append(
    {
        "Check": "Release 116 Ensembl IDs present",
        "Status": (
            "PASS"
            if all(r["Release116_Ensembl_Gene_ID"] for r in master_rows)
            else "FAIL"
        ),
        "Details": "All seven genes have authoritative Release 116 IDs",
    }
)

qc_rows.append(
    {
        "Check": "Chromosome coordinates present",
        "Status": (
            "PASS"
            if all(r["Chromosome"] for r in master_rows)
            else "FAIL"
        ),
        "Details": "All seven genes have chromosome assignments",
    }
)

qc_rows.append(
    {
        "Check": "Gene coordinates present",
        "Status": (
            "PASS"
            if all(
                r["Gene_Start"] and r["Gene_End"]
                for r in master_rows
            )
            else "FAIL"
        ),
        "Details": "All seven genes have start and end coordinates",
    }
)

qc_rows.append(
    {
        "Check": "Gene length consistency",
        "Status": (
            "PASS"
            if all(
                int(r["Gene_Length_bp"])
                == int(r["Gene_End"]) - int(r["Gene_Start"]) + 1
                for r in master_rows
            )
            else "FAIL"
        ),
        "Details": "Gene lengths equal End - Start + 1",
    }
)

qc_rows.append(
    {
        "Check": "Transcript information present",
        "Status": (
            "PASS"
            if all(int(r["Transcript_Count"]) > 0 for r in master_rows)
            else "FAIL"
        ),
        "Details": "Every candidate gene has transcript records",
    }
)

qc_rows.append(
    {
        "Check": "Canonical transcript present",
        "Status": (
            "PASS"
            if all(r["Canonical_Transcript_ID"] for r in master_rows)
            else "FAIL"
        ),
        "Details": "Every candidate gene has a canonical transcript",
    }
)

qc_rows.append(
    {
        "Check": "Protein information present",
        "Status": (
            "PASS"
            if all(r["Canonical_Protein_ID"] for r in master_rows)
            else "FAIL"
        ),
        "Details": "Every candidate gene has a canonical protein",
    }
)

qc_rows.append(
    {
        "Check": "Genomic region information present",
        "Status": (
            "PASS"
            if all(
                r["Region_Start"] and r["Region_End"]
                for r in master_rows
            )
            else "FAIL"
        ),
        "Details": "All seven genes have ±10 kb genomic regions",
    }
)

qc_rows.append(
    {
        "Check": "Reference genome consistency",
        "Status": (
            "PASS"
            if all(
                r["Reference_Genome"] == "ARS-UCD2.0"
                for r in master_rows
            )
            else "FAIL"
        ),
        "Details": "All records use ARS-UCD2.0",
    }
)

qc_rows.append(
    {
        "Check": "Ensembl release consistency",
        "Status": (
            "PASS"
            if all(
                r["Ensembl_Release"] == "116"
                for r in master_rows
            )
            else "FAIL"
        ),
        "Details": "All records use Ensembl Release 116",
    }
)

overall_pass = all(row["Status"] == "PASS" for row in qc_rows)

qc_rows.append(
    {
        "Check": "OVERALL STATUS",
        "Status": "PASS" if overall_pass else "FAIL",
        "Details": (
            "Master candidate gene characterization table passed all QC checks"
            if overall_pass
            else "One or more QC checks failed"
        ),
    }
)

with qc_file.open("w", newline="", encoding="utf-8") as f:
    writer = csv.DictWriter(
        f,
        fieldnames=["Check", "Status", "Details"]
    )
    writer.writeheader()
    writer.writerows(qc_rows)

print("Master candidate gene characterization complete.")
print(f"Output: {output_file}")
print(f"QC:     {qc_file}")
print(f"Genes:  {len(master_rows)}")
print(f"Overall status: {'PASS' if overall_pass else 'FAIL'}")
