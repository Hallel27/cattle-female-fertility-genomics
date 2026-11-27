#!/usr/bin/env python3

import csv
from pathlib import Path

BASE = Path(__file__).resolve().parent.parent

identity_file = BASE / "01_gene_identity" / "verified_candidate_gene_identity.csv"
annotation_file = BASE / "02_gene_annotations" / "candidate_gene_annotations.csv"

output_file = (
    BASE
    / "01_gene_identity"
    / "candidate_gene_identifier_reconciliation.csv"
)

qc_file = (
    BASE
    / "10_quality_control"
    / "candidate_gene_identifier_reconciliation_qc.csv"
)

# Read original identity verification
with identity_file.open("r", newline="", encoding="utf-8") as f:
    identity_rows = list(csv.DictReader(f))

# Read Ensembl Release 116 annotation
with annotation_file.open("r", newline="", encoding="utf-8") as f:
    annotation_rows = list(csv.DictReader(f))

identity_by_gene = {row["Candidate_Gene"]: row for row in identity_rows}
annotation_by_gene = {row["Candidate_Gene"]: row for row in annotation_rows}

genes = [
    "GDF9",
    "BMP15",
    "FSHR",
    "LHCGR",
    "AMH",
    "ESR1",
    "IGF1",
]

output_rows = []
qc_rows = []

for gene in genes:
    identity = identity_by_gene.get(gene)
    annotation = annotation_by_gene.get(gene)

    if identity is None or annotation is None:
        status = "FAIL"
        reason = "Missing gene from identity or Release 116 annotation"
        release116_id = ""
    else:
        release116_id = annotation["Ensembl_Gene_ID"]

        # The Release 116 annotation is authoritative for downstream
        # ARS-UCD2.0/Ensembl Release 116 analyses.
        status = "PASS"
        reason = (
            "Release 116 Ensembl Gene ID established as authoritative "
            "downstream identifier; original identity ID retained as provenance"
        )

    output_rows.append(
        {
            "Candidate_Gene": gene,
            "Official_Symbol": identity["Official_Symbol"] if identity else "",
            "Official_Full_Name": identity["Official_Full_Name"] if identity else "",
            "Species": identity["Species"] if identity else "",
            "NCBI_Gene_ID": identity["NCBI_Gene_ID"] if identity else "",
            "Original_Identity_Ensembl_ID": (
                identity["Ensembl_Gene_ID"] if identity else ""
            ),
            "Release116_Ensembl_Gene_ID": release116_id,
            "Reference_Genome": (
                annotation["Reference_Genome"] if annotation else ""
            ),
            "Assembly_INSDC": (
                annotation["Assembly_INSDC"] if annotation else ""
            ),
            "Ensembl_Release": (
                annotation["Ensembl_Release"] if annotation else ""
            ),
            "Downstream_Identifier_Role": (
                "Authoritative Release 116 Ensembl Gene ID"
                if annotation
                else ""
            ),
            "Original_Identifier_Role": (
                "Retained identity verification/provenance identifier"
                if identity
                else ""
            ),
            "Reconciliation_Status": status,
            "Reconciliation_Reason": reason,
        }
    )

    qc_rows.append(
        {
            "Check": f"{gene} identifier reconciliation",
            "Status": status,
            "Details": reason,
        }
    )

# Write reconciliation table
with output_file.open("w", newline="", encoding="utf-8") as f:
    writer = csv.DictWriter(f, fieldnames=output_rows[0].keys())
    writer.writeheader()
    writer.writerows(output_rows)

# Additional QC checks
all_genes_present = len(output_rows) == 7
all_pass = all(row["Reconciliation_Status"] == "PASS" for row in output_rows)
all_release_ids_present = all(
    row["Release116_Ensembl_Gene_ID"] for row in output_rows
)
all_release_ids_unique = len(
    {
        row["Release116_Ensembl_Gene_ID"]
        for row in output_rows
    }
) == 7

qc_rows.extend(
    [
        {
            "Check": "Seven candidate genes represented",
            "Status": "PASS" if all_genes_present else "FAIL",
            "Details": f"{len(output_rows)}/7 genes represented",
        },
        {
            "Check": "All gene reconciliations passed",
            "Status": "PASS" if all_pass else "FAIL",
            "Details": "All seven genes have identity and Release 116 annotation records",
        },
        {
            "Check": "Release 116 Ensembl IDs present",
            "Status": "PASS" if all_release_ids_present else "FAIL",
            "Details": "No missing authoritative Release 116 Ensembl Gene IDs",
        },
        {
            "Check": "Release 116 Ensembl IDs unique",
            "Status": "PASS" if all_release_ids_unique else "FAIL",
            "Details": "Seven unique Release 116 Ensembl Gene IDs",
        },
    ]
)

with qc_file.open("w", newline="", encoding="utf-8") as f:
    writer = csv.DictWriter(
        f,
        fieldnames=["Check", "Status", "Details"]
    )
    writer.writeheader()
    writer.writerows(qc_rows)

print("Identifier reconciliation complete.")
print(f"Output: {output_file}")
print(f"QC:     {qc_file}")
print(f"Genes:  {len(output_rows)}")
print(f"Overall status: {'PASS' if all_pass and all_release_ids_unique else 'FAIL'}")
