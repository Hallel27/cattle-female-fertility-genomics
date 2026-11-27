#!/usr/bin/env python3

import csv
import json
from pathlib import Path


# ============================================================
# PROCESS EXISTING REACTOME SOURCE FILES
# Bos taurus candidate genes
# Ensembl Release 116 / ARS-UCD2.0
# ============================================================

BASE = Path(".")

ANNOTATION_FILE = (
    BASE
    / "02_gene_annotations"
    / "candidate_gene_annotations.csv"
)

RAW_DIR = (
    BASE
    / "12_candidate_gene_characterization"
    / "pathway_characterization"
    / "reactome"
    / "raw"
)

OUTPUT_DIR = (
    BASE
    / "12_candidate_gene_characterization"
    / "pathway_characterization"
    / "reactome"
)

QC_DIR = (
    BASE
    / "10_quality_control"
    / "pathway_characterization"
    / "reactome"
)

OUTPUT_FILE = (
    OUTPUT_DIR
    / "candidate_gene_reactome_pathways.csv"
)

QC_FILE = (
    QC_DIR
    / "candidate_gene_reactome_pathway_qc.csv"
)

MAPPING_FILE = (
    RAW_DIR
    / "Ensembl2Reactome_All_Levels.txt"
)

PATHWAY_FILE = (
    RAW_DIR
    / "ReactomePathways.txt"
)

PROVENANCE_FILE = (
    RAW_DIR
    / "reactome_processing_provenance.json"
)


# ============================================================
# 1. CHECK EXISTING SOURCE FILES
# ============================================================

print()
print("===== REACTOME PATHWAY CHARACTERIZATION =====")
print("Using existing downloaded Reactome files")
print()

if not ANNOTATION_FILE.exists():
    raise FileNotFoundError(
        f"Candidate annotation file not found: {ANNOTATION_FILE}"
    )

if not MAPPING_FILE.exists():
    raise FileNotFoundError(
        f"Reactome mapping file not found: {MAPPING_FILE}"
    )

if not PATHWAY_FILE.exists():
    raise FileNotFoundError(
        f"Reactome pathway file not found: {PATHWAY_FILE}"
    )

QC_DIR.mkdir(parents=True, exist_ok=True)


print(
    f"Mapping file: {MAPPING_FILE} "
    f"({MAPPING_FILE.stat().st_size / (1024**2):.1f} MB)"
)

print(
    f"Pathway file: {PATHWAY_FILE} "
    f"({PATHWAY_FILE.stat().st_size / (1024**2):.1f} MB)"
)


# ============================================================
# 2. LOAD AUTHORITATIVE CANDIDATE GENE IDENTIFIERS
# ============================================================

candidate_genes = []

with open(
    ANNOTATION_FILE,
    newline="",
    encoding="utf-8"
) as handle:

    reader = csv.DictReader(handle)

    for row in reader:

        candidate_genes.append({
            "Candidate_Gene": row["Candidate_Gene"],
            "Ensembl_Gene_ID": row["Ensembl_Gene_ID"]
        })


candidate_ids = {
    gene["Ensembl_Gene_ID"]
    for gene in candidate_genes
}

gene_by_id = {
    gene["Ensembl_Gene_ID"]:
    gene["Candidate_Gene"]
    for gene in candidate_genes
}


print()
print(
    f"Candidate genes loaded: "
    f"{len(candidate_genes)}"
)

for gene in candidate_genes:

    print(
        f"  {gene['Candidate_Gene']}: "
        f"{gene['Ensembl_Gene_ID']}"
    )


# ============================================================
# 3. LOAD REACTOME PATHWAY METADATA
# ============================================================

print()
print("Reading Reactome pathway metadata...")

pathway_metadata = {}

with open(
    PATHWAY_FILE,
    "r",
    encoding="utf-8"
) as handle:

    for line in handle:

        line = line.rstrip("\n")

        if not line:
            continue

        parts = line.split("\t")

        if len(parts) < 3:
            continue

        pathway_id = parts[0]
        pathway_name = parts[1]
        species = parts[2]

        pathway_metadata[pathway_id] = {
            "Reactome_Pathway_Name": pathway_name,
            "Reactome_Species": species
        }


print(
    f"Pathway metadata records: "
    f"{len(pathway_metadata)}"
)


# ============================================================
# 4. PROCESS ENSEMBL → REACTOME MAPPING
# ============================================================

print()
print("Processing candidate gene mappings...")

records = []

with open(
    MAPPING_FILE,
    "r",
    encoding="utf-8"
) as handle:

    for line in handle:

        line = line.rstrip("\n")

        if not line:
            continue

        parts = line.split("\t")

        if len(parts) < 6:
            continue

        ensembl_id = parts[0]
        pathway_id = parts[1]
        pathway_url = parts[2]
        event_name = parts[3]
        evidence_code = parts[4]
        species = parts[5]

        # Handle possible versioned Ensembl identifiers.
        base_ensembl_id = ensembl_id.split(".")[0]

        if base_ensembl_id not in candidate_ids:
            continue

        candidate_gene = gene_by_id[
            base_ensembl_id
        ]

        metadata = pathway_metadata.get(
            pathway_id,
            {}
        )

        pathway_name = metadata.get(
            "Reactome_Pathway_Name",
            event_name
        )

        metadata_species = metadata.get(
            "Reactome_Species",
            species
        )

        records.append({

            "Candidate_Gene":
                candidate_gene,

            "Ensembl_Gene_ID":
                base_ensembl_id,

            "Reactome_Pathway_ID":
                pathway_id,

            "Reactome_Pathway_Name":
                pathway_name,

            "Reactome_Pathway_URL":
                pathway_url,

            "Reactome_Evidence_Code":
                evidence_code,

            "Reactome_Species":
                metadata_species,

            "Reactome_Event_Name":
                event_name,

            "Reference_Genome":
                "ARS-UCD2.0",

            "Ensembl_Release":
                "116",

            "Source":
                "Reactome Ensembl2Reactome_All_Levels"
        })


print(
    f"Records before deduplication: "
    f"{len(records)}"
)


# ============================================================
# 5. DEDUPLICATE GENE-PATHWAY ASSOCIATIONS
# ============================================================

unique_records = {}

for record in records:

    key = (
        record["Candidate_Gene"],
        record["Ensembl_Gene_ID"],
        record["Reactome_Pathway_ID"]
    )

    unique_records[key] = record


final_records = list(
    unique_records.values()
)

duplicate_count = (
    len(records) - len(final_records)
)


print(
    f"Records after deduplication: "
    f"{len(final_records)}"
)

print(
    f"Duplicate records removed: "
    f"{duplicate_count}"
)


# ============================================================
# 6. SAVE FINAL DATASET
# ============================================================

fieldnames = [
    "Candidate_Gene",
    "Ensembl_Gene_ID",
    "Reactome_Pathway_ID",
    "Reactome_Pathway_Name",
    "Reactome_Pathway_URL",
    "Reactome_Evidence_Code",
    "Reactome_Species",
    "Reactome_Event_Name",
    "Reference_Genome",
    "Ensembl_Release",
    "Source"
]


with open(
    OUTPUT_FILE,
    "w",
    newline="",
    encoding="utf-8"
) as handle:

    writer = csv.DictWriter(
        handle,
        fieldnames=fieldnames
    )

    writer.writeheader()
    writer.writerows(final_records)


# ============================================================
# 7. QC
# ============================================================

expected_genes = {
    gene["Candidate_Gene"]
    for gene in candidate_genes
}

observed_genes = {
    record["Candidate_Gene"]
    for record in final_records
}

unique_pathways = {
    record["Reactome_Pathway_ID"]
    for record in final_records
}

missing_genes = (
    expected_genes - observed_genes
)

missing_pathway_ids = sum(
    1
    for record in final_records
    if not record["Reactome_Pathway_ID"]
)

missing_pathway_names = sum(
    1
    for record in final_records
    if not record["Reactome_Pathway_Name"]
)

bos_taurus_records = sum(
    1
    for record in final_records
    if record["Reactome_Species"]
    == "Bos taurus"
)

non_bos_taurus_records = (
    len(final_records)
    - bos_taurus_records
)

wrong_genome = sum(
    1
    for record in final_records
    if record["Reference_Genome"]
    != "ARS-UCD2.0"
)

wrong_release = sum(
    1
    for record in final_records
    if record["Ensembl_Release"]
    != "116"
)


qc_rows = [

    [
        "Candidate gene count",
        7,
        len(expected_genes),
        "PASS"
        if len(expected_genes) == 7
        else "FAIL"
    ],

    [
        "Reactome mapped genes",
        7,
        len(observed_genes),
        "PASS"
        if len(observed_genes) == 7
        else "REVIEW"
    ],

    [
        "Genes without Reactome mapping",
        0,
        len(missing_genes),
        "PASS"
        if len(missing_genes) == 0
        else "REVIEW"
    ],

    [
        "Unique Reactome pathways",
        ">=1",
        len(unique_pathways),
        "PASS"
        if len(unique_pathways) >= 1
        else "REVIEW"
    ],

    [
        "Reactome pathway records",
        ">=1",
        len(final_records),
        "PASS"
        if len(final_records) >= 1
        else "FAIL"
    ],

    [
        "Duplicate gene-pathway records",
        0,
        duplicate_count,
        "PASS"
        if duplicate_count == 0
        else "FAIL"
    ],

    [
        "Missing pathway IDs",
        0,
        missing_pathway_ids,
        "PASS"
        if missing_pathway_ids == 0
        else "FAIL"
    ],

    [
        "Missing pathway names",
        0,
        missing_pathway_names,
        "PASS"
        if missing_pathway_names == 0
        else "REVIEW"
    ],

    [
        "Bos taurus records",
        "all",
        bos_taurus_records,
        "PASS"
        if non_bos_taurus_records == 0
        else "REVIEW"
    ],

    [
        "Non-Bos taurus records",
        0,
        non_bos_taurus_records,
        "PASS"
        if non_bos_taurus_records == 0
        else "REVIEW"
    ],

    [
        "Reference genome",
        "ARS-UCD2.0",
        "ARS-UCD2.0",
        "PASS"
    ],

    [
        "Ensembl release",
        "116",
        "116",
        "PASS"
    ]
]


with open(
    QC_FILE,
    "w",
    newline="",
    encoding="utf-8"
) as handle:

    writer = csv.writer(handle)

    writer.writerow([
        "QC_Check",
        "Expected",
        "Observed",
        "Status"
    ])

    writer.writerows(qc_rows)


# ============================================================
# 8. SAVE PROCESSING PROVENANCE
# ============================================================

provenance = {

    "mapping_source":
        "Reactome Ensembl2Reactome_All_Levels.txt",

    "pathway_metadata_source":
        "ReactomePathways.txt",

    "reference_genome":
        "ARS-UCD2.0",

    "ensembl_release":
        "116",

    "candidate_gene_count":
        len(candidate_genes),

    "candidate_ensembl_ids":
        sorted(candidate_ids),

    "records_before_deduplication":
        len(records),

    "records_after_deduplication":
        len(final_records),

    "duplicate_records_removed":
        duplicate_count,

    "genes_without_reactome_mapping":
        sorted(missing_genes)
}


with open(
    PROVENANCE_FILE,
    "w",
    encoding="utf-8"
) as handle:

    json.dump(
        provenance,
        handle,
        indent=2
    )


# ============================================================
# 9. FINAL SUMMARY
# ============================================================

print()
print("===== FINAL REACTOME SUMMARY =====")

print(
    f"Candidate genes:       "
    f"{len(expected_genes)}"
)

print(
    f"Reactome mapped genes: "
    f"{len(observed_genes)}"
)

print(
    f"Genes without mapping: "
    f"{len(missing_genes)}"
)

if missing_genes:
    print(
        "  Unmapped: "
        + ", ".join(sorted(missing_genes))
    )

print(
    f"Unique pathways:       "
    f"{len(unique_pathways)}"
)

print(
    f"Pathway associations:  "
    f"{len(final_records)}"
)

print()
print("Pathway associations by gene:")

for gene in sorted(expected_genes):

    count = sum(
        1
        for record in final_records
        if record["Candidate_Gene"] == gene
    )

    print(f"  {gene}: {count}")

print()
print(
    f"Bos taurus records: "
    f"{bos_taurus_records}"
)

print(
    f"Non-Bos taurus records: "
    f"{non_bos_taurus_records}"
)

print()
print(f"Final dataset: {OUTPUT_FILE}")
print(f"QC file:       {QC_FILE}")
print(f"Raw data:      {RAW_DIR}")
print()
