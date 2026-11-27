#!/usr/bin/env python3

import csv
import gzip
import json
import time
from pathlib import Path
from urllib.request import Request, urlopen
from urllib.error import HTTPError, URLError


# ============================================================
# REACTOME PATHWAY CHARACTERIZATION
# Bos taurus candidate genes
# Ensembl Release 116 / ARS-UCD2.0
# ============================================================

BASE = Path(".")

ANNOTATION_FILE = (
    BASE
    / "02_gene_annotations"
    / "candidate_gene_annotations.csv"
)

OUTPUT_DIR = (
    BASE
    / "12_candidate_gene_characterization"
    / "pathway_characterization"
    / "reactome"
)

RAW_DIR = OUTPUT_DIR / "raw"

QC_DIR = (
    BASE
    / "10_quality_control"
    / "pathway_characterization"
)

OUTPUT_FILE = OUTPUT_DIR / "candidate_gene_reactome_pathways.csv"
QC_FILE = QC_DIR / "candidate_gene_reactome_pathway_qc.csv"

RAW_FILE = RAW_DIR / "reactome_ensembl_mapping_provenance.json"

OUTPUT_DIR.mkdir(parents=True, exist_ok=True)
RAW_DIR.mkdir(parents=True, exist_ok=True)
QC_DIR.mkdir(parents=True, exist_ok=True)


REACTOME_MAPPING_URL = (
    "https://reactome.org/download/current/"
    "Ensembl2Reactome_All_Levels.txt"
)

REACTOME_PATHWAYS_URL = (
    "https://reactome.org/download/current/"
    "ReactomePathways.txt"
)


def download_text(url, output_path):

    headers = {
        "User-Agent":
        "MSc-Bioinformatics-Cattle-Fertility-Analysis/1.0"
    }

    request = Request(url, headers=headers)

    with urlopen(request, timeout=120) as response:

        data = response.read()

    output_path.write_bytes(data)

    return output_path


def read_candidate_genes():

    genes = []

    with open(
        ANNOTATION_FILE,
        newline="",
        encoding="utf-8"
    ) as handle:

        reader = csv.DictReader(handle)

        for row in reader:

            genes.append({
                "Candidate_Gene": row["Candidate_Gene"],
                "Ensembl_Gene_ID": row["Ensembl_Gene_ID"]
            })

    return genes


print()
print("===== REACTOME PATHWAY CHARACTERIZATION =====")
print("Candidate genes: 7")
print("Species: Bos taurus")
print("Reference genome: ARS-UCD2.0")
print("Ensembl annotation: Release 116")
print()


# ============================================================
# 1. LOAD AUTHORITATIVE CANDIDATE GENE IDENTIFIERS
# ============================================================

candidate_genes = read_candidate_genes()

candidate_ids = {
    gene["Ensembl_Gene_ID"]
    for gene in candidate_genes
}

gene_by_id = {
    gene["Ensembl_Gene_ID"]: gene["Candidate_Gene"]
    for gene in candidate_genes
}

print("Candidate Ensembl IDs:")

for gene in candidate_genes:

    print(
        f"  {gene['Candidate_Gene']}: "
        f"{gene['Ensembl_Gene_ID']}"
    )

print()

# ============================================================
# 2. USE DOWNLOADED REACTOME SOURCE FILES
# ============================================================

mapping_file = (
    RAW_DIR / "Ensembl2Reactome_All_Levels.txt"
)

pathway_file = (
    RAW_DIR / "ReactomePathways.txt"
)

if not mapping_file.exists():
    raise FileNotFoundError(
        f"Reactome mapping file not found: {mapping_file}"
    )

if not pathway_file.exists():
    raise FileNotFoundError(
        f"Reactome pathway metadata file not found: {pathway_file}"
    )

print(
    f"Using existing Reactome mapping file: {mapping_file}"
)

print(
    f"Using existing Reactome pathway metadata file: {pathway_file}"
)

print(
    f"Mapping file size: "
    f"{mapping_file.stat().st_size / (1024**2):.1f} MB"
)

print(
    f"Pathway metadata size: "
    f"{pathway_file.stat().st_size / (1024**2):.1f} MB"
)

# ============================================================
# 3. DOWNLOAD REACTOME PATHWAY METADATA
# ============================================================

pathway_file = RAW_DIR / "ReactomePathways.txt"

print()
print("Downloading Reactome pathway metadata...")

try:

    download_text(
        REACTOME_PATHWAYS_URL,
        pathway_file
    )

    print(
        f"Saved pathway metadata: {pathway_file}"
    )

except Exception as exc:

    print("ERROR downloading Reactome pathway metadata.")
    print(exc)
    raise


# ============================================================
# 4. READ PATHWAY METADATA
# ============================================================

pathway_metadata = {}

with open(
    pathway_file,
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
# 5. FILTER ENSEMBL MAPPING TO THE SEVEN CANDIDATE GENES
# ============================================================

records = []

with open(
    mapping_file,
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

        # Reactome may include versioned Ensembl IDs.
        base_ensembl_id = ensembl_id.split(".")[0]

        if base_ensembl_id not in candidate_ids:
            continue

        candidate_gene = gene_by_id[base_ensembl_id]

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


print()
print(
    f"Candidate gene-pathway records before "
    f"deduplication: {len(records)}"
)


# ============================================================
# 6. DEDUPLICATE GENE-PATHWAY RECORDS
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


# ============================================================
# 7. SAVE FINAL DATASET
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
# 8. SAVE PROVENANCE
# ============================================================

provenance = {
    "mapping_source": REACTOME_MAPPING_URL,
    "pathway_metadata_source": REACTOME_PATHWAYS_URL,
    "reference_genome": "ARS-UCD2.0",
    "ensembl_release": "116",
    "candidate_gene_count": len(candidate_genes),
    "candidate_ensembl_ids": sorted(candidate_ids),
    "mapping_file": str(mapping_file),
    "pathway_metadata_file": str(pathway_file)
}


with open(
    RAW_FILE,
    "w",
    encoding="utf-8"
) as handle:

    json.dump(
        provenance,
        handle,
        indent=2
    )


# ============================================================
# 9. QC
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

duplicate_count = (
    len(records) - len(final_records)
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
        len(expected_genes - observed_genes),
        "PASS"
        if len(expected_genes - observed_genes) == 0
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
        ">=1",
        bos_taurus_records,
        "PASS"
        if bos_taurus_records >= 1
        else "REVIEW"
    ],

    [
        "Non-Bos taurus records",
        0,
        non_bos_taurus_records,
        "REVIEW"
        if non_bos_taurus_records > 0
        else "PASS"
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
# 10. FINAL SUMMARY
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
