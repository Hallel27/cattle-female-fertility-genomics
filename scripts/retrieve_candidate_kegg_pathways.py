#!/usr/bin/env python3

import csv
import json
import time
import urllib.request
from pathlib import Path

BASE = Path(".")

IDENTITY_FILE = (
    BASE / "01_gene_identity" /
    "verified_candidate_gene_identity.csv"
)

ANNOTATION_FILE = (
    BASE / "02_gene_annotations" /
    "candidate_gene_annotations.csv"
)

OUTPUT_DIR = (
    BASE / "12_candidate_gene_characterization" /
    "pathway_characterization"
)

RAW_DIR = OUTPUT_DIR / "raw"

QC_DIR = (
    BASE / "10_quality_control" /
    "pathway_characterization"
)

OUTPUT_DIR.mkdir(parents=True, exist_ok=True)
RAW_DIR.mkdir(parents=True, exist_ok=True)
QC_DIR.mkdir(parents=True, exist_ok=True)


def kegg_request(url):
    request = urllib.request.Request(
        url,
        headers={
            "User-Agent": "MSc-Bioinformatics-KEGG-Analysis/1.0"
        }
    )

    with urllib.request.urlopen(
        request,
        timeout=30
    ) as response:

        return response.read().decode("utf-8")


def read_csv(path):
    with open(
        path,
        newline="",
        encoding="utf-8"
    ) as handle:

        return list(csv.DictReader(handle))


identity_rows = read_csv(IDENTITY_FILE)
annotation_rows = read_csv(ANNOTATION_FILE)

identity = {
    row["Candidate_Gene"]: row
    for row in identity_rows
}

annotation = {
    row["Candidate_Gene"]: row
    for row in annotation_rows
}

candidate_genes = sorted(
    set(identity) & set(annotation)
)

if len(candidate_genes) != 7:
    raise RuntimeError(
        f"Expected 7 candidate genes, "
        f"found {len(candidate_genes)}"
    )


print("===== KEGG PATHWAY CHARACTERIZATION =====")
print(f"Candidate genes: {len(candidate_genes)}")
# ============================================================
# 1. NCBI Gene ID -> KEGG Bos taurus Gene ID
# ============================================================

kegg_mapping = {}
raw_conversion = {}

for gene in candidate_genes:

    ncbi_id = identity[gene]["NCBI_Gene_ID"]

    url = (
        "https://rest.kegg.jp/conv/"
        f"bta/ncbi-geneid:{ncbi_id}"
    )

    response = kegg_request(url)

    raw_conversion[gene] = {
        "url": url,
        "response": response
    }

    ids = []

    for line in response.splitlines():

        fields = line.split("\t")

        if len(fields) >= 2:
            ids.append(fields[1].strip())

    kegg_mapping[gene] = ids

    print(
        f"{gene}: "
        f"NCBI {ncbi_id} -> "
        f"{ids if ids else 'NO KEGG MAPPING'}"
    )

    time.sleep(0.5)


with open(
    RAW_DIR / "kegg_ncbi_to_bta_conversion.json",
    "w",
    encoding="utf-8"
) as handle:

    json.dump(
        raw_conversion,
        handle,
        indent=2
    )
# ============================================================
# 2. KEGG Gene -> Pathway Associations
# ============================================================

pathway_links = []
raw_pathway_links = {}

for gene in candidate_genes:

    raw_pathway_links[gene] = []

    for kegg_gene_id in kegg_mapping[gene]:

        url = (
            "https://rest.kegg.jp/link/pathway/"
            f"{kegg_gene_id}"
        )

        response = kegg_request(url)

        raw_pathway_links[gene].append({
            "kegg_gene_id": kegg_gene_id,
            "url": url,
            "response": response
        })

        for line in response.splitlines():

            fields = line.split("\t")

            if len(fields) >= 2:

                pathway_links.append({
                    "Candidate_Gene": gene,
                    "NCBI_Gene_ID":
                        identity[gene]["NCBI_Gene_ID"],
                    "KEGG_Gene_ID":
                        kegg_gene_id,
                    "KEGG_Pathway_ID":
                        fields[1].strip()
                })

        time.sleep(0.5)


with open(
    RAW_DIR / "kegg_gene_pathway_links.json",
    "w",
    encoding="utf-8"
) as handle:

    json.dump(
        raw_pathway_links,
        handle,
        indent=2
    )


print()
print("===== KEGG PATHWAY LINKS =====")

for gene in candidate_genes:

    count = sum(
        1
        for record in pathway_links
        if record["Candidate_Gene"] == gene
    )

    print(
        f"{gene}: {count} pathway association(s)"
    )
# ============================================================
# 3. Retrieve KEGG Pathway Metadata
# ============================================================

unique_pathways = sorted({
    record["KEGG_Pathway_ID"]
    for record in pathway_links
})

pathway_metadata = {}
raw_pathway_metadata = {}

for pathway_id in unique_pathways:

    url = (
        "https://rest.kegg.jp/get/"
        f"{pathway_id}"
    )

    response = kegg_request(url)

    raw_pathway_metadata[pathway_id] = {
        "url": url,
        "response": response
    }

    name = ""
    description = ""
    pathway_class = ""
    current_field = ""

    for line in response.splitlines():

        key = line[:12].strip()
        value = line[12:].strip()

        if key:
            current_field = key

        if current_field == "NAME":
            name += (" " if name else "") + value

        elif current_field == "DESCRIPTION":
            description += (
                (" " if description else "") + value
            )

        elif current_field == "CLASS":
            pathway_class += (
                (" " if pathway_class else "") + value
            )

    pathway_metadata[pathway_id] = {
        "NAME": name,
        "DESCRIPTION": description,
        "CLASS": pathway_class
    }

    time.sleep(0.5)


with open(
    RAW_DIR / "kegg_pathway_metadata.json",
    "w",
    encoding="utf-8"
) as handle:

    json.dump(
        raw_pathway_metadata,
        handle,
        indent=2
    )


# ============================================================
# 4. Create Final Standardized Dataset
# ============================================================

final_records = []

for record in pathway_links:

    gene = record["Candidate_Gene"]
    pathway_id = record["KEGG_Pathway_ID"]

    metadata = pathway_metadata[pathway_id]

    final_records.append({

        "Candidate_Gene":
            gene,

        "Ensembl_Gene_ID":
            annotation[gene]["Ensembl_Gene_ID"],

        "NCBI_Gene_ID":
            record["NCBI_Gene_ID"],

        "KEGG_Gene_ID":
            record["KEGG_Gene_ID"],

        "KEGG_Pathway_ID":
            pathway_id,

        "KEGG_Pathway_Name":
            metadata["NAME"],

        "KEGG_Pathway_Description":
            metadata["DESCRIPTION"],

        "KEGG_Pathway_Class":
            metadata["CLASS"],

        "Reference_Genome":
            annotation[gene]["Reference_Genome"],

        "Ensembl_Release":
            annotation[gene]["Ensembl_Release"],

        "Source":
            "KEGG REST API"
    })


final_records.sort(
    key=lambda x: (
        x["Candidate_Gene"],
        x["KEGG_Pathway_ID"]
    )
)


output_file = (
    OUTPUT_DIR /
    "candidate_gene_kegg_pathways.csv"
)

fieldnames = [
    "Candidate_Gene",
    "Ensembl_Gene_ID",
    "NCBI_Gene_ID",
    "KEGG_Gene_ID",
    "KEGG_Pathway_ID",
    "KEGG_Pathway_Name",
    "KEGG_Pathway_Description",
    "KEGG_Pathway_Class",
    "Reference_Genome",
    "Ensembl_Release",
    "Source"
]

with open(
    output_file,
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
# 5. Quality Control
# ============================================================

mapped_genes = {
    gene
    for gene in candidate_genes
    if kegg_mapping[gene]
}

genes_without_mapping = [
    gene
    for gene in candidate_genes
    if not kegg_mapping[gene]
]

missing_names = sum(
    1
    for record in final_records
    if not record["KEGG_Pathway_Name"]
)

missing_descriptions = sum(
    1
    for record in final_records
    if not record["KEGG_Pathway_Description"]
)

reference_genomes = sorted({
    record["Reference_Genome"]
    for record in final_records
})


qc_records = [

    {
        "QC_Check": "Candidate gene count",
        "Expected": 7,
        "Observed": len(candidate_genes),
        "Status":
            "PASS"
            if len(candidate_genes) == 7
            else "FAIL"
    },

    {
        "QC_Check": "KEGG mapped genes",
        "Expected": 7,
        "Observed": len(mapped_genes),
        "Status":
            "PASS"
            if len(mapped_genes) == 7
            else "REVIEW"
    },

    {
        "QC_Check": "Genes without KEGG mapping",
        "Expected": 0,
        "Observed": len(genes_without_mapping),
        "Status":
            "PASS"
            if len(genes_without_mapping) == 0
            else "REVIEW"
    },

    {
        "QC_Check": "Unique KEGG pathways",
        "Expected": len(unique_pathways),
        "Observed": len(unique_pathways),
        "Status": "PASS"
    },

    {
        "QC_Check": "KEGG pathway records",
        "Expected": len(pathway_links),
        "Observed": len(final_records),
        "Status":
            "PASS"
            if len(pathway_links) == len(final_records)
            else "FAIL"
    },

    {
        "QC_Check": "Missing pathway names",
        "Expected": 0,
        "Observed": missing_names,
        "Status":
            "PASS"
            if missing_names == 0
            else "REVIEW"
    },

    {
        "QC_Check": "Missing pathway descriptions",
        "Expected": 0,
        "Observed": missing_descriptions,
        "Status":
            "PASS"
            if missing_descriptions == 0
            else "REVIEW"
    },

    {
        "QC_Check": "Reference genome",
        "Expected": "ARS-UCD2.0",
        "Observed": reference_genomes,
        "Status":
            "PASS"
            if reference_genomes == ["ARS-UCD2.0"]
            else "FAIL"
    }
]


qc_file = (
    QC_DIR /
    "candidate_gene_kegg_pathway_qc.csv"
)

with open(
    qc_file,
    "w",
    newline="",
    encoding="utf-8"
) as handle:

    writer = csv.DictWriter(
        handle,
        fieldnames=[
            "QC_Check",
            "Expected",
            "Observed",
            "Status"
        ]
    )

    writer.writeheader()
    writer.writerows(qc_records)


# ============================================================
# Final Summary
# ============================================================

print()
print("===== FINAL KEGG PATHWAY SUMMARY =====")
print(
    f"Candidate genes:       {len(candidate_genes)}"
)
print(
    f"KEGG mapped genes:     {len(mapped_genes)}"
)
print(
    f"Unique pathways:       {len(unique_pathways)}"
)
print(
    f"Pathway associations:  {len(final_records)}"
)

print()
print("Pathway associations by gene:")

for gene in candidate_genes:

    count = sum(
        1
        for record in final_records
        if record["Candidate_Gene"] == gene
    )

    print(
        f"  {gene}: {count}"
    )

print()
print(f"Final dataset: {output_file}")
print(f"QC file:       {qc_file}")
print(f"Raw data:      {RAW_DIR}")

print()
print("KEGG pathway characterization completed.")
