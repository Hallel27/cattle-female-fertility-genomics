import csv
import gzip
import re
from pathlib import Path

# --------------------------------------------------
# Project paths
# --------------------------------------------------

BASE_DIR = Path(
    "."
)

GTF_FILE = (
    BASE_DIR
    / "02_gene_annotations"
    / "Bos_taurus.ARS-UCD2.0.116.gtf.gz"
)

OUTPUT_FILE = (
    BASE_DIR
    / "02_gene_annotations"
    / "candidate_gene_annotations.csv"
)

# --------------------------------------------------
# Candidate genes
# --------------------------------------------------

CANDIDATE_GENES = {
    "GDF9",
    "BMP15",
    "FSHR",
    "LHCGR",
    "AMH",
    "ESR1",
    "IGF1",
}

# --------------------------------------------------
# GTF attribute parser
# --------------------------------------------------

def parse_attributes(attribute_text):
    attributes = {}

    for match in re.finditer(
        r'(\S+)\s+"([^"]*)"',
        attribute_text
    ):
        key = match.group(1)
        value = match.group(2)
        attributes[key] = value

    return attributes


# --------------------------------------------------
# Extract gene-level records
# --------------------------------------------------

records = []

with gzip.open(GTF_FILE, "rt") as gtf:
    for line in gtf:

        if line.startswith("#"):
            continue

        fields = line.rstrip("\n").split("\t")

        if len(fields) != 9:
            continue

        chromosome = fields[0]
        source = fields[1]
        feature = fields[2]
        start = fields[3]
        end = fields[4]
        score = fields[5]
        strand = fields[6]
        frame = fields[7]
        attribute_text = fields[8]

        # We only want gene-level records
        if feature != "gene":
            continue

        attributes = parse_attributes(attribute_text)

        gene_name = attributes.get("gene_name")

        # Keep only our seven candidate genes
        if gene_name not in CANDIDATE_GENES:
            continue

        records.append({
            "Candidate_Gene": gene_name,
            "Ensembl_Gene_ID": attributes.get("gene_id"),
            "Gene_Version": attributes.get("gene_version"),
            "Chromosome": chromosome,
            "Start": int(start),
            "End": int(end),
            "Strand": strand,
            "Gene_Source": attributes.get("gene_source"),
            "Gene_Biotype": attributes.get("gene_biotype"),
            "Reference_Genome": "ARS-UCD2.0",
            "Assembly_INSDC": "GCA_002263795.4",
            "Ensembl_Release": "116",
            "Annotation_Last_Updated": "2024-09",
        })


# --------------------------------------------------
# Sort in candidate-gene order
# --------------------------------------------------

gene_order = [
    "GDF9",
    "BMP15",
    "FSHR",
    "LHCGR",
    "AMH",
    "ESR1",
    "IGF1",
]

records.sort(
    key=lambda x: gene_order.index(x["Candidate_Gene"])
)

# --------------------------------------------------
# Write output
# --------------------------------------------------

fieldnames = [
    "Candidate_Gene",
    "Ensembl_Gene_ID",
    "Gene_Version",
    "Chromosome",
    "Start",
    "End",
    "Strand",
    "Gene_Source",
    "Gene_Biotype",
    "Reference_Genome",
    "Assembly_INSDC",
    "Ensembl_Release",
    "Annotation_Last_Updated",
]

with open(OUTPUT_FILE, "w", newline="") as output:
    writer = csv.DictWriter(
        output,
        fieldnames=fieldnames
    )

    writer.writeheader()
    writer.writerows(records)

print(f"Records extracted: {len(records)}")
print(f"Output written to: {OUTPUT_FILE}")

if len(records) != 7:
    raise SystemExit(
        "ERROR: Expected 7 candidate gene records."
    )
