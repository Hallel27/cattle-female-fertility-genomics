#!/usr/bin/env python3

import requests
import pandas as pd
import json
import time
from pathlib import Path


# ------------------------------------------------------------
# Paths
# ------------------------------------------------------------

BASE_DIR = Path(
    "."
)

COORDINATE_FILE = (
    BASE_DIR
    / "03_coordinates"
    / "candidate_gene_coordinate_validation.csv"
)

OUTPUT_DIR = BASE_DIR / "06_variants"
RAW_DIR = OUTPUT_DIR / "raw"

OUTPUT_FILE = OUTPUT_DIR / "candidate_gene_variants.csv"


# ------------------------------------------------------------
# Settings
# ------------------------------------------------------------

ENSEMBL_API = "https://rest.ensembl.org"

SPECIES = "bos_taurus"
ASSEMBLY = "ARS-UCD2.0"
ENSEMBL_RELEASE = "116"

HEADERS = {
    "Content-Type": "application/json"
}


# ------------------------------------------------------------
# Create output directories
# ------------------------------------------------------------

OUTPUT_DIR.mkdir(parents=True, exist_ok=True)
RAW_DIR.mkdir(parents=True, exist_ok=True)


# ------------------------------------------------------------
# Read validated coordinates
# ------------------------------------------------------------

coordinates = pd.read_csv(COORDINATE_FILE)

required_columns = [
    "Candidate_Gene",
    "Ensembl_Chromosome",
    "Ensembl_Start",
    "Ensembl_End",
    "Ensembl_Strand",
    "Ensembl_Release"
]

missing_columns = [
    column
    for column in required_columns
    if column not in coordinates.columns
]

if missing_columns:
    raise ValueError(
        f"Missing required coordinate columns: {missing_columns}"
    )


# ------------------------------------------------------------
# Check expected genes
# ------------------------------------------------------------

expected_genes = {
    "GDF9",
    "BMP15",
    "FSHR",
    "LHCGR",
    "AMH",
    "ESR1",
    "IGF1"
}

observed_genes = set(coordinates["Candidate_Gene"])

if observed_genes != expected_genes:
    raise ValueError(
        "Coordinate file does not contain exactly the seven "
        "expected candidate genes."
    )


# ------------------------------------------------------------
# Retrieve variants
# ------------------------------------------------------------

all_variants = []

print("=== Ensembl Candidate Gene Variant Retrieval ===")
print(f"Species: {SPECIES}")
print(f"Assembly: {ASSEMBLY}")
print(f"Ensembl release: {ENSEMBL_RELEASE}")
print()

for _, row in coordinates.iterrows():

    gene = row["Candidate_Gene"]
    chromosome = str(row["Ensembl_Chromosome"])
    start = int(row["Ensembl_Start"])
    end = int(row["Ensembl_End"])

    region = f"{chromosome}:{start}-{end}"

    url = (
        f"{ENSEMBL_API}/overlap/region/"
        f"{SPECIES}/{region}"
    )

    params = {
        "feature": "variation"
    }

    print(
        f"Retrieving {gene}: "
        f"{region}"
    )

    response = requests.get(
        url,
        params=params,
        headers=HEADERS,
        timeout=120
    )

    print(f"HTTP status: {response.status_code}")

    if not response.ok:
        raise RuntimeError(
            f"Ensembl request failed for {gene}: "
            f"{response.status_code}\n"
            f"{response.text[:1000]}"
        )

    variants = response.json()

    print(f"Variants returned: {len(variants)}")

    # --------------------------------------------------------
    # Save raw API response
    # --------------------------------------------------------

    raw_file = RAW_DIR / f"{gene}_ensembl_variants.json"

    with open(raw_file, "w", encoding="utf-8") as handle:
        json.dump(
            variants,
            handle,
            indent=2
        )

    # --------------------------------------------------------
    # Add project metadata to each variant
    # --------------------------------------------------------

    for variant in variants:

        record = {
            "Candidate_Gene": gene,
            "Ensembl_Chromosome": chromosome,
            "Gene_Start": start,
            "Gene_End": end,
            "Gene_Strand": row["Ensembl_Strand"],
            "Variant_ID": variant.get("id"),
            "Variant_Chromosome": variant.get(
                "seq_region_name"
            ),
            "Variant_Start": variant.get("start"),
            "Variant_End": variant.get("end"),
            "Variant_Strand": variant.get("strand"),
            "Alleles": "|".join(
                variant.get("alleles", [])
            ),
            "Consequence_Type": variant.get(
                "consequence_type"
            ),
            "Clinical_Significance": "|".join(
                variant.get(
                    "clinical_significance", []
                )
            ),
            "Source": variant.get("source"),
            "Feature_Type": variant.get(
                "feature_type"
            ),
            "Assembly": variant.get(
                "assembly_name"
            ),
            "Reference_Genome": ASSEMBLY,
            "Ensembl_Release": ENSEMBL_RELEASE
        }

        all_variants.append(record)

    # Small pause between API requests
    time.sleep(0.5)


# ------------------------------------------------------------
# Create combined dataframe
# ------------------------------------------------------------

variants_df = pd.DataFrame(all_variants)


# ------------------------------------------------------------
# Save combined dataset
# ------------------------------------------------------------

variants_df.to_csv(
    OUTPUT_FILE,
    index=False
)


# ------------------------------------------------------------
# Summary
# ------------------------------------------------------------

print()
print("=== Retrieval Summary ===")
print(f"Total variants retrieved: {len(variants_df)}")

print()
print("Variants by candidate gene:")

if len(variants_df) > 0:

    summary = (
        variants_df
        .groupby("Candidate_Gene")
        .size()
        .reset_index(name="Variant_Count")
        .sort_values("Candidate_Gene")
    )

    print(summary.to_string(index=False))

else:
    print("No variants returned.")


print()
print(f"Combined dataset saved to:")
print(OUTPUT_FILE)

print()
print(f"Raw API responses saved to:")
print(RAW_DIR)

print()
print("=== Variant retrieval completed ===")
