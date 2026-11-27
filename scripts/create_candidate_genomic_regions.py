#!/usr/bin/env python3

import pandas as pd
from pathlib import Path


# ------------------------------------------------------------
# Paths
# ------------------------------------------------------------

BASE_DIR = Path(
    "."
)

INPUT_FILE = (
    BASE_DIR
    / "03_coordinates"
    / "candidate_gene_coordinate_validation.csv"
)

OUTPUT_DIR = BASE_DIR / "07_genomic_regions"

OUTPUT_FILE = (
    OUTPUT_DIR
    / "candidate_gene_genomic_regions.csv"
)


# ------------------------------------------------------------
# Settings
# ------------------------------------------------------------

FLANK_BP = 10_000

EXPECTED_ASSEMBLY = "ARS-UCD2.0"
EXPECTED_RELEASE = 116

EXPECTED_GENES = {
    "GDF9",
    "BMP15",
    "FSHR",
    "LHCGR",
    "AMH",
    "ESR1",
    "IGF1",
}


# ------------------------------------------------------------
# Create output directory
# ------------------------------------------------------------

OUTPUT_DIR.mkdir(
    parents=True,
    exist_ok=True
)


# ------------------------------------------------------------
# Read validated coordinates
# ------------------------------------------------------------

df = pd.read_csv(INPUT_FILE)

required_columns = [
    "Candidate_Gene",
    "Ensembl_Gene_ID",
    "Ensembl_Chromosome",
    "Ensembl_Start",
    "Ensembl_End",
    "Ensembl_Strand",
    "Ensembl_Release",
]

missing_columns = [
    column
    for column in required_columns
    if column not in df.columns
]

if missing_columns:
    raise ValueError(
        f"Missing required columns: {missing_columns}"
    )


# ------------------------------------------------------------
# Check candidate genes
# ------------------------------------------------------------

observed_genes = set(df["Candidate_Gene"])

if observed_genes != EXPECTED_GENES:
    raise ValueError(
        "Input coordinate file does not contain exactly "
        "the seven expected candidate genes."
    )


# ------------------------------------------------------------
# Check duplicate genes
# ------------------------------------------------------------

if df["Candidate_Gene"].duplicated().any():
    raise ValueError(
        "Duplicate candidate gene records detected."
    )


# ------------------------------------------------------------
# Check assembly and release
# ------------------------------------------------------------

if "Reference_Genome" in df.columns:

    reference_genomes = set(
        df["Reference_Genome"]
        .dropna()
        .astype(str)
    )

    if reference_genomes != {EXPECTED_ASSEMBLY}:
        raise ValueError(
            "Unexpected reference genome detected."
        )


releases = set(
    df["Ensembl_Release"]
    .dropna()
    .astype(int)
)

if releases != {EXPECTED_RELEASE}:
    raise ValueError(
        "Unexpected Ensembl release detected."
    )


# ------------------------------------------------------------
# Calculate genomic regions
# ------------------------------------------------------------

regions = []

for _, row in df.iterrows():

    gene = row["Candidate_Gene"]

    chromosome = str(
        row["Ensembl_Chromosome"]
    )

    gene_start = int(
        row["Ensembl_Start"]
    )

    gene_end = int(
        row["Ensembl_End"]
    )

    strand = row["Ensembl_Strand"]

    # Extend equally on both genomic sides.
    region_start = max(
        1,
        gene_start - FLANK_BP
    )

    region_end = gene_end + FLANK_BP

    gene_length = (
        gene_end - gene_start + 1
    )

    region_length = (
        region_end - region_start + 1
    )

    regions.append(
        {
            "Candidate_Gene": gene,
            "Ensembl_Gene_ID": row[
                "Ensembl_Gene_ID"
            ],
            "Chromosome": chromosome,
            "Gene_Start": gene_start,
            "Gene_End": gene_end,
            "Gene_Length_bp": gene_length,
            "Strand": strand,
            "Upstream_Flank_bp": FLANK_BP,
            "Downstream_Flank_bp": FLANK_BP,
            "Region_Start": region_start,
            "Region_End": region_end,
            "Region_Length_bp": region_length,
            "Flanking_Window_bp": FLANK_BP,
            "Reference_Genome": EXPECTED_ASSEMBLY,
            "Ensembl_Release": EXPECTED_RELEASE,
        }
    )


# ------------------------------------------------------------
# Create output dataframe
# ------------------------------------------------------------

regions_df = pd.DataFrame(regions)


# ------------------------------------------------------------
# Save dataset
# ------------------------------------------------------------

regions_df.to_csv(
    OUTPUT_FILE,
    index=False
)


# ------------------------------------------------------------
# Display results
# ------------------------------------------------------------

print(
    "=== Candidate Gene Genomic Region Creation ==="
)

print(
    f"Flanking window: ±{FLANK_BP:,} bp"
)

print(
    f"Candidate genes: {len(regions_df)}"
)

print()

print(
    regions_df.to_string(index=False)
)

print()

print(
    f"Output written to:\n{OUTPUT_FILE}"
)

print()

print(
    "=== Genomic region creation completed ==="
)
