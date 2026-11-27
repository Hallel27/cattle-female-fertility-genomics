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
    / "07_genomic_regions"
    / "candidate_gene_genomic_regions.csv"
)


# ------------------------------------------------------------
# Expected values
# ------------------------------------------------------------

EXPECTED_GENES = {
    "GDF9",
    "BMP15",
    "FSHR",
    "LHCGR",
    "AMH",
    "ESR1",
    "IGF1",
}

EXPECTED_ASSEMBLY = "ARS-UCD2.0"
EXPECTED_RELEASE = 116
EXPECTED_FLANK = 10_000


# ------------------------------------------------------------
# Read dataset
# ------------------------------------------------------------

df = pd.read_csv(INPUT_FILE)

print("=== Candidate Gene Genomic Region QC ===")
print(f"Input file: {INPUT_FILE}")
print(f"Rows: {len(df)}")
print(f"Columns: {len(df.columns)}")
print()


# ------------------------------------------------------------
# Required columns
# ------------------------------------------------------------

required_columns = [
    "Candidate_Gene",
    "Ensembl_Gene_ID",
    "Chromosome",
    "Gene_Start",
    "Gene_End",
    "Gene_Length_bp",
    "Strand",
    "Upstream_Flank_bp",
    "Downstream_Flank_bp",
    "Region_Start",
    "Region_End",
    "Region_Length_bp",
    "Flanking_Window_bp",
    "Reference_Genome",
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

print("Required columns: PASS")


# ------------------------------------------------------------
# Candidate gene count
# ------------------------------------------------------------

if len(df) != 7:
    raise ValueError(
        f"Expected 7 candidate genes, found {len(df)}"
    )

print("Expected 7 candidate genes: PASS")


# ------------------------------------------------------------
# Candidate gene set
# ------------------------------------------------------------

observed_genes = set(
    df["Candidate_Gene"].dropna()
)

print(
    f"Candidate genes found: {len(observed_genes)}"
)

print(
    "Genes:",
    ", ".join(sorted(observed_genes))
)

if observed_genes != EXPECTED_GENES:
    missing_genes = EXPECTED_GENES - observed_genes
    unexpected_genes = observed_genes - EXPECTED_GENES

    raise ValueError(
        f"Gene set mismatch. "
        f"Missing={missing_genes}; "
        f"Unexpected={unexpected_genes}"
    )

print("Candidate gene set: PASS")


# ------------------------------------------------------------
# Duplicate gene check
# ------------------------------------------------------------

duplicate_genes = df[
    df["Candidate_Gene"].duplicated(keep=False)
]

print(
    f"Duplicate candidate gene records: "
    f"{len(duplicate_genes)}"
)

if not duplicate_genes.empty:
    raise ValueError(
        "Duplicate candidate gene records detected."
    )

print("Candidate gene uniqueness: PASS")


# ------------------------------------------------------------
# Missing values
# ------------------------------------------------------------

critical_columns = [
    "Candidate_Gene",
    "Ensembl_Gene_ID",
    "Chromosome",
    "Gene_Start",
    "Gene_End",
    "Gene_Length_bp",
    "Strand",
    "Region_Start",
    "Region_End",
    "Region_Length_bp",
    "Reference_Genome",
    "Ensembl_Release",
]

missing_values = df[critical_columns].isna().sum()

print()
print("Missing values in critical fields:")
print(missing_values.to_string())

if missing_values.sum() != 0:
    raise ValueError(
        "Missing values detected in critical genomic region fields."
    )

print("Critical field completeness: PASS")


# ------------------------------------------------------------
# Assembly and release
# ------------------------------------------------------------

assemblies = set(
    df["Reference_Genome"]
    .dropna()
    .astype(str)
)

releases = set(
    df["Ensembl_Release"]
    .dropna()
    .astype(int)
)

print()
print("Reference genome values:", sorted(assemblies))
print("Ensembl release values:", sorted(releases))

if assemblies != {EXPECTED_ASSEMBLY}:
    raise ValueError(
        "Unexpected reference genome detected."
    )

if releases != {EXPECTED_RELEASE}:
    raise ValueError(
        "Unexpected Ensembl release detected."
    )

print("Assembly/release consistency: PASS")


# ------------------------------------------------------------
# Coordinate validity
# ------------------------------------------------------------

invalid_coordinates = df[
    (df["Gene_Start"] <= 0)
    | (df["Gene_End"] <= 0)
    | (df["Region_Start"] <= 0)
    | (df["Region_End"] <= 0)
]

print()
print(
    f"Records with non-positive coordinates: "
    f"{len(invalid_coordinates)}"
)

if not invalid_coordinates.empty:
    raise ValueError(
        "Non-positive genomic coordinates detected."
    )


invalid_order = df[
    (df["Gene_Start"] > df["Gene_End"])
    | (df["Region_Start"] > df["Region_End"])
]

print(
    f"Records with reversed coordinates: "
    f"{len(invalid_order)}"
)

if not invalid_order.empty:
    raise ValueError(
        "Reversed genomic coordinates detected."
    )

print("Coordinate validity: PASS")


# ------------------------------------------------------------
# Gene containment within region
# ------------------------------------------------------------

gene_outside_region = df[
    (df["Gene_Start"] < df["Region_Start"])
    | (df["Gene_End"] > df["Region_End"])
]

print()
print(
    f"Genes outside their defined regions: "
    f"{len(gene_outside_region)}"
)

if not gene_outside_region.empty:
    raise ValueError(
        "One or more genes are not completely contained "
        "within their genomic regions."
    )

print("Gene containment: PASS")


# ------------------------------------------------------------
# Gene length verification
# ------------------------------------------------------------

calculated_gene_length = (
    df["Gene_End"] - df["Gene_Start"] + 1
)

gene_length_mismatch = df[
    df["Gene_Length_bp"] != calculated_gene_length
]

print(
    f"Gene length mismatches: "
    f"{len(gene_length_mismatch)}"
)

if not gene_length_mismatch.empty:
    raise ValueError(
        "Gene length calculation mismatch detected."
    )

print("Gene length consistency: PASS")


# ------------------------------------------------------------
# Flanking window verification
# ------------------------------------------------------------

upstream_mismatch = df[
    df["Upstream_Flank_bp"] != EXPECTED_FLANK
]

downstream_mismatch = df[
    df["Downstream_Flank_bp"] != EXPECTED_FLANK
]

window_mismatch = df[
    df["Flanking_Window_bp"] != EXPECTED_FLANK
]

print()
print(
    f"Upstream flank mismatches: "
    f"{len(upstream_mismatch)}"
)

print(
    f"Downstream flank mismatches: "
    f"{len(downstream_mismatch)}"
)

print(
    f"Flanking window mismatches: "
    f"{len(window_mismatch)}"
)

if (
    not upstream_mismatch.empty
    or not downstream_mismatch.empty
    or not window_mismatch.empty
):
    raise ValueError(
        "Unexpected flanking window value detected."
    )

print("Flanking window definition: PASS")


# ------------------------------------------------------------
# Region length verification
# ------------------------------------------------------------

calculated_region_length = (
    df["Region_End"] - df["Region_Start"] + 1
)

region_length_mismatch = df[
    df["Region_Length_bp"] != calculated_region_length
]

print(
    f"Region length mismatches: "
    f"{len(region_length_mismatch)}"
)

if not region_length_mismatch.empty:
    raise ValueError(
        "Region length calculation mismatch detected."
    )

print("Region length consistency: PASS")


# ------------------------------------------------------------
# Verify exact ±10 kb extension
# ------------------------------------------------------------

left_extension = (
    df["Gene_Start"] - df["Region_Start"]
)

right_extension = (
    df["Region_End"] - df["Gene_End"]
)

extension_mismatch = df[
    (left_extension != EXPECTED_FLANK)
    | (right_extension != EXPECTED_FLANK)
]

print(
    f"Records with incorrect ±10 kb extension: "
    f"{len(extension_mismatch)}"
)

if not extension_mismatch.empty:
    raise ValueError(
        "One or more genomic regions do not have "
        "the expected ±10 kb extension."
    )

print("±10 kb genomic extension: PASS")


# ------------------------------------------------------------
# Final summary
# ------------------------------------------------------------

print()
print("=== Genomic Region Summary ===")

summary_columns = [
    "Candidate_Gene",
    "Chromosome",
    "Strand",
    "Gene_Start",
    "Gene_End",
    "Gene_Length_bp",
    "Region_Start",
    "Region_End",
    "Region_Length_bp",
]

print(
    df[summary_columns]
    .sort_values("Candidate_Gene")
    .to_string(index=False)
)


# ------------------------------------------------------------
# Final result
# ------------------------------------------------------------

print()
print("=== QC RESULT: PASS ===")
print(
    "The candidate gene genomic region dataset "
    "passed all structural QC checks."
)
