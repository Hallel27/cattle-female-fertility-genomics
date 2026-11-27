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
    / "06_variants"
    / "candidate_gene_variants.csv"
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
EXPECTED_RELEASE = "116"


# ------------------------------------------------------------
# Read dataset
# ------------------------------------------------------------

df = pd.read_csv(INPUT_FILE)

print("=== Candidate Gene Variant Dataset QC ===")
print(f"Input file: {INPUT_FILE}")
print(f"Rows: {len(df)}")
print(f"Columns: {len(df.columns)}")
print()


# ------------------------------------------------------------
# Required columns
# ------------------------------------------------------------

required_columns = [
    "Candidate_Gene",
    "Ensembl_Chromosome",
    "Gene_Start",
    "Gene_End",
    "Gene_Strand",
    "Variant_ID",
    "Variant_Chromosome",
    "Variant_Start",
    "Variant_End",
    "Variant_Strand",
    "Alleles",
    "Consequence_Type",
    "Clinical_Significance",
    "Source",
    "Feature_Type",
    "Assembly",
    "Reference_Genome",
    "Ensembl_Release",
]

missing_columns = [
    col for col in required_columns
    if col not in df.columns
]

if missing_columns:
    raise ValueError(
        f"Missing required columns: {missing_columns}"
    )

print("Required columns: PASS")


# ------------------------------------------------------------
# Record count
# ------------------------------------------------------------

if len(df) != 24896:
    raise ValueError(
        f"Expected 24,896 variant records, found {len(df)}"
    )

print("Expected 24,896 variant records: PASS")


# ------------------------------------------------------------
# Candidate gene check
# ------------------------------------------------------------

observed_genes = set(
    df["Candidate_Gene"].dropna()
)

print()
print(f"Candidate genes found: {len(observed_genes)}")
print("Genes:", ", ".join(sorted(observed_genes)))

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
# Missing critical values
# ------------------------------------------------------------

critical_columns = [
    "Candidate_Gene",
    "Ensembl_Chromosome",
    "Gene_Start",
    "Gene_End",
    "Variant_ID",
    "Variant_Chromosome",
    "Variant_Start",
    "Variant_End",
    "Alleles",
    "Assembly",
    "Reference_Genome",
    "Ensembl_Release",
]

missing_values = df[critical_columns].isna().sum()

print()
print("Missing values in critical fields:")
print(missing_values.to_string())

if missing_values.sum() != 0:
    raise ValueError(
        "Missing values detected in critical variant fields."
    )

print("Critical field completeness: PASS")


# ------------------------------------------------------------
# Assembly consistency
# ------------------------------------------------------------

assemblies = set(
    df["Assembly"].dropna().astype(str)
)

reference_genomes = set(
    df["Reference_Genome"].dropna().astype(str)
)

releases = set(
    df["Ensembl_Release"].dropna().astype(str)
)

print()
print("Assembly values:", sorted(assemblies))
print("Reference genome values:", sorted(reference_genomes))
print("Ensembl release values:", sorted(releases))

if assemblies != {EXPECTED_ASSEMBLY}:
    raise ValueError(
        "Unexpected assembly value detected."
    )

if reference_genomes != {EXPECTED_ASSEMBLY}:
    raise ValueError(
        "Unexpected reference genome detected."
    )

if releases != {EXPECTED_RELEASE}:
    raise ValueError(
        "Unexpected Ensembl release detected."
    )

print("Assembly/reference/release consistency: PASS")


# ------------------------------------------------------------
# Variant chromosome consistency
# ------------------------------------------------------------

chromosome_mismatches = df[
    df["Variant_Chromosome"].astype(str)
    != df["Ensembl_Chromosome"].astype(str)
]

print()
print(
    f"Chromosome mismatches: "
    f"{len(chromosome_mismatches)}"
)

if not chromosome_mismatches.empty:
    print(
        chromosome_mismatches[
            [
                "Candidate_Gene",
                "Ensembl_Chromosome",
                "Variant_Chromosome",
                "Variant_ID",
            ]
        ].head(20).to_string(index=False)
    )

    raise ValueError(
        "Variant chromosome does not match candidate gene chromosome."
    )

print("Chromosome consistency: PASS")


# ------------------------------------------------------------
# Variant coordinate boundaries
# ------------------------------------------------------------

outside_boundaries = df[
    (df["Variant_Start"] < df["Gene_Start"])
    | (df["Variant_End"] > df["Gene_End"])
]

print()
print(
    f"Variants outside gene boundaries: "
    f"{len(outside_boundaries)}"
)

if not outside_boundaries.empty:
    print(
        outside_boundaries[
            [
                "Candidate_Gene",
                "Gene_Start",
                "Gene_End",
                "Variant_ID",
                "Variant_Start",
                "Variant_End",
            ]
        ].head(20).to_string(index=False)
    )

    raise ValueError(
        "Variants were found outside their candidate gene boundaries."
    )

print("Gene boundary consistency: PASS")

# ------------------------------------------------------------
# Variant coordinate representation
# ------------------------------------------------------------

invalid_coordinates = df[
    (df["Variant_Start"] <= 0)
    | (df["Variant_End"] <= 0)
]

print(
    f"Records with non-positive coordinates: "
    f"{len(invalid_coordinates)}"
)

if not invalid_coordinates.empty:
    print(
        invalid_coordinates[
            [
                "Candidate_Gene",
                "Variant_ID",
                "Variant_Start",
                "Variant_End",
            ]
        ].head(20).to_string(index=False)
    )

    raise ValueError(
        "Non-positive variant coordinates detected."
    )

# Classify coordinate representation.
# start < end: interval representation
# start = end: single-position representation
# start > end: insertion-style representation

df["Coordinate_Representation"] = "interval"

df.loc[
    df["Variant_Start"] == df["Variant_End"],
    "Coordinate_Representation"
] = "single_position"

df.loc[
    df["Variant_Start"] > df["Variant_End"],
    "Coordinate_Representation"
] = "insertion_style"

print()
print("=== Variant Coordinate Representation ===")

coordinate_summary = (
    df["Coordinate_Representation"]
    .value_counts()
)

print(coordinate_summary.to_string())

print()
print("Variant coordinate representation: PASS")

# ------------------------------------------------------------
# Variant ID duplicates
# ------------------------------------------------------------

duplicate_ids = df[
    df["Variant_ID"].duplicated(keep=False)]

print()
print(
    f"Duplicate Variant_ID records: "
    f"{len(duplicate_ids)}"
)

if not duplicate_ids.empty:
    print(
        duplicate_ids[
            [
                "Candidate_Gene",
                "Variant_ID",
                "Variant_Chromosome",
                "Variant_Start",
            ]
        ].head(20).to_string(index=False)
    )

print(
    "Duplicate Variant_ID check completed "
    "(duplicates are reported, not automatically treated as errors)."
)


# ------------------------------------------------------------
# Allele completeness
# ------------------------------------------------------------

empty_alleles = (
    df["Alleles"]
    .astype(str)
    .str.strip()
    .isin(["", "nan"])
)

print()
print(
    f"Records with missing allele information: "
    f"{empty_alleles.sum()}"
)

if empty_alleles.sum() != 0:
    raise ValueError(
        "Missing allele information detected."
    )

print("Allele completeness: PASS")


# ------------------------------------------------------------
# Consequence completeness
# ------------------------------------------------------------

empty_consequence = (
    df["Consequence_Type"]
    .astype(str)
    .str.strip()
    .isin(["", "nan"])
)

print(
    f"Records with missing consequence type: "
    f"{empty_consequence.sum()}"
)

if empty_consequence.sum() != 0:
    raise ValueError(
        "Missing consequence type detected."
    )

print("Consequence completeness: PASS")


# ------------------------------------------------------------
# Source summary
# ------------------------------------------------------------

print()
print("=== Variant Source Summary ===")

source_summary = (
    df["Source"]
    .fillna("Missing")
    .value_counts()
)

print(source_summary.to_string())


# ------------------------------------------------------------
# Consequence summary
# ------------------------------------------------------------

print()
print("=== Consequence Type Summary ===")

consequence_summary = (
    df["Consequence_Type"]
    .fillna("Missing")
    .value_counts()
)

print(consequence_summary.to_string())


# ------------------------------------------------------------
# Candidate gene summary
# ------------------------------------------------------------

print()
print("=== Variant Summary by Candidate Gene ===")

gene_summary = (
    df.groupby("Candidate_Gene")
    .agg(
        Variant_Count=("Variant_ID", "count"),
        Unique_Variant_IDs=("Variant_ID", "nunique"),
        Consequence_Types=(
            "Consequence_Type",
            "nunique"
        ),
    )
    .reset_index()
    .sort_values("Candidate_Gene")
)

print(
    gene_summary.to_string(index=False)
)


# ------------------------------------------------------------
# Final QC result
# ------------------------------------------------------------

print()
print("=== QC RESULT: PASS ===")
print(
    "The initial candidate gene variant catalogue "
    "passed all required structural QC checks."
)
