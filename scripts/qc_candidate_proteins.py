#!/usr/bin/env python3

import pandas as pd
import re
from pathlib import Path

# ------------------------------------------------------------
# Paths
# ------------------------------------------------------------

BASE_DIR = Path(
    "."
)

INPUT_FILE = BASE_DIR / "05_proteins" / "candidate_proteins.csv"

# ------------------------------------------------------------
# Expected candidate genes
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

# ------------------------------------------------------------
# Read dataset
# ------------------------------------------------------------

df = pd.read_csv(INPUT_FILE)

print("=== Candidate Protein Dataset QC ===")
print(f"Input file: {INPUT_FILE}")
print(f"Rows: {len(df)}")
print(f"Columns: {len(df.columns)}")
print()

# ------------------------------------------------------------
# Check required columns
# ------------------------------------------------------------

required_columns = [
    "Candidate_Gene",
    "Ensembl_Gene_ID",
    "Transcript_ID",
    "Transcript_Name",
    "Protein_ID",
    "Protein_Version",
    "Canonical",
    "Protein_Length_aa",
    "Protein_Sequence",
    "Reference_Genome",
    "Ensembl_Release",
    "Protein_Source",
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
# Check candidate genes
# ------------------------------------------------------------

observed_genes = set(df["Candidate_Gene"].dropna())

print(f"Candidate genes found: {len(observed_genes)}")
print("Genes:", ", ".join(sorted(observed_genes)))

if observed_genes != EXPECTED_GENES:
    missing_genes = EXPECTED_GENES - observed_genes
    unexpected_genes = observed_genes - EXPECTED_GENES

    raise ValueError(
        f"Gene set mismatch. Missing={missing_genes}; "
        f"Unexpected={unexpected_genes}"
    )

print("Candidate gene set: PASS")
print()

# ------------------------------------------------------------
# Check transcript/protein record count
# ------------------------------------------------------------

if len(df) != 18:
    raise ValueError(
        f"Expected 18 protein records, found {len(df)}"
    )

print("Expected 18 protein records: PASS")

# ------------------------------------------------------------
# Check missing values
# ------------------------------------------------------------

critical_columns = [
    "Candidate_Gene",
    "Ensembl_Gene_ID",
    "Transcript_ID",
    "Protein_ID",
    "Protein_Length_aa",
    "Protein_Sequence",
]

missing_values = df[critical_columns].isna().sum()

print("\nMissing values:")
print(missing_values.to_string())

if missing_values.sum() != 0:
    raise ValueError(
        "Missing values detected in critical protein fields."
    )

print("Critical fields completeness: PASS")

# ------------------------------------------------------------
# Check duplicate transcript records
# ------------------------------------------------------------

duplicate_transcripts = df[
    df["Transcript_ID"].duplicated(keep=False)
]

if not duplicate_transcripts.empty:
    print("\nDuplicate transcript records detected:")
    print(
        duplicate_transcripts[
            ["Candidate_Gene", "Transcript_ID", "Protein_ID"]
        ].to_string(index=False)
    )
    raise ValueError("Duplicate transcript records detected.")

print("Transcript uniqueness: PASS")

# ------------------------------------------------------------
# Check duplicate protein records
# ------------------------------------------------------------

duplicate_proteins = df[
    df["Protein_ID"].duplicated(keep=False)
]

if not duplicate_proteins.empty:
    print("\nDuplicate protein records detected:")
    print(
        duplicate_proteins[
            ["Candidate_Gene", "Transcript_ID", "Protein_ID"]
        ].to_string(index=False)
    )
    raise ValueError("Duplicate protein records detected.")

print("Protein ID uniqueness: PASS")

# ------------------------------------------------------------
# Check protein sequence characters
# ------------------------------------------------------------

valid_amino_acids = set(
    "ACDEFGHIKLMNPQRSTVWYBXZJUO"
)

invalid_sequences = []

for _, row in df.iterrows():
    sequence = str(row["Protein_Sequence"]).upper()

    invalid = sorted(set(sequence) - valid_amino_acids)

    if invalid:
        invalid_sequences.append(
            (
                row["Candidate_Gene"],
                row["Protein_ID"],
                invalid,
            )
        )

if invalid_sequences:
    print("\nInvalid amino acid characters detected:")

    for gene, protein, invalid in invalid_sequences:
        print(
            f"{gene} | {protein} | {invalid}"
        )

    raise ValueError(
        "Invalid characters detected in protein sequences."
    )

print("Protein sequence characters: PASS")

# ------------------------------------------------------------
# Check protein lengths
# ------------------------------------------------------------

length_mismatches = []

for _, row in df.iterrows():
    sequence_length = len(str(row["Protein_Sequence"]).strip())
    recorded_length = int(row["Protein_Length_aa"])

    if sequence_length != recorded_length:
        length_mismatches.append(
            (
                row["Candidate_Gene"],
                row["Protein_ID"],
                recorded_length,
                sequence_length,
            )
        )

if length_mismatches:
    print("\nProtein length mismatches:")

    for gene, protein, recorded, calculated in length_mismatches:
        print(
            f"{gene} | {protein} | "
            f"recorded={recorded} | calculated={calculated}"
        )

    raise ValueError(
        "Protein length does not match sequence length."
    )

print("Protein length consistency: PASS")

# ------------------------------------------------------------
# Check canonical proteins
# ------------------------------------------------------------

canonical_df = df[
    df["Canonical"].astype(str).str.lower() == "yes"
]

print()
print(f"Canonical protein records: {len(canonical_df)}")

if len(canonical_df) != 7:
    raise ValueError(
        f"Expected 7 canonical proteins, found {len(canonical_df)}"
    )

canonical_genes = set(
    canonical_df["Candidate_Gene"]
)

if canonical_genes != EXPECTED_GENES:
    raise ValueError(
        "Canonical protein records do not represent all 7 candidate genes."
    )

print("Canonical protein representation: PASS")

# ------------------------------------------------------------
# Check reference genome and Ensembl release
# ------------------------------------------------------------

reference_genomes = set(
    df["Reference_Genome"].dropna().astype(str)
)

releases = set(
    df["Ensembl_Release"].dropna().astype(str)
)

print(f"Reference genome values: {sorted(reference_genomes)}")
print(f"Ensembl release values: {sorted(releases)}")

if reference_genomes != {"ARS-UCD2.0"}:
    raise ValueError(
        "Unexpected reference genome detected."
    )

if releases != {"116"}:
    raise ValueError(
        "Unexpected Ensembl release detected."
    )

print("Reference genome/release consistency: PASS")

# ------------------------------------------------------------
# Summary by candidate gene
# ------------------------------------------------------------

print("\n=== Protein Summary by Candidate Gene ===")

summary = (
    df.groupby("Candidate_Gene")
    .agg(
        Transcripts=("Transcript_ID", "count"),
        Canonical_Proteins=(
            "Canonical",
            lambda x: (x.astype(str).str.lower() == "yes").sum()
        ),
        Minimum_Length_aa=("Protein_Length_aa", "min"),
        Maximum_Length_aa=("Protein_Length_aa", "max"),
    )
    .reset_index()
    .sort_values("Candidate_Gene")
)

print(summary.to_string(index=False))

# ------------------------------------------------------------
# Final result
# ------------------------------------------------------------

print("\n=== QC RESULT: PASS ===")
print("The candidate protein dataset passed all QC checks.")
