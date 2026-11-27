#!/usr/bin/env python3

"""
Extract and QC the raw AFC GWAS results from Table S2.

Source:
Prakapenka D, Liang Z, Da Y. (2023)
Genome-Wide Association Study of Age at First Calving in U.S. Holstein Cows.

Source supplementary file:
Table_S2.xlsx

Source assembly:
ARS-UCD1.2

Study phenotype:
Age at First Calving (AFC)

Important:
The source workbook uses "efc" in the Trait column.
This value is preserved exactly and is not renamed in the raw dataset.
"""

from pathlib import Path
import pandas as pd


# Project paths
PROJECT_ROOT = Path(__file__).resolve().parents[1]

SOURCE = (
    PROJECT_ROOT
    / "08_public_datasets"
    / "AFC_GWAS"
    / "Table_S2.xlsx"
)

OUTPUT = (
    PROJECT_ROOT
    / "08_public_datasets"
    / "AFC_GWAS"
    / "us_holstein_AFC_TableS2_raw.csv"
)


def main():

    if not SOURCE.exists():
        raise FileNotFoundError(
            f"Source file not found: {SOURCE}"
        )

    df = pd.read_excel(SOURCE)

    original_rows = len(df)

    required_columns = [
        "SNP",
        "Chr",
        "position",
        "Candidate gene",
        "Trait",
        "Test",
        "Effect",
        "log(1/p)",
        "al+",
        "ae+",
        "f_al+",
        "al-",
        "ae-",
        "f_al-",
        "rank",
    ]

    missing_columns = [
        column for column in required_columns
        if column not in df.columns
    ]

    if missing_columns:
        raise ValueError(
            f"Missing expected columns: {missing_columns}"
        )


    # Keep only actual GWAS data rows.
    # The supplementary table contains blank rows and explanatory
    # footnotes below the 100 SNP records.
    df = df[
        df["SNP"].notna()
        & df["Trait"].notna()
    ].copy()

    extracted_rows = len(df)

    if df["Test"].isna().any():
        raise ValueError(
            "Missing Test value among extracted GWAS records."
        ) 

    # Preserve source terminology exactly.
    trait_values = df["Trait"].unique().tolist()
    test_values = df["Test"].unique().tolist()

    # Save the reproducible raw extraction.
    df.to_csv(OUTPUT, index=False)

    print("AFC GWAS Table S2 extraction complete.")
    print(f"Source: {SOURCE}")
    print(f"Original spreadsheet rows: {original_rows}")
    print(f"Extracted SNP records: {extracted_rows}")
    print(f"Output: {OUTPUT}")
    print(f"Source trait values preserved: {trait_values}")
    print(f"Source test values preserved: {test_values}")
    print("Source assembly: ARS-UCD1.2")
    print("Study phenotype: Age at First Calving (AFC)")
    print("QC PASS")


if __name__ == "__main__":
    main()
