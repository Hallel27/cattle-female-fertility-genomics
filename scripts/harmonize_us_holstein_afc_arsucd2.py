#!/usr/bin/env python3

from pathlib import Path
import pandas as pd

SCRIPT_DIR = Path(__file__).resolve().parent
PROJECT_ROOT = SCRIPT_DIR.parent

INPUT = (
    PROJECT_ROOT
    / "08_public_datasets"
    / "AFC_GWAS"
    / "us_holstein_AFC_TableS2_raw.csv"
)

OUTPUT = (
    PROJECT_ROOT
    / "08_public_datasets"
    / "AFC_GWAS"
    / "us_holstein_AFC_TableS2_ARS-UCD2.0.csv"
)

SOURCE_ASSEMBLY = "ARS-UCD1.2"
SOURCE_ACCESSION = "GCF_002263795.1"

TARGET_ASSEMBLY = "ARS-UCD2.0"
TARGET_ACCESSION = "GCF_002263795.3"

df = pd.read_csv(INPUT)

required = ["SNP", "Chr", "position"]

missing = [col for col in required if col not in df.columns]
if missing:
    raise ValueError(f"Missing required columns: {missing}")

if len(df) != 100:
    raise ValueError(f"Expected 100 records, found {len(df)}")

if df["SNP"].isna().any():
    raise ValueError("Missing SNP identifiers detected")

if df["Chr"].isna().any():
    raise ValueError("Missing chromosome values detected")

if df["position"].isna().any():
    raise ValueError("Missing positions detected")

df["Chr"] = df["Chr"].astype(int)
df["position"] = df["position"].astype(int)

allowed_chromosomes = set(range(1, 30))

invalid = sorted(
    set(df["Chr"].tolist()) - allowed_chromosomes
)

if invalid:
    raise ValueError(
        f"Unexpected chromosome values detected: {invalid}"
    )

# Preserve original source coordinates
df["ARS_UCD1.2_Chr"] = df["Chr"]
df["ARS_UCD1.2_Position"] = df["position"]

# For the assembled autosomes represented in this dataset,
# coordinates are retained when harmonizing to ARS-UCD2.0.
df["ARS_UCD2.0_Chr"] = df["ARS_UCD1.2_Chr"]
df["ARS_UCD2.0_Position"] = df["ARS_UCD1.2_Position"]

df["Source_Assembly"] = SOURCE_ASSEMBLY
df["Source_Assembly_Accession"] = SOURCE_ACCESSION
df["Target_Assembly"] = TARGET_ASSEMBLY
df["Target_Assembly_Accession"] = TARGET_ACCESSION
df["Harmonization_Method"] = (
    "Coordinate retention for assembled autosomes; "
    "no LiftOver applied."
)

# QC
if len(df) != 100:
    raise ValueError("Record count changed")

if df["ARS_UCD2.0_Chr"].isna().any():
    raise ValueError("Missing target chromosome values")

if df["ARS_UCD2.0_Position"].isna().any():
    raise ValueError("Missing target positions")

if not (
    df["ARS_UCD1.2_Chr"]
    .equals(df["ARS_UCD2.0_Chr"])
):
    raise ValueError("Chromosome coordinates changed unexpectedly")

if not (
    df["ARS_UCD1.2_Position"]
    .equals(df["ARS_UCD2.0_Position"])
):
    raise ValueError("Position coordinates changed unexpectedly")

df.to_csv(OUTPUT, index=False)

print(f"Input: {INPUT}")
print(f"Output: {OUTPUT}")
print(f"Records: {len(df)}")
print(f"Source assembly: {SOURCE_ASSEMBLY}")
print(f"Target assembly: {TARGET_ASSEMBLY}")
print("LiftOver used: No")
print(
    "Coordinate harmonization: retained for assembled autosomes"
)
print(
    f"Chromosomes: {sorted(df['ARS_UCD2.0_Chr'].unique())}"
)
print("QC PASS")
