import pandas as pd
import subprocess
from pathlib import Path

# ---------------------------------------------------------
# Atashi et al. 2020 CI coordinate harmonization
# UMD3.1 -> ARS-UCD2.0
# ---------------------------------------------------------

BASE = Path("08_public_datasets/CI_GWAS/Atashi_2020")

INPUT = BASE / "Atashi_CI_50SNP_associated_windows.csv"

BED = BASE / "Atashi_CI_50SNP_associated_windows_UMD3.1_refseq.bed"
LIFTED = BASE / "Atashi_CI_50SNP_associated_windows_ARS-UCD2.0_refseq.bed"
UNMAPPED = BASE / "Atashi_CI_50SNP_associated_windows_unmapped.bed"

CHAIN = Path("08_public_datasets/UMD3.1_to_ARS-UCD2.0.over.chain.gz")
LIFTOVER = Path("08_public_datasets/liftOver")

OUTPUT = BASE / "Atashi_CI_50SNP_associated_windows_ARS-UCD2.0.csv"
QC = Path("10_quality_control/Atashi_CI_coordinate_harmonization_qc.csv")


# ---------------------------------------------------------
# 1. UMD3.1 chromosome -> RefSeq mapping
# ---------------------------------------------------------

umd3_to_refseq = {
    3: "AC_000160.1",
    6: "AC_000163.1",
    7: "AC_000164.1"
}

refseq_to_ars = {
    "NC_037330.1": "3",
    "NC_037333.1": "6",
    "NC_037334.1": "7"
}


# ---------------------------------------------------------
# 2. Read extracted CI-associated windows
# ---------------------------------------------------------

df = pd.read_csv(INPUT)

required_columns = [
    "Parity",
    "Start SNP number or SNP name for the window",
    "End SNP number or SNP name for the window",
    "Window_size",
    "Start (ChrNumber)",
    "start (Position) for the window",
    "End (ChrNumber)",
    "end (Position) for the window",
    "Variance_explained_percent"
]

missing = [c for c in required_columns if c not in df.columns]

if missing:
    raise ValueError(f"Missing required columns: {missing}")


# ---------------------------------------------------------
# 3. Create RefSeq BED
# ---------------------------------------------------------

bed_rows = []

for _, row in df.iterrows():

    chr_number = int(row["Start (ChrNumber)"])

    if chr_number not in umd3_to_refseq:
        raise ValueError(
            f"No UMD3.1 RefSeq mapping available for chromosome {chr_number}"
        )

    chrom = umd3_to_refseq[chr_number]

    start = int(row["start (Position) for the window"]) - 1
    end = int(row["end (Position) for the window"])

    name = (
        f"{row['Parity']}_"
        f"{int(row['Start SNP number or SNP name for the window'])}_"
        f"{int(row['End SNP number or SNP name for the window'])}"
    )

    bed_rows.append([chrom, start, end, name])


bed_df = pd.DataFrame(
    bed_rows,
    columns=["chrom", "start", "end", "name"]
)

bed_df.to_csv(
    BED,
    sep="\t",
    header=False,
    index=False
)


# ---------------------------------------------------------
# 4. Run UCSC LiftOver
# ---------------------------------------------------------

command = [
    str(LIFTOVER),
    str(BED),
    str(CHAIN),
    str(LIFTED),
    str(UNMAPPED)
]

result = subprocess.run(
    command,
    capture_output=True,
    text=True
)

if result.returncode != 0:
    print(result.stdout)
    print(result.stderr)
    raise RuntimeError("LiftOver failed.")


# ---------------------------------------------------------
# 5. Read lifted coordinates
# ---------------------------------------------------------

if LIFTED.exists() and LIFTED.stat().st_size > 0:

    lifted = pd.read_csv(
        LIFTED,
        sep="\t",
        header=None,
        names=["chrom", "start", "end", "name"]
    )

else:

    lifted = pd.DataFrame(
        columns=["chrom", "start", "end", "name"]
    )


# ---------------------------------------------------------
# 6. Build lookup of ARS-UCD2.0 coordinates
# ---------------------------------------------------------

lookup = {}

for _, row in lifted.iterrows():

    lookup[row["name"]] = {
        "chromosome": refseq_to_ars.get(row["chrom"]),
        "start": int(row["start"]) + 1,
        "end": int(row["end"])
    }


# ---------------------------------------------------------
# 7. Add ARS-UCD2.0 coordinates
# ---------------------------------------------------------

def window_name(row):

    return (
        f"{row['Parity']}_"
        f"{int(row['Start SNP number or SNP name for the window'])}_"
        f"{int(row['End SNP number or SNP name for the window'])}"
    )


df["ARS-UCD2.0_chromosome"] = df.apply(
    lambda row: lookup.get(
        window_name(row), {}
    ).get("chromosome"),
    axis=1
)

df["ARS-UCD2.0_start"] = df.apply(
    lambda row: lookup.get(
        window_name(row), {}
    ).get("start"),
    axis=1
)

df["ARS-UCD2.0_end"] = df.apply(
    lambda row: lookup.get(
        window_name(row), {}
    ).get("end"),
    axis=1
)


# ---------------------------------------------------------
# 8. Save harmonized dataset
# ---------------------------------------------------------

df.to_csv(
    OUTPUT,
    index=False
)


# ---------------------------------------------------------
# 9. QC
# ---------------------------------------------------------

total_records = len(df)

mapped_records = df[
    "ARS-UCD2.0_chromosome"
].notna().sum()

missing_coordinates = df[
    [
        "ARS-UCD2.0_chromosome",
        "ARS-UCD2.0_start",
        "ARS-UCD2.0_end"
    ]
].isna().any(axis=1).sum()

if UNMAPPED.exists():

    with open(UNMAPPED, "r") as f:
        unmapped_data = [
            line.strip()
            for line in f
            if line.strip() and not line.startswith("#")
        ]

    unmapped_records = len(unmapped_data)

else:

    unmapped_records = 0


mapping_rate = (
    mapped_records / total_records * 100
    if total_records > 0
    else 0
)


qc = pd.DataFrame(
    [
        [
            "Input records",
            total_records,
            "PASS" if total_records == 4 else "CHECK"
        ],
        [
            "Mapped records",
            mapped_records,
            "PASS" if mapped_records == total_records else "CHECK"
        ],
        [
            "Missing ARS-UCD2.0 coordinates",
            missing_coordinates,
            "PASS" if missing_coordinates == 0 else "CHECK"
        ],
        [
            "Unmapped records",
            unmapped_records,
            "PASS" if unmapped_records == 0 else "CHECK"
        ],
        [
            "Mapping rate (%)",
            mapping_rate,
            "PASS" if mapping_rate == 100 else "CHECK"
        ]
    ],
    columns=["Metric", "Value", "Status"]
)

qc.to_csv(
    QC,
    index=False
)


# ---------------------------------------------------------
# 10. Final report
# ---------------------------------------------------------

print()
print("Atashi CI coordinate harmonization completed.")
print()
print(f"Input records: {total_records}")
print(f"Mapped records: {mapped_records}")
print(f"Unmapped records: {unmapped_records}")
print(f"Missing ARS-UCD2.0 coordinates: {missing_coordinates}")
print(f"Mapping rate: {mapping_rate:.2f}%")
print()
print(f"Harmonized dataset: {OUTPUT}")
print(f"QC output: {QC}")
print()

if (
    total_records == 4
    and mapped_records == 4
    and unmapped_records == 0
    and missing_coordinates == 0
):
    print("OVERALL STATUS: PASS")
else:
    print("OVERALL STATUS: CHECK")
