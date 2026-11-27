#!/usr/bin/env python3

from pathlib import Path
import pandas as pd


SCRIPT_DIR = Path(__file__).resolve().parent
PROJECT_ROOT = SCRIPT_DIR.parent

QC_DIR = PROJECT_ROOT / "10_quality_control"

CANADIAN_INPUT = (
    PROJECT_ROOT
    / "08_public_datasets"
    / "canadian_holstein_fertility_S2_raw.csv"
)

AFC_INPUT = (
    PROJECT_ROOT
    / "08_public_datasets"
    / "AFC_GWAS"
    / "us_holstein_AFC_TableS2_ARS-UCD2.0.csv"
)

CANADIAN_OUTPUT = (
    PROJECT_ROOT
    / "11_final_datasets"
    / "canadian_holstein_fertility_standardized.csv"
)

AFC_OUTPUT = (
    PROJECT_ROOT
    / "11_final_datasets"
    / "us_holstein_AFC_standardized.csv"
)

QC_OUTPUT = (
    QC_DIR
    / "gwas_standardization_qc.csv"
)


def require_columns(df, columns, dataset):
    missing = [c for c in columns if c not in df.columns]
    if missing:
        raise ValueError(
            f"{dataset} missing required columns: {missing}"
        )


QC = []


def add_qc(dataset, check, value, status):
    QC.append({
        "Dataset": dataset,
        "Check": check,
        "Value": value,
        "Status": status
    })


# ================================================================
# Canadian GWAS
# ================================================================

if not CANADIAN_INPUT.exists():
    raise FileNotFoundError(CANADIAN_INPUT)

canadian = pd.read_csv(CANADIAN_INPUT)

require_columns(
    canadian,
    [
        "SNPID",
        "Chromosome",
        "Position",
        "P-value (nominal)",
        "Bonferroni_genome-wise",
        "FDR_genome-wise",
        "Trait",
    ],
    "Canadian_Holstein_GWAS"
)

canadian_std = canadian.copy()

canadian_std["SNP_ID"] = canadian_std["SNPID"]
canadian_std["Chromosome"] = canadian_std["Chromosome"].astype(int)
canadian_std["Position"] = canadian_std["Position"].astype(int)
canadian_std["Trait"] = canadian_std["Trait"].astype(str)
canadian_std["P_value"] = canadian_std["P-value (nominal)"]

canadian_std["Significance_metric"] = (
    "Source FDR/Bonferroni thresholds"
)

canadian_std["Source_Study"] = (
    "Nayeri et al. 2016"
)

canadian_std["Source_Assembly"] = "UMD3.1"

canadian_std["Source_Genotype_ID"] = canadian_std["SNPID"]

canadian_std["ARS_UCD2.0_Chr"] = pd.NA
canadian_std["ARS_UCD2.0_Position"] = pd.NA


# ================================================================
# U.S. Holstein AFC GWAS
# ================================================================

if not AFC_INPUT.exists():
    raise FileNotFoundError(AFC_INPUT)

afc = pd.read_csv(AFC_INPUT)

require_columns(
    afc,
    [
        "SNP",
        "ARS_UCD2.0_Chr",
        "ARS_UCD2.0_Position",
        "Target_Assembly",
        "Trait",
        "Test",
        "Effect",
        "log(1/p)",
    ],
    "US_Holstein_AFC_GWAS"
)

afc_std = afc.copy()

afc_std["SNP_ID"] = afc_std["SNP"]
afc_std["Chromosome"] = afc_std["ARS_UCD2.0_Chr"].astype(int)
afc_std["Position"] = afc_std["ARS_UCD2.0_Position"].astype(int)

# Preserve the original source trait label.
afc_std["Trait"] = afc_std["Trait"].astype(str)

# log(1/p) is retained from the source table.
# Convert it to a nominal P value for a common field.
afc_std["P_value"] = 10 ** (-afc_std["log(1/p)"])

afc_std["Significance_metric"] = (
    "log10(1/p)"
)

afc_std["Source_Study"] = (
    "Prakapenka et al. 2023"
)

afc_std["Source_Assembly"] = (
    afc_std["Target_Assembly"]
)

afc_std["Source_Genotype_ID"] = afc_std["SNP"]


# ================================================================
# Standardized field selection
# ================================================================

common_columns = [
    "SNP_ID",
    "Chromosome",
    "Position",
    "Trait",
    "P_value",
    "Significance_metric",
    "Source_Study",
    "Source_Assembly",
    "Source_Genotype_ID",
]


canadian_std = canadian_std[
    common_columns
    + [
        "ARS_UCD2.0_Chr",
        "ARS_UCD2.0_Position",
        "SNPID",
        "P-value (nominal)",
        "Bonferroni_genome-wise",
        "FDR_genome-wise",
    ]
]

afc_std = afc_std[
    common_columns
    + [
        "ARS_UCD1.2_Chr",
        "ARS_UCD1.2_Position",
        "ARS_UCD2.0_Chr",
        "ARS_UCD2.0_Position",
        "Candidate gene",
        "Test",
        "Effect",
        "log(1/p)",
        "rank",
    ]
]


# ================================================================
# Standardization QC
# ================================================================

for name, df in [
    ("Canadian_Holstein_GWAS", canadian_std),
    ("US_Holstein_AFC_GWAS", afc_std),
]:

    add_qc(
        name,
        "Records",
        len(df),
        "PASS"
    )

    add_qc(
        name,
        "Missing SNP_ID",
        int(df["SNP_ID"].isna().sum()),
        "PASS"
        if df["SNP_ID"].isna().sum() == 0
        else "CHECK"
    )

    add_qc(
        name,
        "Missing chromosome",
        int(df["Chromosome"].isna().sum()),
        "PASS"
        if df["Chromosome"].isna().sum() == 0
        else "CHECK"
    )

    add_qc(
        name,
        "Missing position",
        int(df["Position"].isna().sum()),
        "PASS"
        if df["Position"].isna().sum() == 0
        else "CHECK"
    )

    add_qc(
        name,
        "Missing P_value",
        int(df["P_value"].isna().sum()),
        "PASS"
        if df["P_value"].isna().sum() == 0
        else "CHECK"
    )


# ================================================================
# Save standardized datasets
# ================================================================

CANADIAN_OUTPUT.parent.mkdir(
    parents=True,
    exist_ok=True
)

QC_DIR.mkdir(
    parents=True,
    exist_ok=True
)

canadian_std.to_csv(
    CANADIAN_OUTPUT,
    index=False
)

afc_std.to_csv(
    AFC_OUTPUT,
    index=False
)

qc = pd.DataFrame(QC)

qc.to_csv(
    QC_OUTPUT,
    index=False
)


# ================================================================
# Report
# ================================================================

print("GWAS standardization completed.")
print()
print(f"Canadian output: {CANADIAN_OUTPUT}")
print(f"AFC output: {AFC_OUTPUT}")
print(f"QC output: {QC_OUTPUT}")
print()
print(qc.to_string(index=False))
