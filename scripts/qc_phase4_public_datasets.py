#!/usr/bin/env python3

from pathlib import Path
import pandas as pd


SCRIPT_DIR = Path(__file__).resolve().parent
PROJECT_ROOT = SCRIPT_DIR.parent

CANADIAN = (
    PROJECT_ROOT
    / "08_public_datasets"
    / "canadian_holstein_fertility_S2_raw.csv"
)

AFC = (
    PROJECT_ROOT
    / "08_public_datasets"
    / "AFC_GWAS"
    / "us_holstein_AFC_TableS2_ARS-UCD2.0.csv"
)

GSE_DIR = (
    PROJECT_ROOT
    / "08_public_datasets"
    / "GSE74076"
)

OUTPUT = (
    PROJECT_ROOT
    / "10_quality_control"
    / "phase4_public_dataset_baseline_qc.csv"
)


results = []


def add_result(dataset, check, value, status):
    results.append({
        "Dataset": dataset,
        "Check": check,
        "Value": value,
        "Status": status
    })


# ================================================================
# Canadian Holstein fertility GWAS
# ================================================================

if not CANADIAN.exists():
    raise FileNotFoundError(CANADIAN)

canadian = pd.read_csv(CANADIAN)

required_canadian = [
    "SNPID",
    "Chromosome",
    "Position",
    "P-value (nominal)",
    "Bonferroni_genome-wise",
    "FDR_genome-wise",
    "Trait",
]

missing = [
    col for col in required_canadian
    if col not in canadian.columns
]

if missing:
    raise ValueError(
        f"Canadian dataset missing columns: {missing}"
    )

add_result(
    "Canadian_Holstein_GWAS",
    "Records",
    len(canadian),
    "PASS" if len(canadian) == 28 else "CHECK"
)

add_result(
    "Canadian_Holstein_GWAS",
    "SNP identifiers missing",
    int(canadian["SNPID"].isna().sum()),
    "PASS" if canadian["SNPID"].isna().sum() == 0 else "CHECK"
)

add_result(
    "Canadian_Holstein_GWAS",
    "Unique SNP identifiers",
    canadian["SNPID"].nunique(),
    "PASS"
)

duplicate_snp_trait = canadian.duplicated(
    subset=["SNPID", "Trait"],
    keep=False
)

add_result(
    "Canadian_Holstein_GWAS",
    "Duplicate SNP + Trait records",
    int(duplicate_snp_trait.sum()),
    "PASS" if duplicate_snp_trait.sum() == 0 else "CHECK"
)

add_result(
    "Canadian_Holstein_GWAS",
    "Chromosomes",
    ", ".join(
        map(
            str,
            sorted(canadian["Chromosome"].dropna().unique())
        )
    ),
    "PASS"
)

add_result(
    "Canadian_Holstein_GWAS",
    "Traits",
    ", ".join(
        sorted(canadian["Trait"].dropna().unique())
    ),
    "PASS"
)


# ================================================================
# U.S. Holstein AFC GWAS
# ================================================================

if not AFC.exists():
    raise FileNotFoundError(AFC)

afc = pd.read_csv(AFC)

required_afc = [
    "SNP",
    "ARS_UCD2.0_Chr",
    "ARS_UCD2.0_Position",
    "Target_Assembly",
]

missing = [
    col for col in required_afc
    if col not in afc.columns
]

if missing:
    raise ValueError(
        f"AFC dataset missing columns: {missing}"
    )

add_result(
    "US_Holstein_AFC_GWAS",
    "Records",
    len(afc),
    "PASS" if len(afc) == 100 else "CHECK"
)

add_result(
    "US_Holstein_AFC_GWAS",
    "SNP identifiers missing",
    int(afc["SNP"].isna().sum()),
    "PASS" if afc["SNP"].isna().sum() == 0 else "CHECK"
)

add_result(
    "US_Holstein_AFC_GWAS",
    "Unique SNP identifiers",
    afc["SNP"].nunique(),
    "PASS"
    if afc["SNP"].nunique() == len(afc)
    else "CHECK"
)

add_result(
    "US_Holstein_AFC_GWAS",
    "Target assembly",
    ", ".join(
        afc["Target_Assembly"].dropna().unique()
    ),
    "PASS"
)

add_result(
    "US_Holstein_AFC_GWAS",
    "Chromosomes",
    ", ".join(
        map(
            str,
            sorted(
                afc["ARS_UCD2.0_Chr"].dropna().unique()
            )
        )
    ),
    "PASS"
)


# ================================================================
# GSE74076
# ================================================================

if not GSE_DIR.exists():
    raise FileNotFoundError(GSE_DIR)

gse_files = sorted(GSE_DIR.glob("*.txt.gz"))

add_result(
    "GSE74076",
    "Sample files",
    len(gse_files),
    "PASS" if len(gse_files) == 26 else "CHECK"
)

if not gse_files:
    raise ValueError("No GSE74076 sample files found")

first_file = gse_files[0]

sample = pd.read_csv(
    first_file,
    sep="\t",
    compression="gzip"
)

gene_id_column = sample.columns[0]

add_result(
    "GSE74076",
    "First sample file",
    first_file.name,
    "PASS"
)

add_result(
    "GSE74076",
    "Rows in first sample",
    len(sample),
    "PASS"
)

add_result(
    "GSE74076",
    "Columns in first sample",
    ", ".join(sample.columns.astype(str)),
    "PASS"
)

add_result(
    "GSE74076",
    "Gene ID column",
    gene_id_column,
    "PASS"
)

add_result(
    "GSE74076",
    "Missing gene IDs in first sample",
    int(sample[gene_id_column].isna().sum()),
    "PASS"
    if sample[gene_id_column].isna().sum() == 0
    else "CHECK"
)

add_result(
    "GSE74076",
    "Duplicate gene IDs in first sample",
    int(sample[gene_id_column].duplicated().sum()),
    "PASS"
    if sample[gene_id_column].duplicated().sum() == 0
    else "CHECK"
)


# ================================================================
# Save QC
# ================================================================

qc = pd.DataFrame(results)

OUTPUT.parent.mkdir(
    parents=True,
    exist_ok=True
)

qc.to_csv(
    OUTPUT,
    index=False
)

print(f"Output: {OUTPUT}")
print()
print(qc.to_string(index=False))
print()
print("Baseline public-dataset QC completed.")
