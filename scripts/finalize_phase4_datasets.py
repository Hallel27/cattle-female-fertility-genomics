from pathlib import Path
import pandas as pd


BASE = Path(".")
FINAL_DIR = BASE / "11_final_datasets"
QC_DIR = BASE / "10_quality_control"

QC_DIR.mkdir(parents=True, exist_ok=True)

datasets = {
    "Canadian_Holstein_GWAS": {
        "file": FINAL_DIR / "canadian_holstein_fertility_standardized.csv",
        "expected_records": 28,
        "required_columns": [
            "SNP_ID",
            "Chromosome",
            "Position",
            "ARS_UCD2.0_Chr",
            "ARS_UCD2.0_Position",
            "Trait",
            "P_value",
        ],
    },
    "US_Holstein_AFC_GWAS": {
        "file": FINAL_DIR / "us_holstein_AFC_standardized.csv",
        "expected_records": 100,
        "required_columns": [
            "SNP_ID",
            "Chromosome",
            "Position",
            "Trait",
            "P_value",
        ],
    },
    "GSE74076_Expression": {
        "file": FINAL_DIR / "GSE74076_expression_counts_standardized.csv",
        "expected_records": 24616,
        "required_columns": ["bovine_gene_id"],
    },
    "GSE74076_Sample_Metadata": {
        "file": FINAL_DIR / "GSE74076_sample_metadata.csv",
        "expected_records": 26,
        "required_columns": [
            "Sample_file",
            "Sample_ID",
            "Tissue",
            "Fertility_group",
        ],
    },
}


qc_rows = []


# ---------------------------------------------------------
# General dataset checks
# ---------------------------------------------------------

for name, info in datasets.items():

    path = info["file"]

    if not path.exists():
        qc_rows.append(
            [name, "File exists", "NO", "YES", "FAIL"]
        )
        continue

    qc_rows.append(
        [name, "File exists", "YES", "YES", "PASS"]
    )

    df = pd.read_csv(path)

    n_records = len(df)
    expected = info["expected_records"]

    qc_rows.append(
        [
            name,
            "Record count",
            n_records,
            expected,
            "PASS" if n_records == expected else "FAIL",
        ]
    )

    missing_columns = [
        col for col in info["required_columns"]
        if col not in df.columns
    ]

    qc_rows.append(
        [
            name,
            "Missing required columns",
            len(missing_columns),
            0,
            "PASS" if not missing_columns else "FAIL",
        ]
    )

    if missing_columns:
        print(f"{name}: missing columns -> {missing_columns}")

    duplicates = int(df.duplicated().sum())

    qc_rows.append(
        [
            name,
            "Duplicate complete rows",
            duplicates,
            0,
            "PASS" if duplicates == 0 else "FAIL",
        ]
    )


# ---------------------------------------------------------
# Canadian Holstein GWAS checks
# ---------------------------------------------------------

canadian = pd.read_csv(
    FINAL_DIR / "canadian_holstein_fertility_standardized.csv"
)

missing_canadian_chr = int(
    canadian["ARS_UCD2.0_Chr"].isna().sum()
)

missing_canadian_pos = int(
    canadian["ARS_UCD2.0_Position"].isna().sum()
)

qc_rows.extend([
    [
        "Canadian_Holstein_GWAS",
        "Missing ARS-UCD2.0 chromosome",
        missing_canadian_chr,
        0,
        "PASS" if missing_canadian_chr == 0 else "FAIL",
    ],
    [
        "Canadian_Holstein_GWAS",
        "Missing ARS-UCD2.0 position",
        missing_canadian_pos,
        0,
        "PASS" if missing_canadian_pos == 0 else "FAIL",
    ],
    [
        "Canadian_Holstein_GWAS",
        "Unique SNP IDs",
        canadian["SNP_ID"].nunique(),
        20,
        "PASS"
        if canadian["SNP_ID"].nunique() == 20
        else "FAIL",
    ],
])


# ---------------------------------------------------------
# U.S. Holstein AFC GWAS checks
# ---------------------------------------------------------

afc = pd.read_csv(
    FINAL_DIR / "us_holstein_AFC_standardized.csv"
)

qc_rows.append(
    [
        "US_Holstein_AFC_GWAS",
        "Unique SNP IDs",
        afc["SNP_ID"].nunique(),
        100,
        "PASS"
        if afc["SNP_ID"].nunique() == 100
        else "FAIL",
    ]
)


# ---------------------------------------------------------
# GSE74076 expression checks
# ---------------------------------------------------------

expression = pd.read_csv(
    FINAL_DIR / "GSE74076_expression_counts_standardized.csv"
)

sample_columns = [
    c for c in expression.columns
    if c != "bovine_gene_id"
]

qc_rows.extend([
    [
        "GSE74076_Expression",
        "Expression sample columns",
        len(sample_columns),
        26,
        "PASS" if len(sample_columns) == 26 else "FAIL",
    ],
    [
        "GSE74076_Expression",
        "Missing gene IDs",
        int(expression["bovine_gene_id"].isna().sum()),
        0,
        "PASS"
        if expression["bovine_gene_id"].notna().all()
        else "FAIL",
    ],
    [
        "GSE74076_Expression",
        "Duplicate gene IDs",
        int(expression["bovine_gene_id"].duplicated().sum()),
        0,
        "PASS"
        if expression["bovine_gene_id"].duplicated().sum() == 0
        else "FAIL",
    ],
])


# ---------------------------------------------------------
# GSE74076 sample metadata checks
# ---------------------------------------------------------

metadata = pd.read_csv(
    FINAL_DIR / "GSE74076_sample_metadata.csv"
)

unique_sample_ids = metadata["Sample_ID"].nunique()

missing_tissue = int(
    metadata["Tissue"].isna().sum()
)

missing_fertility_group = int(
    metadata["Fertility_group"].isna().sum()
)

qc_rows.extend([
    [
        "GSE74076_Sample_Metadata",
        "Unique sample IDs",
        unique_sample_ids,
        26,
        "PASS"
        if unique_sample_ids == 26
        else "FAIL",
    ],
    [
        "GSE74076_Sample_Metadata",
        "Missing tissue values",
        missing_tissue,
        0,
        "PASS"
        if missing_tissue == 0
        else "FAIL",
    ],
    [
        "GSE74076_Sample_Metadata",
        "Missing fertility group values",
        missing_fertility_group,
        0,
        "PASS"
        if missing_fertility_group == 0
        else "FAIL",
    ],
])


# ---------------------------------------------------------
# Save final Phase 4 QC report
# ---------------------------------------------------------

qc = pd.DataFrame(
    qc_rows,
    columns=[
        "Dataset",
        "Check",
        "Value",
        "Expected",
        "Status",
    ],
)

output = QC_DIR / "phase4_final_dataset_qc.csv"

qc.to_csv(output, index=False)

print("Phase 4 final dataset verification completed.")
print()
print(f"QC output: {output}")
print()
print(qc.to_string(index=False))
print()

if (qc["Status"] == "FAIL").any():
    print("OVERALL STATUS: FAIL — review failed checks.")
else:
    print("OVERALL STATUS: PASS")
