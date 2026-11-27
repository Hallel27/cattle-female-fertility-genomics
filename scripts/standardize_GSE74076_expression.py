import gzip
import re
from pathlib import Path

import pandas as pd


BASE = Path(".")
INPUT_DIR = BASE / "08_public_datasets" / "GSE74076"
OUTPUT_DIR = BASE / "11_final_datasets"
QC_DIR = BASE / "10_quality_control"

OUTPUT_DIR.mkdir(parents=True, exist_ok=True)
QC_DIR.mkdir(parents=True, exist_ok=True)

files = sorted(INPUT_DIR.glob("*.txt.gz"))

if len(files) != 26:
    raise ValueError(f"Expected 26 GSE74076 sample files, found {len(files)}")

sample_tables = []
sample_info = []

for f in files:
    with gzip.open(f, "rt") as handle:
        df = pd.read_csv(handle, sep="\t")

    if df.shape[1] != 2:
        raise ValueError(
            f"{f.name}: expected exactly 2 columns, found {df.shape[1]}"
        )

    gene_col = df.columns[0]
    sample_col = df.columns[1]

    if gene_col != "bovine_gene_id":
        raise ValueError(
            f"{f.name}: expected first column 'bovine_gene_id', found '{gene_col}'"
        )

    if df[gene_col].isna().any():
        raise ValueError(f"{f.name}: missing gene IDs detected")

    if df[gene_col].duplicated().any():
        raise ValueError(f"{f.name}: duplicate gene IDs detected")

    sample_tables.append(df)

    # Derive the biological group from the established sample naming scheme.
    name = f.name
    if "_Endo_H_" in name:
        tissue = "Endometrium"
        fertility_group = "Fert+"
    elif "_Endo_L_" in name:
        tissue = "Endometrium"
        fertility_group = "Fert-"
    elif "_CL_H_" in name:
        tissue = "Corpus_luteum"
        fertility_group = "Fert+"
    elif "_CL_L_" in name:
        tissue = "Corpus_luteum"
        fertility_group = "Fert-"
    else:
        raise ValueError(f"Could not classify sample: {name}")

    sample_info.append(
        {
            "Sample_file": name,
            "Sample_ID": sample_col,
            "Tissue": tissue,
            "Fertility_group": fertility_group,
            "Source_dataset": "GSE74076",
            "Species": "Bos taurus",
            "Study_assembly": "UMD3.1",
            "Data_type": "RNA-seq expression counts",
        }
    )

# Verify that all files use the same gene universe.
gene_lists = [set(df["bovine_gene_id"]) for df in sample_tables]
first_genes = gene_lists[0]

for i, genes in enumerate(gene_lists[1:], start=2):
    if genes != first_genes:
        raise ValueError(
            f"Gene ID universe differs between sample 1 and sample {i}"
        )

# Merge all samples using the common bovine gene ID.
expression = sample_tables[0].copy()

for df in sample_tables[1:]:
    expression = expression.merge(
        df,
        on="bovine_gene_id",
        how="outer",
        validate="one_to_one",
    )

# Ensure deterministic ordering.
expression = expression.sort_values("bovine_gene_id").reset_index(drop=True)

# Check count columns.
sample_columns = [c for c in expression.columns if c != "bovine_gene_id"]

for col in sample_columns:
    if expression[col].isna().any():
        raise ValueError(f"Missing expression counts detected in {col}")

    numeric = pd.to_numeric(expression[col], errors="coerce")

    if numeric.isna().any():
        raise ValueError(f"Non-numeric expression counts detected in {col}")

    if (numeric < 0).any():
        raise ValueError(f"Negative expression counts detected in {col}")

    expression[col] = numeric

# Save standardized expression matrix.
expression_out = OUTPUT_DIR / "GSE74076_expression_counts_standardized.csv"
expression.to_csv(expression_out, index=False)

# Save sample metadata.
metadata = pd.DataFrame(sample_info)
metadata = metadata.sort_values(
    ["Tissue", "Fertility_group", "Sample_ID"]
).reset_index(drop=True)

metadata_out = OUTPUT_DIR / "GSE74076_sample_metadata.csv"
metadata.to_csv(metadata_out, index=False)

# QC summary.
group_counts = (
    metadata.groupby(["Tissue", "Fertility_group"])
    .size()
    .reset_index(name="Samples")
)

qc_rows = [
    ["GSE74076", "Sample files", len(files), 26, "PASS"],
    ["GSE74076", "Expression genes", expression.shape[0], None, "PASS"],
    ["GSE74076", "Expression samples", len(sample_columns), 26, "PASS"],
    [
        "GSE74076",
        "Missing gene IDs",
        int(expression["bovine_gene_id"].isna().sum()),
        0,
        "PASS",
    ],
    [
        "GSE74076",
        "Duplicate gene IDs",
        int(expression["bovine_gene_id"].duplicated().sum()),
        0,
        "PASS",
    ],
    [
        "GSE74076",
        "Missing expression values",
        int(expression[sample_columns].isna().sum().sum()),
        0,
        "PASS",
    ],
]

qc = pd.DataFrame(
    qc_rows,
    columns=["Dataset", "Check", "Value", "Expected", "Status"],
)

qc_out = QC_DIR / "GSE74076_expression_standardization_qc.csv"
qc.to_csv(qc_out, index=False)

# Print final verification.
print("GSE74076 expression standardization completed.")
print()
print(f"Expression matrix: {expression_out}")
print(f"Sample metadata:   {metadata_out}")
print(f"QC output:         {qc_out}")
print()
print(f"Genes:             {expression.shape[0]}")
print(f"Samples:           {len(sample_columns)}")
print()
print("Sample groups:")
print(group_counts.to_string(index=False))
print()
print("QC:")
print(qc.to_string(index=False))
