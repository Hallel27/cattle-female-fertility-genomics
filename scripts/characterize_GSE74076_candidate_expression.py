#!/usr/bin/env python3

import os
import pandas as pd
import numpy as np


BASE = "."

COUNT_FILE = os.path.join(
    BASE,
    "12_candidate_gene_characterization",
    "GSE74076_full_count_matrix.csv"
)

METADATA_FILE = os.path.join(
    BASE,
    "12_candidate_gene_characterization",
    "GSE74076_full_count_metadata.csv"
)

OUT_DIR = os.path.join(
    BASE,
    "12_candidate_gene_characterization"
)

QC_DIR = os.path.join(
    BASE,
    "10_quality_control"
)

CANDIDATE_GENES = [
    "GDF9",
    "BMP15",
    "FSHR",
    "LHCGR",
    "AMH",
    "ESR1",
    "IGF1"
]


# ---------------------------------------------------------
# Load data
# ---------------------------------------------------------

counts = pd.read_csv(COUNT_FILE)
metadata = pd.read_csv(METADATA_FILE)

if "Gene_ID" not in counts.columns:
    raise ValueError("Gene_ID column missing from count matrix.")

if not {"Sample", "Tissue", "Fertility_Group"}.issubset(metadata.columns):
    raise ValueError("Required metadata columns are missing.")


sample_columns = list(counts.columns[1:])

if set(sample_columns) != set(metadata["Sample"]):
    raise ValueError("Count matrix samples and metadata samples do not match.")

metadata = metadata.set_index("Sample").loc[sample_columns].reset_index()

count_values = counts[sample_columns].apply(pd.to_numeric, errors="raise")

if (count_values < 0).any().any():
    raise ValueError("Negative count values detected.")

if not np.all(np.equal(count_values.values, np.floor(count_values.values))):
    raise ValueError("Non-integer count values detected.")


# ---------------------------------------------------------
# Library sizes and CPM normalization
# ---------------------------------------------------------

library_sizes = count_values.sum(axis=0)

if (library_sizes <= 0).any():
    raise ValueError("Zero library size detected.")

cpm = count_values.div(library_sizes, axis=1) * 1_000_000

log2_cpm = np.log2(cpm + 1)


# ---------------------------------------------------------
# Candidate gene mapping
# ---------------------------------------------------------

gene_annotation = {
    "GDF9": {
        "Current_Ensembl_ID": "ENSBTAG00000009478",
        "Historical_GSE74076_ID": "ENSBTAG00000009478"
    },
    "BMP15": {
        "Current_Ensembl_ID": "ENSBTAG00000045782",
        "Historical_GSE74076_ID": "ENSBTAG00000045782"
    },
    "FSHR": {
        "Current_Ensembl_ID": "ENSBTAG00000032424",
        "Historical_GSE74076_ID": "ENSBTAG00000032424"
    },
    "LHCGR": {
        "Current_Ensembl_ID": "ENSBTAG00000016573",
        "Historical_GSE74076_ID": "ENSBTAG00000016573"
    },
    "AMH": {
        "Current_Ensembl_ID": "ENSBTAG00000073397",
        "Historical_GSE74076_ID": "ENSBTAG00000014955"
    },
    "ESR1": {
        "Current_Ensembl_ID": "ENSBTAG00000007159",
        "Historical_GSE74076_ID": "ENSBTAG00000007159"
    },
    "IGF1": {
        "Current_Ensembl_ID": "ENSBTAG00000011082",
        "Historical_GSE74076_ID": "ENSBTAG00000011082"
    }
}


candidate_rows = []

for gene in CANDIDATE_GENES:

    historical_gene_id = gene_annotation[gene]["Historical_GSE74076_ID"]
    current_gene_id = gene_annotation[gene]["Current_Ensembl_ID"]

    matches = counts.index[
        counts["Gene_ID"].astype(str) == historical_gene_id
    ].tolist()

    if len(matches) != 1:
        raise ValueError(
            f"{gene}: expected exactly one Gene_ID match, found {len(matches)}."
        )

    row_index = matches[0]

    candidate_rows.append(
        {
            "Gene": gene,
            "Current_Ensembl_ID": current_gene_id,
            "Historical_GSE74076_ID": historical_gene_id,
            "Row_Index": row_index
        }
    )

candidate_map = pd.DataFrame(candidate_rows)


# ---------------------------------------------------------
# Candidate expression matrix
# ---------------------------------------------------------

candidate_cpm = pd.DataFrame(index=CANDIDATE_GENES)

candidate_log2_cpm = pd.DataFrame(index=CANDIDATE_GENES)

for _, row in candidate_map.iterrows():

    gene = row["Gene"]
    row_index = row["Row_Index"]

    candidate_cpm.loc[gene, sample_columns] = (
        cpm.loc[row_index, sample_columns].values
    )

    candidate_log2_cpm.loc[gene, sample_columns] = (
        log2_cpm.loc[row_index, sample_columns].values
    )


candidate_cpm.index.name = "Gene"
candidate_log2_cpm.index.name = "Gene"


# ---------------------------------------------------------
# Save normalized matrices
# ---------------------------------------------------------

candidate_cpm_file = os.path.join(
    OUT_DIR,
    "GSE74076_candidate_gene_CPM_matrix.csv"
)

candidate_log2_file = os.path.join(
    OUT_DIR,
    "GSE74076_candidate_gene_log2CPM_matrix.csv"
)

candidate_cpm.to_csv(candidate_cpm_file)
candidate_log2_cpm.to_csv(candidate_log2_file)


# ---------------------------------------------------------
# Long-format expression table
# ---------------------------------------------------------

records = []

for gene in CANDIDATE_GENES:

    current_gene_id = gene_annotation[gene]["Current_Ensembl_ID"]
    historical_gene_id = gene_annotation[gene]["Historical_GSE74076_ID"]

    for sample in sample_columns:

        metadata_row = metadata[
            metadata["Sample"] == sample
        ].iloc[0]

        records.append(
            {
                "Sample": sample,
                "Gene": gene,
                "Current_Ensembl_ID": current_gene_id,
                "Historical_GSE74076_ID": historical_gene_id,
                "Tissue": metadata_row["Tissue"],
                "Fertility_Group": metadata_row["Fertility_Group"],
                "CPM": candidate_cpm.loc[gene, sample],
                "log2CPM": candidate_log2_cpm.loc[gene, sample]
            }
        )

candidate_long = pd.DataFrame(records)

candidate_long_file = os.path.join(
    OUT_DIR,
    "GSE74076_candidate_gene_expression_long.csv"
)

candidate_long.to_csv(candidate_long_file, index=False)


# ---------------------------------------------------------
# Overall candidate gene summary
# ---------------------------------------------------------

overall_summary = (
    candidate_long
    .groupby("Gene")
    .agg(
        Samples=("Sample", "count"),
        Mean_CPM=("CPM", "mean"),
        Median_CPM=("CPM", "median"),
        SD_CPM=("CPM", "std"),
        Mean_log2CPM=("log2CPM", "mean"),
        Median_log2CPM=("log2CPM", "median"),
        Minimum_log2CPM=("log2CPM", "min"),
        Maximum_log2CPM=("log2CPM", "max")
    )
    .reset_index()
)

overall_summary_file = os.path.join(
    OUT_DIR,
    "GSE74076_candidate_gene_expression_summary.csv"
)

overall_summary.to_csv(overall_summary_file, index=False)


# ---------------------------------------------------------
# Tissue × fertility summary
# ---------------------------------------------------------

group_summary = (
    candidate_long
    .groupby(
        ["Gene", "Tissue", "Fertility_Group"]
    )
    .agg(
        Samples=("Sample", "count"),
        Mean_CPM=("CPM", "mean"),
        Median_CPM=("CPM", "median"),
        SD_CPM=("CPM", "std"),
        Mean_log2CPM=("log2CPM", "mean"),
        Median_log2CPM=("log2CPM", "median")
    )
    .reset_index()
)

group_summary_file = os.path.join(
    OUT_DIR,
    "GSE74076_candidate_gene_expression_tissue_fertility_summary.csv"
)

group_summary.to_csv(group_summary_file, index=False)


# ---------------------------------------------------------
# High vs Low fertility within each tissue
# ---------------------------------------------------------

comparison_records = []

for gene in CANDIDATE_GENES:

    for tissue in ["Endometrium", "Corpus luteum"]:

        subset = candidate_long[
            (candidate_long["Gene"] == gene)
            &
            (candidate_long["Tissue"] == tissue)
        ]

        high = subset[
            subset["Fertility_Group"] == "High fertility"
        ]["log2CPM"]

        low = subset[
            subset["Fertility_Group"] == "Low fertility"
        ]["log2CPM"]

        if len(high) == 0 or len(low) == 0:
            raise ValueError(
                f"Missing fertility group for {gene} in {tissue}."
            )

        high_mean = high.mean()
        low_mean = low.mean()

        comparison_records.append(
            {
                "Gene": gene,
                "Tissue": tissue,
                "High_Samples": len(high),
                "Low_Samples": len(low),
                "High_Mean_log2CPM": high_mean,
                "Low_Mean_log2CPM": low_mean,
                "High_minus_Low_log2CPM": high_mean - low_mean,
                "High_Mean_CPM": (
                    subset[
                        subset["Fertility_Group"] == "High fertility"
                    ]["CPM"].mean()
                ),
                "Low_Mean_CPM": (
                    subset[
                        subset["Fertility_Group"] == "Low fertility"
                    ]["CPM"].mean()
                )
            }
        )

comparison = pd.DataFrame(comparison_records)

comparison_file = os.path.join(
    OUT_DIR,
    "GSE74076_candidate_gene_fertility_comparison_by_tissue.csv"
)

comparison.to_csv(comparison_file, index=False)


# ---------------------------------------------------------
# QC
# ---------------------------------------------------------

qc_records = []

qc_records.append(
    {
        "QC_Item": "Input genes",
        "Value": len(counts),
        "Expected": 24616,
        "Status": "PASS" if len(counts) == 24616 else "FAIL"
    }
)

qc_records.append(
    {
        "QC_Item": "Input samples",
        "Value": len(sample_columns),
        "Expected": 26,
        "Status": "PASS" if len(sample_columns) == 26 else "FAIL"
    }
)

qc_records.append(
    {
        "QC_Item": "Candidate genes",
        "Value": len(CANDIDATE_GENES),
        "Expected": 7,
        "Status": "PASS" if len(CANDIDATE_GENES) == 7 else "FAIL"
    }
)

qc_records.append(
    {
        "QC_Item": "Candidate gene × sample observations",
        "Value": len(candidate_long),
        "Expected": 182,
        "Status": "PASS" if len(candidate_long) == 182 else "FAIL"
    }
)

qc_records.append(
    {
        "QC_Item": "Endometrium samples",
        "Value": (metadata["Tissue"] == "Endometrium").sum(),
        "Expected": 14,
        "Status": "PASS"
        if (metadata["Tissue"] == "Endometrium").sum() == 14
        else "FAIL"
    }
)

qc_records.append(
    {
        "QC_Item": "Corpus luteum samples",
        "Value": (metadata["Tissue"] == "Corpus luteum").sum(),
        "Expected": 12,
        "Status": "PASS"
        if (metadata["Tissue"] == "Corpus luteum").sum() == 12
        else "FAIL"
    }
)

qc_records.append(
    {
        "QC_Item": "High fertility samples",
        "Value": (metadata["Fertility_Group"] == "High fertility").sum(),
        "Expected": 15,
        "Status": "PASS"
        if (metadata["Fertility_Group"] == "High fertility").sum() == 15
        else "FAIL"
    }
)

qc_records.append(
    {
        "QC_Item": "Low fertility samples",
        "Value": (metadata["Fertility_Group"] == "Low fertility").sum(),
        "Expected": 11,
        "Status": "PASS"
        if (metadata["Fertility_Group"] == "Low fertility").sum() == 11
        else "FAIL"
    }
)

qc_records.append(
    {
        "QC_Item": "Missing candidate CPM values",
        "Value": int(candidate_cpm.isna().sum().sum()),
        "Expected": 0,
        "Status": "PASS"
        if candidate_cpm.isna().sum().sum() == 0
        else "FAIL"
    }
)

qc_records.append(
    {
        "QC_Item": "Missing candidate log2CPM values",
        "Value": int(candidate_log2_cpm.isna().sum().sum()),
        "Expected": 0,
        "Status": "PASS"
        if candidate_log2_cpm.isna().sum().sum() == 0
        else "FAIL"
    }
)

overall_status = (
    "PASS"
    if all(x["Status"] == "PASS" for x in qc_records)
    else "FAIL"
)

qc_records.append(
    {
        "QC_Item": "Overall 5.3.5 candidate expression characterization QC",
        "Value": overall_status,
        "Expected": "PASS",
        "Status": overall_status
    }
)

qc = pd.DataFrame(qc_records)

qc_file = os.path.join(
    QC_DIR,
    "GSE74076_candidate_expression_characterization_qc.csv"
)

qc.to_csv(qc_file, index=False)


# ---------------------------------------------------------
# Terminal summary
# ---------------------------------------------------------

print("=== GSE74076 CANDIDATE EXPRESSION CHARACTERIZATION ===")
print(f"Genes in input matrix: {len(counts)}")
print(f"Samples: {len(sample_columns)}")
print(f"Candidate genes: {len(CANDIDATE_GENES)}")

print()
print("Library size:")
print(f"  Minimum: {library_sizes.min():,.0f}")
print(f"  Median:  {library_sizes.median():,.0f}")
print(f"  Maximum: {library_sizes.max():,.0f}")

print()
print("Candidate genes analyzed:")
for gene in CANDIDATE_GENES:
    print(
        f"  {gene}: current={gene_annotation[gene]['Current_Ensembl_ID']} | "
        f"historical={gene_annotation[gene]['Historical_GSE74076_ID']}"
)

print()
print("Output files:")
print(f"  {candidate_cpm_file}")
print(f"  {candidate_log2_file}")
print(f"  {candidate_long_file}")
print(f"  {overall_summary_file}")
print(f"  {group_summary_file}")
print(f"  {comparison_file}")
print(f"  {qc_file}")

print()
print(f"Overall QC: {overall_status}")
