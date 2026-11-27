#!/usr/bin/env python3

import os
import pandas as pd
import numpy as np
import matplotlib.pyplot as plt

BASE = os.path.expanduser(
    "~/Msc_Bioinformatics/notebooks/thesis/Phase4_Bioinformatics"
)

CHAR_DIR = os.path.join(BASE, "12_candidate_gene_characterization")
PLOT_DIR = os.path.join(
    CHAR_DIR, "GSE74076_exploratory_plots"
)
QC_DIR = os.path.join(BASE, "10_quality_control")

PCA_FILE = os.path.join(
    CHAR_DIR, "GSE74076_PCA_results.csv"
)

SUMMARY_FILE = os.path.join(
    CHAR_DIR, "GSE74076_PCA_group_summary.csv"
)

QC_FILE = os.path.join(
    QC_DIR, "GSE74076_PCA_structure_qc.csv"
)

os.makedirs(PLOT_DIR, exist_ok=True)
os.makedirs(QC_DIR, exist_ok=True)


# ---------------------------------------------------------
# Load PCA results
# ---------------------------------------------------------

df = pd.read_csv(PCA_FILE)

required_columns = {
    "Sample",
    "PC1",
    "PC2",
    "PC3",
    "Tissue",
    "Fertility_Group",
    "Source_Dataset"
}

missing = required_columns - set(df.columns)

if missing:
    raise ValueError(
        f"Missing required PCA columns: {sorted(missing)}"
    )


# ---------------------------------------------------------
# Verify sample uniqueness and metadata completeness
# ---------------------------------------------------------

if df["Sample"].duplicated().any():
    raise ValueError("Duplicate sample names found in PCA results.")

if df["Tissue"].isna().any():
    raise ValueError("Missing tissue metadata found.")

if df["Fertility_Group"].isna().any():
    raise ValueError("Missing fertility metadata found.")


# ---------------------------------------------------------
# Combined tissue × fertility group
# ---------------------------------------------------------

df["Tissue_Fertility"] = (
    df["Tissue"].astype(str)
    + " | "
    + df["Fertility_Group"].astype(str)
)


# ---------------------------------------------------------
# PCA variance
# ---------------------------------------------------------

variance_file = os.path.join(
    CHAR_DIR,
    "GSE74076_PCA_variance_explained.csv"
)

pc1_variance = np.nan
pc2_variance = np.nan

if os.path.exists(variance_file):

    variance = pd.read_csv(variance_file)

if {
    "Principal_Component",
    "Variance_Explained"
}.issubset(variance.columns):

    for _, row in variance.iterrows():

        if row["Principal_Component"] == "PC1":
            pc1_variance = (
                float(row["Variance_Explained"]) * 100
            )

        elif row["Principal_Component"] == "PC2":
            pc2_variance = (
                float(row["Variance_Explained"]) * 100
            )

# ---------------------------------------------------------
# PCA plotting function
# ---------------------------------------------------------

def make_pca_plot(
    data,
    group_column,
    filename,
    title
):

    plt.figure(figsize=(9, 7))

    groups = sorted(
        data[group_column].dropna().unique()
    )

    for group in groups:

        subset = data[
            data[group_column] == group
        ]

        plt.scatter(
            subset["PC1"],
            subset["PC2"],
            s=70,
            label=group
        )

        for _, row in subset.iterrows():

            plt.annotate(
                row["Sample"],
                (
                    row["PC1"],
                    row["PC2"]
                ),
                fontsize=6,
                xytext=(3, 3),
                textcoords="offset points"
            )

    plt.xlabel(
        f"PC1 ({pc1_variance:.2f}%)"
    )

    plt.ylabel(
        f"PC2 ({pc2_variance:.2f}%)"
    )

    plt.title(title)

    plt.legend(
        title=group_column,
        bbox_to_anchor=(1.05, 1),
        loc="upper left"
    )

    plt.tight_layout()

    output = os.path.join(
        PLOT_DIR,
        filename
    )

    plt.savefig(
        output,
        dpi=300,
        bbox_inches="tight"
    )

    plt.close()

    return output


# ---------------------------------------------------------
# Generate PCA views
# ---------------------------------------------------------

plot_tissue = make_pca_plot(
    df,
    "Tissue",
    "GSE74076_PCA_by_tissue.png",
    "GSE74076 PCA by Tissue"
)

plot_fertility = make_pca_plot(
    df,
    "Fertility_Group",
    "GSE74076_PCA_by_fertility_group.png",
    "GSE74076 PCA by Fertility Group"
)

plot_combined = make_pca_plot(
    df,
    "Tissue_Fertility",
    "GSE74076_PCA_by_tissue_and_fertility.png",
    "GSE74076 PCA by Tissue and Fertility Group"
)


# ---------------------------------------------------------
# Group summary
# ---------------------------------------------------------

records = []

for group_column in [
    "Tissue",
    "Fertility_Group",
    "Tissue_Fertility"
]:

    for group, subset in df.groupby(
        group_column,
        sort=True
    ):

        records.append({
            "Grouping": group_column,
            "Group": group,
            "Sample_Count": len(subset),
            "Mean_PC1": subset["PC1"].mean(),
            "Mean_PC2": subset["PC2"].mean(),
            "Mean_PC3": subset["PC3"].mean(),
            "SD_PC1": subset["PC1"].std(ddof=1),
            "SD_PC2": subset["PC2"].std(ddof=1),
            "SD_PC3": subset["PC3"].std(ddof=1)
        })


summary = pd.DataFrame(records)

summary.to_csv(
    SUMMARY_FILE,
    index=False
)


# ---------------------------------------------------------
# QC
# ---------------------------------------------------------

qc = []

qc.append({
    "QC_Item": "PCA samples assessed",
    "Value": len(df),
    "Expected": 26,
    "Status": "PASS" if len(df) == 26 else "FAIL"
})

qc.append({
    "QC_Item": "Unique PCA samples",
    "Value": df["Sample"].nunique(),
    "Expected": 26,
    "Status": (
        "PASS"
        if df["Sample"].nunique() == 26
        else "FAIL"
    )
})

qc.append({
    "QC_Item": "Tissue groups represented",
    "Value": df["Tissue"].nunique(),
    "Expected": 2,
    "Status": (
        "PASS"
        if df["Tissue"].nunique() == 2
        else "FAIL"
    )
})

qc.append({
    "QC_Item": "Fertility groups represented",
    "Value": df["Fertility_Group"].nunique(),
    "Expected": 2,
    "Status": (
        "PASS"
        if df["Fertility_Group"].nunique() == 2
        else "FAIL"
    )
})

qc.append({
    "QC_Item": "Combined tissue-fertility groups",
    "Value": df["Tissue_Fertility"].nunique(),
    "Expected": 4,
    "Status": (
        "PASS"
        if df["Tissue_Fertility"].nunique() == 4
        else "FAIL"
    )
})

qc.append({
    "QC_Item": "Missing PC1 values",
    "Value": df["PC1"].isna().sum(),
    "Expected": 0,
    "Status": (
        "PASS"
        if df["PC1"].isna().sum() == 0
        else "FAIL"
    )
})

qc.append({
    "QC_Item": "Missing PC2 values",
    "Value": df["PC2"].isna().sum(),
    "Expected": 0,
    "Status": (
        "PASS"
        if df["PC2"].isna().sum() == 0
        else "FAIL"
    )
})

overall = (
    "PASS"
    if all(
        item["Status"] == "PASS"
        for item in qc
    )
    else "FAIL"
)

qc.append({
    "QC_Item": "Overall PCA structure assessment QC",
    "Value": overall,
    "Expected": "PASS",
    "Status": overall
})

pd.DataFrame(qc).to_csv(
    QC_FILE,
    index=False
)


# ---------------------------------------------------------
# Terminal summary
# ---------------------------------------------------------

print("=== GSE74076 PCA STRUCTURE ASSESSMENT ===")
print(f"Samples assessed: {len(df)}")
print()

print("Tissue distribution:")
print(
    df["Tissue"]
    .value_counts()
    .to_string()
)
print()

print("Fertility group distribution:")
print(
    df["Fertility_Group"]
    .value_counts()
    .to_string()
)
print()

print("Combined tissue × fertility distribution:")
print(
    df["Tissue_Fertility"]
    .value_counts()
    .to_string()
)
print()

print("PCA variance explained:")
print(f"  PC1: {pc1_variance:.2f}%")
print(f"  PC2: {pc2_variance:.2f}%")
print()

print("Generated plots:")
print(f"  {plot_tissue}")
print(f"  {plot_fertility}")
print(f"  {plot_combined}")
print()

print(f"Group summary: {SUMMARY_FILE}")
print(f"QC: {QC_FILE}")
print(f"Overall QC: {overall}")
