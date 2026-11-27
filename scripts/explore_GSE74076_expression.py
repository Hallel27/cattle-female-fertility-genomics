#!/usr/bin/env python3

import pandas as pd
import numpy as np
import matplotlib.pyplot as plt
from pathlib import Path
from scipy.spatial.distance import pdist, squareform


BASE = Path(".")

MATRIX_FILE = (
    BASE
    / "12_candidate_gene_characterization"
    / "GSE74076_full_count_matrix.csv"
)

METADATA_FILE = (
    BASE
    / "12_candidate_gene_characterization"
    / "GSE74076_full_count_metadata.csv"
)

OUTPUT_DIR = BASE / "12_candidate_gene_characterization"
QC_DIR = BASE / "10_quality_control"
PLOT_DIR = OUTPUT_DIR / "GSE74076_exploratory_plots"

PLOT_DIR.mkdir(parents=True, exist_ok=True)


def main():

    print("=== GSE74076 NORMALIZATION AND EXPLORATORY ANALYSIS ===")

    matrix = pd.read_csv(MATRIX_FILE)
    metadata = pd.read_csv(METADATA_FILE)

    # Full count matrix is Gene_ID x Samples.
    # Convert to Samples x Genes for analysis.
    gene_ids = matrix["Gene_ID"].tolist()
    sample_names = matrix.columns[1:].tolist()

    counts = matrix.drop(columns=["Gene_ID"]).T
    counts.columns = gene_ids
    counts.index.name = "Sample"

    counts = counts.apply(pd.to_numeric)

    # Verify sample linkage with metadata.
    metadata_samples = metadata["Sample"].tolist()

    if set(sample_names) != set(metadata_samples):
        raise ValueError("Matrix samples and metadata samples do not match.")

    metadata = metadata.set_index("Sample").loc[sample_names].reset_index()

    print(f"Samples: {counts.shape[0]}")
    print(f"Genes: {counts.shape[1]}")

    # ---------------------------------------------------------
    # 1. Log2 transformation for exploratory analysis
    # ---------------------------------------------------------
    # This transformation is for visualization and exploratory
    # analysis only. It is NOT the final differential-expression model.
    log_counts = np.log2(counts + 1)

    log_file = OUTPUT_DIR / "GSE74076_log2_transformed_expression.csv"
    log_counts.to_csv(log_file)

    # ---------------------------------------------------------
    # 2. Sample-level expression summary
    # ---------------------------------------------------------
    sample_summary = pd.DataFrame(index=counts.index)

    sample_summary["Total_Counts"] = counts.sum(axis=1)
    sample_summary["Genes_Detected"] = (counts > 0).sum(axis=1)
    sample_summary["Mean_Count"] = counts.mean(axis=1)
    sample_summary["Median_Count"] = counts.median(axis=1)

    sample_summary["Log2_Mean_Expression"] = log_counts.mean(axis=1)
    sample_summary["Log2_Median_Expression"] = log_counts.median(axis=1)

    sample_summary = sample_summary.reset_index()

    sample_summary = sample_summary.merge(
        metadata,
        on="Sample",
        how="left",
        validate="one_to_one"
    )

    summary_file = OUTPUT_DIR / "GSE74076_exploratory_sample_summary.csv"
    sample_summary.to_csv(summary_file, index=False)

    # ---------------------------------------------------------
    # 3. Sample correlation matrix
    # ---------------------------------------------------------
    correlation = log_counts.T.corr(method="pearson")

    correlation_file = OUTPUT_DIR / "GSE74076_sample_correlation_matrix.csv"
    correlation.to_csv(correlation_file)

    # ---------------------------------------------------------
    # 4. Euclidean distance matrix
    # ---------------------------------------------------------
    distance = squareform(
        pdist(log_counts.values, metric="euclidean")
    )

    distance_df = pd.DataFrame(
        distance,
        index=counts.index,
        columns=counts.index
    )

    distance_file = OUTPUT_DIR / "GSE74076_sample_distance_matrix.csv"
    distance_df.to_csv(distance_file)

    # ---------------------------------------------------------
    # 5. PCA using NumPy
    # ---------------------------------------------------------
    X = log_counts.values.astype(float)

    # Center each gene across samples.
    X_centered = X - X.mean(axis=0)

    U, S, Vt = np.linalg.svd(
        X_centered,
        full_matrices=False
    )

    pca_scores = U * S

    variance_explained = (
        S ** 2
    ) / np.sum(S ** 2)

    pca = pd.DataFrame(
        {
            "Sample": counts.index,
            "PC1": pca_scores[:, 0],
            "PC2": pca_scores[:, 1],
            "PC3": pca_scores[:, 2],
        }
    )

    pca = pca.merge(
        metadata,
        on="Sample",
        how="left",
        validate="one_to_one"
    )

    pca_file = OUTPUT_DIR / "GSE74076_PCA_results.csv"
    pca.to_csv(pca_file, index=False)

    # ---------------------------------------------------------
    # 6. PCA variance explained
    # ---------------------------------------------------------
    variance_file = (
        OUTPUT_DIR
        / "GSE74076_PCA_variance_explained.csv"
    )

    pd.DataFrame(
        {
            "Principal_Component": [
                "PC1",
                "PC2",
                "PC3"
            ],
            "Variance_Explained": [
                variance_explained[0],
                variance_explained[1],
                variance_explained[2]
            ]
        }
    ).to_csv(variance_file, index=False)

    # ---------------------------------------------------------
    # 7. PCA plot
    # ---------------------------------------------------------
    plt.figure(figsize=(10, 8))

    for tissue in pca["Tissue"].unique():

        subset = pca[pca["Tissue"] == tissue]

        plt.scatter(
            subset["PC1"],
            subset["PC2"],
            label=tissue
        )

        for _, row in subset.iterrows():

            plt.annotate(
                row["Sample"],
                (row["PC1"], row["PC2"]),
                fontsize=7,
                xytext=(4, 4),
                textcoords="offset points"
            )

    pc1 = variance_explained[0] * 100
    pc2 = variance_explained[1] * 100

    plt.xlabel(f"PC1 ({pc1:.2f}% variance)")
    plt.ylabel(f"PC2 ({pc2:.2f}% variance)")
    plt.title("GSE74076 PCA of Log2 Transformed Expression")
    plt.legend()
    plt.tight_layout()

    pca_plot = PLOT_DIR / "GSE74076_PCA_PC1_PC2.png"
    plt.savefig(pca_plot, dpi=300)
    plt.close()

    # ---------------------------------------------------------
    # 8. Library size plot
    # ---------------------------------------------------------
    plt.figure(figsize=(12, 6))

    plt.bar(
        sample_summary["Sample"],
        sample_summary["Total_Counts"]
    )

    plt.xticks(rotation=90)
    plt.ylabel("Total raw counts")
    plt.xlabel("Sample")
    plt.title("GSE74076 Sample Library Sizes")
    plt.tight_layout()

    library_plot = PLOT_DIR / "GSE74076_library_sizes.png"
    plt.savefig(library_plot, dpi=300)
    plt.close()

    # ---------------------------------------------------------
    # 9. Sample correlation heatmap
    # ---------------------------------------------------------
    plt.figure(figsize=(11, 9))

    plt.imshow(
        correlation.values,
        aspect="auto",
        interpolation="nearest"
    )

    plt.colorbar(label="Pearson correlation")

    plt.xticks(
        range(len(counts.index)),
        counts.index,
        rotation=90,
        fontsize=6
    )

    plt.yticks(
        range(len(counts.index)),
        counts.index,
        fontsize=6
    )

    plt.title("GSE74076 Sample Correlation")
    plt.tight_layout()

    correlation_plot = (
        PLOT_DIR
        / "GSE74076_sample_correlation.png"
    )

    plt.savefig(correlation_plot, dpi=300)
    plt.close()

    # ---------------------------------------------------------
    # 10. Exploratory sample flags
    # ---------------------------------------------------------
    flags = sample_summary[
        [
            "Sample",
            "Total_Counts",
            "Genes_Detected",
            "Tissue",
            "Fertility_Group"
        ]
    ].copy()

    median_library = flags["Total_Counts"].median()
    median_detected = flags["Genes_Detected"].median()

    flags["Library_Size_Fold_From_Median"] = (
        flags["Total_Counts"] / median_library
    )

    flags["Detected_Genes_Fold_From_Median"] = (
        flags["Genes_Detected"] / median_detected
    )

    # Exploratory flags only.
    # They do NOT determine sample exclusion.
    flags["Exploratory_Library_Flag"] = np.where(
        (
            flags["Library_Size_Fold_From_Median"] < 0.5
        )
        | (
            flags["Library_Size_Fold_From_Median"] > 2
        ),
        "REVIEW",
        "OK"
    )

    flags["Exploratory_Detection_Flag"] = np.where(
        flags["Detected_Genes_Fold_From_Median"] < 0.8,
        "REVIEW",
        "OK"
    )

    flags_file = (
        QC_DIR
        / "GSE74076_exploratory_sample_flags.csv"
    )

    flags.to_csv(flags_file, index=False)

    # ---------------------------------------------------------
    # 11. QC summary
    # ---------------------------------------------------------
    qc = []

    qc.append(
        {
            "QC_Item": "Samples analyzed",
            "Value": len(counts),
            "Expected": 26,
            "Status": "PASS"
            if len(counts) == 26
            else "FAIL"
        }
    )

    qc.append(
        {
            "QC_Item": "Genes analyzed",
            "Value": counts.shape[1],
            "Expected": 24616,
            "Status": "PASS"
            if counts.shape[1] == 24616
            else "FAIL"
        }
    )

    qc.append(
        {
            "QC_Item": "Matrix metadata sample linkage",
            "Value": len(sample_names),
            "Expected": 26,
            "Status": "PASS"
            if set(sample_names) == set(metadata_samples)
            else "FAIL"
        }
    )

    qc.append(
        {
            "QC_Item": "Log2 transformation completed",
            "Value": "YES",
            "Expected": "YES",
            "Status": "PASS"
        }
    )

    qc.append(
        {
            "QC_Item": "Sample correlation matrix",
            "Value": correlation.shape[0],
            "Expected": 26,
            "Status": "PASS"
            if correlation.shape == (26, 26)
            else "FAIL"
        }
    )

    qc.append(
        {
            "QC_Item": "PCA samples",
            "Value": len(pca),
            "Expected": 26,
            "Status": "PASS"
            if len(pca) == 26
            else "FAIL"
        }
    )

    qc.append(
        {
            "QC_Item": "PCA components",
            "Value": 3,
            "Expected": 3,
            "Status": "PASS"
        }
    )

    qc.append(
        {
            "QC_Item": "Metadata linkage after analysis",
            "Value": int(pca["Tissue"].notna().sum()),
            "Expected": 26,
            "Status": "PASS"
            if int(pca["Tissue"].notna().sum()) == 26
            else "FAIL"
        }
    )

    overall = (
        "PASS"
        if all(row["Status"] == "PASS" for row in qc)
        else "FAIL"
    )

    qc.append(
        {
            "QC_Item": "Overall 5.3.3 exploratory analysis QC",
            "Value": overall,
            "Expected": "PASS",
            "Status": overall
        }
    )

    qc_file = (
        QC_DIR
        / "GSE74076_exploratory_expression_qc.csv"
    )

    pd.DataFrame(qc).to_csv(
        qc_file,
        index=False
    )

    print()
    print("=== RESULTS ===")
    print(f"Samples analyzed: {len(counts)}")
    print(f"Genes analyzed: {counts.shape[1]}")
    print()
    print("Library size:")
    print(f"  Minimum: {counts.sum(axis=1).min():,}")
    print(f"  Median:  {counts.sum(axis=1).median():,.0f}")
    print(f"  Maximum: {counts.sum(axis=1).max():,}")
    print()
    print("Genes detected:")
    print(f"  Minimum: {(counts > 0).sum(axis=1).min():,}")
    print(f"  Median:  {(counts > 0).sum(axis=1).median():,.0f}")
    print(f"  Maximum: {(counts > 0).sum(axis=1).max():,}")
    print()
    print("PCA variance explained:")
    print(f"  PC1: {variance_explained[0] * 100:.2f}%")
    print(f"  PC2: {variance_explained[1] * 100:.2f}%")
    print(f"  PC3: {variance_explained[2] * 100:.2f}%")
    print()
    print(f"Log2 expression: {log_file}")
    print(f"Sample summary: {summary_file}")
    print(f"Correlation matrix: {correlation_file}")
    print(f"Distance matrix: {distance_file}")
    print(f"PCA results: {pca_file}")
    print(f"PCA variance: {variance_file}")
    print(f"PCA plot: {pca_plot}")
    print(f"Library plot: {library_plot}")
    print(f"Correlation plot: {correlation_plot}")
    print(f"Sample flags: {flags_file}")
    print(f"QC: {qc_file}")
    print()
    print(f"Overall QC: {overall}")


if __name__ == "__main__":
    main()
