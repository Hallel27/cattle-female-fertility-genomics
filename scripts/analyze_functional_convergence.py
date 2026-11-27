#!/usr/bin/env python3

from pathlib import Path
import pandas as pd


# ============================================================
# Functional Convergence Analysis
# Phase 5.4.4
#
# Purpose:
# Identify recurring functional and pathway annotations across
# the seven a priori candidate genes using finalized GO, KEGG,
# and Reactome datasets.
#
# This is a descriptive convergence analysis.
# It is NOT a statistical enrichment analysis.
# ============================================================


BASE = Path.home() / "Msc_Bioinformatics/notebooks/thesis/Phase4_Bioinformatics"

GO_FILE = (
    BASE
    / "12_candidate_gene_characterization/go_characterization/"
    / "candidate_gene_go_annotations_final.csv"
)

KEGG_FILE = (
    BASE
    / "12_candidate_gene_characterization/pathway_characterization/"
    / "candidate_gene_kegg_pathways.csv"
)

REACTOME_FILE = (
    BASE
    / "12_candidate_gene_characterization/pathway_characterization/"
    / "reactome/candidate_gene_reactome_pathways.csv"
)

OUTPUT_DIR = (
    BASE
    / "12_candidate_gene_characterization/functional_convergence"
)

QC_DIR = (
    BASE
    / "10_quality_control/functional_convergence"
)


EXPECTED_GENES = {
    "GDF9",
    "BMP15",
    "FSHR",
    "LHCGR",
    "AMH",
    "ESR1",
    "IGF1",
}


def require_columns(df, columns, dataset_name):
    missing = [c for c in columns if c not in df.columns]

    if missing:
        raise ValueError(
            f"{dataset_name}: missing required columns: {missing}"
        )


def clean_text_column(df, column):
    df[column] = df[column].astype(str).str.strip()
    return df


def analyze_go(go):

    require_columns(
        go,
        [
            "Candidate_Gene",
            "Ensembl_Gene_ID",
            "GO_ID",
            "GO_Name",
            "GO_Namespace",
        ],
        "GO dataset",
    )

    go = go[
        [
            "Candidate_Gene",
            "Ensembl_Gene_ID",
            "GO_ID",
            "GO_Name",
            "GO_Namespace",
        ]
    ].copy()

    for col in [
        "Candidate_Gene",
        "Ensembl_Gene_ID",
        "GO_ID",
        "GO_Name",
        "GO_Namespace",
    ]:
        go = clean_text_column(go, col)

    go = go.drop_duplicates()

    # Number of unique candidate genes represented by each GO term.
    summary = (
        go.groupby(
            ["GO_ID", "GO_Name", "GO_Namespace"],
            as_index=False
        )
        .agg(
            Candidate_Gene_Count=("Candidate_Gene", "nunique"),
            Candidate_Genes=("Candidate_Gene", lambda x: "; ".join(sorted(set(x)))),
        )
    )

    summary["Convergence"] = summary["Candidate_Gene_Count"].apply(
        lambda x: "Shared" if x >= 2 else "Gene-specific"
    )

    shared = summary[summary["Candidate_Gene_Count"] >= 2].copy()

    # Gene-by-GO matrix.
    matrix = (
        go.assign(Present=1)
        .pivot_table(
            index="GO_ID",
            columns="Candidate_Gene",
            values="Present",
            aggfunc="max",
            fill_value=0,
        )
        .reset_index()
    )

    return go, summary, shared, matrix


def analyze_pathways(df, source):

    if source == "KEGG":
        require_columns(
            df,
            [
                "Candidate_Gene",
                "Ensembl_Gene_ID",
                "KEGG_Pathway_ID",
                "KEGG_Pathway_Name",
            ],
            "KEGG dataset",
        )

        df = df[
            [
                "Candidate_Gene",
                "Ensembl_Gene_ID",
                "KEGG_Pathway_ID",
                "KEGG_Pathway_Name",
            ]
        ].copy()

        for col in df.columns:
            df = clean_text_column(df, col)

        df = df.drop_duplicates()

        summary = (
            df.groupby(
                ["KEGG_Pathway_ID", "KEGG_Pathway_Name"],
                as_index=False
            )
            .agg(
                Candidate_Gene_Count=("Candidate_Gene", "nunique"),
                Candidate_Genes=("Candidate_Gene", lambda x: "; ".join(sorted(set(x)))),
            )
        )

        summary["Convergence"] = summary["Candidate_Gene_Count"].apply(
            lambda x: "Shared" if x >= 2 else "Gene-specific"
        )

        shared = summary[summary["Candidate_Gene_Count"] >= 2].copy()

        return df, summary, shared

    elif source == "Reactome":
        require_columns(
            df,
            [
                "Candidate_Gene",
                "Ensembl_Gene_ID",
                "Reactome_Pathway_ID",
                "Reactome_Pathway_Name",
            ],
            "Reactome dataset",
        )

        df = df[
            [
                "Candidate_Gene",
                "Ensembl_Gene_ID",
                "Reactome_Pathway_ID",
                "Reactome_Pathway_Name",
            ]
        ].copy()

        for col in df.columns:
            df = clean_text_column(df, col)

        df = df.drop_duplicates()

        summary = (
            df.groupby(
                ["Reactome_Pathway_ID", "Reactome_Pathway_Name"],
                as_index=False
            )
            .agg(
                Candidate_Gene_Count=("Candidate_Gene", "nunique"),
                Candidate_Genes=("Candidate_Gene", lambda x: "; ".join(sorted(set(x)))),
            )
        )

        summary["Convergence"] = summary["Candidate_Gene_Count"].apply(
            lambda x: "Shared" if x >= 2 else "Gene-specific"
        )

        shared = summary[summary["Candidate_Gene_Count"] >= 2].copy()

        return df, summary, shared

    raise ValueError(f"Unknown pathway source: {source}")


def main():

    OUTPUT_DIR.mkdir(parents=True, exist_ok=True)
    QC_DIR.mkdir(parents=True, exist_ok=True)

    print("=" * 70)
    print("FUNCTIONAL CONVERGENCE ANALYSIS")
    print("Phase 5.4.4")
    print("=" * 70)

    # --------------------------------------------------------
    # Load finalized datasets
    # --------------------------------------------------------

    print("\nLoading finalized datasets...")

    go_raw = pd.read_csv(GO_FILE)
    kegg_raw = pd.read_csv(KEGG_FILE)
    reactome_raw = pd.read_csv(REACTOME_FILE)

    print(f"GO records loaded:       {len(go_raw)}")
    print(f"KEGG records loaded:     {len(kegg_raw)}")
    print(f"Reactome records loaded: {len(reactome_raw)}")

    # --------------------------------------------------------
    # GO analysis
    # --------------------------------------------------------

    print("\nAnalyzing GO convergence...")

    go, go_summary, go_shared, go_matrix = analyze_go(go_raw)

    # Namespace-specific shared terms.
    go_shared_bp = go_shared[
        go_shared["GO_Namespace"] == "biological_process"
    ].copy()

    go_shared_mf = go_shared[
        go_shared["GO_Namespace"] == "molecular_function"
    ].copy()

    go_shared_cc = go_shared[
        go_shared["GO_Namespace"] == "cellular_component"
    ].copy()

    # --------------------------------------------------------
    # KEGG analysis
    # --------------------------------------------------------

    print("Analyzing KEGG convergence...")

    kegg, kegg_summary, kegg_shared = analyze_pathways(
        kegg_raw,
        "KEGG"
    )

    # --------------------------------------------------------
    # Reactome analysis
    # --------------------------------------------------------

    print("Analyzing Reactome convergence...")

    reactome, reactome_summary, reactome_shared = analyze_pathways(
        reactome_raw,
        "Reactome"
    )

    # --------------------------------------------------------
    # Cross-database convergence
    # --------------------------------------------------------

    print("Building cross-database convergence table...")

    go_cross = go_shared[
        [
            "GO_ID",
            "GO_Name",
            "GO_Namespace",
            "Candidate_Gene_Count",
            "Candidate_Genes",
        ]
    ].copy()

    go_cross.insert(0, "Database", "GO")
    go_cross = go_cross.rename(
        columns={
            "GO_ID": "Term_ID",
            "GO_Name": "Term_Name",
            "GO_Namespace": "Term_Class",
        }
    )

    kegg_cross = kegg_shared[
        [
            "KEGG_Pathway_ID",
            "KEGG_Pathway_Name",
            "Candidate_Gene_Count",
            "Candidate_Genes",
        ]
    ].copy()

    kegg_cross.insert(0, "Database", "KEGG")
    kegg_cross["Term_Class"] = "pathway"
    kegg_cross = kegg_cross.rename(
        columns={
            "KEGG_Pathway_ID": "Term_ID",
            "KEGG_Pathway_Name": "Term_Name",
        }
    )

    reactome_cross = reactome_shared[
        [
            "Reactome_Pathway_ID",
            "Reactome_Pathway_Name",
            "Candidate_Gene_Count",
            "Candidate_Genes",
        ]
    ].copy()

    reactome_cross.insert(0, "Database", "Reactome")
    reactome_cross["Term_Class"] = "pathway"
    reactome_cross = reactome_cross.rename(
        columns={
            "Reactome_Pathway_ID": "Term_ID",
            "Reactome_Pathway_Name": "Term_Name",
        }
    )

    cross_database = pd.concat(
        [go_cross, kegg_cross, reactome_cross],
        ignore_index=True,
    )

    # --------------------------------------------------------
    # Candidate gene functional participation
    # --------------------------------------------------------

    all_gene_counts = (
        pd.DataFrame({"Candidate_Gene": sorted(EXPECTED_GENES)})
    )

    go_gene_counts = (
        go.groupby("Candidate_Gene")
        .size()
        .reset_index(name="GO_Association_Count")
    )

    kegg_gene_counts = (
        kegg.groupby("Candidate_Gene")
        .size()
        .reset_index(name="KEGG_Pathway_Association_Count")
    )

    reactome_gene_counts = (
        reactome.groupby("Candidate_Gene")
        .size()
        .reset_index(name="Reactome_Pathway_Association_Count")
    )

    gene_summary = (
        all_gene_counts
        .merge(go_gene_counts, on="Candidate_Gene", how="left")
        .merge(kegg_gene_counts, on="Candidate_Gene", how="left")
        .merge(reactome_gene_counts, on="Candidate_Gene", how="left")
        .fillna(0)
    )

    for col in gene_summary.columns[1:]:
        gene_summary[col] = gene_summary[col].astype(int)

    # --------------------------------------------------------
    # QC
    # --------------------------------------------------------

    qc = []

    def add_qc(metric, observed, expected, status):
        qc.append(
            {
                "Metric": metric,
                "Observed": observed,
                "Expected": expected,
                "Status": status,
            }
        )

    all_observed_genes = set(
        go["Candidate_Gene"]
    ) | set(
        kegg["Candidate_Gene"]
    ) | set(
        reactome["Candidate_Gene"]
    )

    add_qc(
        "Expected candidate genes",
        len(EXPECTED_GENES),
        7,
        "PASS" if len(EXPECTED_GENES) == 7 else "FAIL",
    )

    add_qc(
        "Candidate genes represented across convergence datasets",
        len(all_observed_genes),
        7,
        "PASS" if len(all_observed_genes) == 7 else "REVIEW",
    )

    add_qc(
        "GO association records",
        len(go),
        191,
        "PASS" if len(go) == 191 else "REVIEW",
    )

    add_qc(
        "Unique GO terms",
        go["GO_ID"].nunique(),
        159,
        "PASS" if go["GO_ID"].nunique() == 159 else "REVIEW",
    )

    add_qc(
        "KEGG association records",
        len(kegg),
        61,
        "PASS" if len(kegg) == 61 else "REVIEW",
    )

    add_qc(
        "Unique KEGG pathways",
        kegg["KEGG_Pathway_ID"].nunique(),
        44,
        "PASS" if kegg["KEGG_Pathway_ID"].nunique() == 44 else "REVIEW",
    )

    add_qc(
        "Reactome association records",
        len(reactome),
        65,
        "PASS" if len(reactome) == 65 else "REVIEW",
    )

    add_qc(
        "Unique Reactome pathways",
        reactome["Reactome_Pathway_ID"].nunique(),
        50,
        "PASS" if reactome["Reactome_Pathway_ID"].nunique() == 50 else "REVIEW",
    )

    add_qc(
        "GO duplicate records after deduplication",
        int(go.duplicated().sum()),
        0,
        "PASS" if go.duplicated().sum() == 0 else "FAIL",
    )

    add_qc(
        "KEGG duplicate records after deduplication",
        int(kegg.duplicated().sum()),
        0,
        "PASS" if kegg.duplicated().sum() == 0 else "FAIL",
    )

    add_qc(
        "Reactome duplicate records after deduplication",
        int(reactome.duplicated().sum()),
        0,
        "PASS" if reactome.duplicated().sum() == 0 else "FAIL",
    )

    # --------------------------------------------------------
    # Save outputs
    # --------------------------------------------------------

    go.to_csv(
        OUTPUT_DIR / "go_convergence_source.csv",
        index=False,
    )

    go_summary.to_csv(
        OUTPUT_DIR / "go_convergence_summary.csv",
        index=False,
    )

    go_shared.to_csv(
        OUTPUT_DIR / "go_shared_terms.csv",
        index=False,
    )

    go_shared_bp.to_csv(
        OUTPUT_DIR / "go_shared_biological_process.csv",
        index=False,
    )

    go_shared_mf.to_csv(
        OUTPUT_DIR / "go_shared_molecular_function.csv",
        index=False,
    )

    go_shared_cc.to_csv(
        OUTPUT_DIR / "go_shared_cellular_component.csv",
        index=False,
    )

    go_matrix.to_csv(
        OUTPUT_DIR / "go_candidate_gene_matrix.csv",
        index=False,
    )

    kegg.to_csv(
        OUTPUT_DIR / "kegg_convergence_source.csv",
        index=False,
    )

    kegg_summary.to_csv(
        OUTPUT_DIR / "kegg_convergence_summary.csv",
        index=False,
    )

    kegg_shared.to_csv(
        OUTPUT_DIR / "kegg_shared_pathways.csv",
        index=False,
    )

    reactome.to_csv(
        OUTPUT_DIR / "reactome_convergence_source.csv",
        index=False,
    )

    reactome_summary.to_csv(
        OUTPUT_DIR / "reactome_convergence_summary.csv",
        index=False,
    )

    reactome_shared.to_csv(
        OUTPUT_DIR / "reactome_shared_pathways.csv",
        index=False,
    )

    cross_database.to_csv(
        OUTPUT_DIR / "cross_database_shared_terms.csv",
        index=False,
    )

    gene_summary.to_csv(
        OUTPUT_DIR / "candidate_gene_functional_participation_summary.csv",
        index=False,
    )

    pd.DataFrame(qc).to_csv(
        QC_DIR / "functional_convergence_qc.csv",
        index=False,
    )

    # --------------------------------------------------------
    # Console summary
    # --------------------------------------------------------

    print("\n" + "=" * 70)
    print("FUNCTIONAL CONVERGENCE SUMMARY")
    print("=" * 70)

    print(f"\nGO unique terms: {go['GO_ID'].nunique()}")
    print(f"Shared GO terms (>=2 genes): {len(go_shared)}")
    print(f"  Biological Process: {len(go_shared_bp)}")
    print(f"  Molecular Function: {len(go_shared_mf)}")
    print(f"  Cellular Component: {len(go_shared_cc)}")

    print(f"\nKEGG unique pathways: {kegg['KEGG_Pathway_ID'].nunique()}")
    print(f"Shared KEGG pathways (>=2 genes): {len(kegg_shared)}")

    print(
        f"\nReactome unique pathways: "
        f"{reactome['Reactome_Pathway_ID'].nunique()}"
    )
    print(
        f"Shared Reactome pathways (>=2 genes): "
        f"{len(reactome_shared)}"
    )

    print(
        f"\nCross-database shared terms/pathways: "
        f"{len(cross_database)}"
    )

    print("\nCandidate gene participation:")
    print(gene_summary.to_string(index=False))

    print("\nQC:")
    print(pd.DataFrame(qc).to_string(index=False))

    print("\nOutputs written to:")
    print(OUTPUT_DIR)
    print(QC_DIR)

    print("\nNo statistical enrichment test was performed.")
    print("No candidate gene ranking was performed.")
    print("\nAnalysis completed successfully.")


if __name__ == "__main__":
    main()
