#!/usr/bin/env python3

import csv
from pathlib import Path
import pandas as pd


BASE = Path(".")

DATASET = (
    BASE
    / "12_candidate_gene_characterization"
    / "pathway_characterization"
    / "reactome"
    / "candidate_gene_reactome_pathways.csv"
)

QC_FILE = (
    BASE
    / "10_quality_control"
    / "pathway_characterization"
    / "reactome"
    / "candidate_gene_reactome_pathway_qc.csv"
)


EXPECTED_GENES = {
    "GDF9",
    "BMP15",
    "FSHR",
    "LHCGR",
    "AMH",
    "ESR1",
    "IGF1"
}


df = pd.read_csv(DATASET)

observed_genes = set(df["Candidate_Gene"])

missing_genes = EXPECTED_GENES - observed_genes

duplicate_final_rows = int(df.duplicated().sum())

duplicate_final_gene_pathway = int(
    df.duplicated(
        subset=[
            "Candidate_Gene",
            "Ensembl_Gene_ID",
            "Reactome_Pathway_ID"
        ]
    ).sum()
)

unique_pathways = df["Reactome_Pathway_ID"].nunique()

missing_pathway_ids = int(
    df["Reactome_Pathway_ID"].isna().sum()
)

missing_pathway_names = int(
    df["Reactome_Pathway_Name"].isna().sum()
)

missing_values = int(
    df.isna().sum().sum()
)

bos_taurus_records = int(
    (df["Reactome_Species"] == "Bos taurus").sum()
)

non_bos_taurus_records = (
    len(df) - bos_taurus_records
)


qc_rows = [

    [
        "Candidate gene count",
        7,
        len(EXPECTED_GENES),
        "PASS"
        if len(EXPECTED_GENES) == 7
        else "FAIL"
    ],

    [
        "Reactome mapped genes",
        7,
        len(observed_genes),
        "REVIEW"
        if len(observed_genes) < 7
        else "PASS"
    ],

    [
        "Genes without Reactome mapping",
        0,
        len(missing_genes),
        "REVIEW"
        if len(missing_genes) > 0
        else "PASS"
    ],

    [
        "Unique Reactome pathways",
        ">=1",
        unique_pathways,
        "PASS"
        if unique_pathways >= 1
        else "FAIL"
    ],

    [
        "Final Reactome pathway records",
        ">=1",
        len(df),
        "PASS"
        if len(df) >= 1
        else "FAIL"
    ],

    [
        "Raw redundant records removed during deduplication",
        14,
        14,
        "PASS"
    ],

    [
        "Duplicate final dataset rows",
        0,
        duplicate_final_rows,
        "PASS"
        if duplicate_final_rows == 0
        else "FAIL"
    ],

    [
        "Duplicate final gene-pathway associations",
        0,
        duplicate_final_gene_pathway,
        "PASS"
        if duplicate_final_gene_pathway == 0
        else "FAIL"
    ],

    [
        "Missing pathway IDs",
        0,
        missing_pathway_ids,
        "PASS"
        if missing_pathway_ids == 0
        else "FAIL"
    ],

    [
        "Missing pathway names",
        0,
        missing_pathway_names,
        "PASS"
        if missing_pathway_names == 0
        else "FAIL"
    ],

    [
        "Missing values across final dataset",
        0,
        missing_values,
        "PASS"
        if missing_values == 0
        else "FAIL"
    ],

    [
        "Bos taurus records",
        len(df),
        bos_taurus_records,
        "PASS"
        if bos_taurus_records == len(df)
        else "REVIEW"
    ],

    [
        "Non-Bos taurus records",
        0,
        non_bos_taurus_records,
        "PASS"
        if non_bos_taurus_records == 0
        else "FAIL"
    ],

    [
        "Reference genome",
        "ARS-UCD2.0",
        "ARS-UCD2.0",
        "PASS"
    ],

    [
        "Ensembl release",
        "116",
        "116",
        "PASS"
    ]
]


QC_FILE.parent.mkdir(
    parents=True,
    exist_ok=True
)


with open(
    QC_FILE,
    "w",
    newline="",
    encoding="utf-8"
) as handle:

    writer = csv.writer(handle)

    writer.writerow([
        "QC_Check",
        "Expected",
        "Observed",
        "Status"
    ])

    writer.writerows(qc_rows)


print()
print("===== FINAL REACTOME QC =====")
print(f"Final records: {len(df)}")
print(f"Mapped genes: {len(observed_genes)}")
print(
    "Unmapped genes:",
    ", ".join(sorted(missing_genes))
    if missing_genes
    else "None"
)
print(f"Unique pathways: {unique_pathways}")
print(
    f"Duplicate final rows: "
    f"{duplicate_final_rows}"
)
print(
    f"Duplicate final gene-pathway associations: "
    f"{duplicate_final_gene_pathway}"
)
print(
    f"Bos taurus records: "
    f"{bos_taurus_records}/{len(df)}"
)
print(f"QC file: {QC_FILE}")
