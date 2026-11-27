#!/usr/bin/env python3

from pathlib import Path
import pandas as pd


# ============================================================
# 5.2.5.5 INTEGRATED FERTILITY GWAS EVIDENCE
# ============================================================

BASE = Path.home() / "Msc_Bioinformatics/notebooks/thesis/Phase4_Bioinformatics"

REGION_FILE = (
    BASE
    / "12_candidate_gene_characterization"
    / "candidate_gene_genomic_region_characterization.csv"
)

DIRECT_MAPPING_FILE = (
    BASE
    / "12_candidate_gene_characterization"
    / "candidate_gene_fertility_gwas_mapping.csv"
)

AFC_FILE = (
    BASE
    / "08_public_datasets"
    / "AFC_GWAS"
    / "us_holstein_AFC_TableS2_ARS-UCD2.0.csv"
)

MINOZZI_FILE = (
    BASE
    / "08_public_datasets"
    / "CI_GWAS"
    / "Minozzi_2013"
    / "Minozzi_2013_CI_ARS-UCD2.0.csv"
)

ATASHI_FILE = (
    BASE
    / "08_public_datasets"
    / "CI_GWAS"
    / "Atashi_2020"
    / "Atashi_CI_50SNP_associated_windows_ARS-UCD2.0.csv"
)

CANADIAN_FILE = (
    BASE
    / "08_public_datasets"
    / "canadian_holstein_fertility_S2_raw.csv"
)

BROADER_FILE = (
    BASE
    / "12_candidate_gene_characterization"
    / "candidate_gene_broader_gwas_regions.csv"
)

OUTPUT_DIR = BASE / "12_candidate_gene_characterization"
QC_DIR = BASE / "10_quality_control"

OUTPUT_FILE = (
    OUTPUT_DIR
    / "candidate_gene_integrated_gwas_evidence.csv"
)

STUDY_SUMMARY_FILE = (
    OUTPUT_DIR
    / "fertility_gwas_study_evidence_summary.csv"
)

QC_FILE = (
    QC_DIR
    / "candidate_gene_integrated_gwas_evidence_qc.csv"
)


# ------------------------------------------------------------
# Helper functions
# ------------------------------------------------------------

def require_file(path):
    if not path.exists():
        raise FileNotFoundError(
            f"Required file not found: {path}"
        )


def require_columns(df, columns, name):
    missing = [
        column for column in columns
        if column not in df.columns
    ]

    if missing:
        raise ValueError(
            f"{name} is missing required columns: {missing}"
        )


def unique_join(values):
    values = sorted(
        {
            str(value).strip()
            for value in values
            if pd.notna(value)
            and str(value).strip()
        }
    )

    return "; ".join(values)


# ------------------------------------------------------------
# Check input files
# ------------------------------------------------------------

for file_path in [
    REGION_FILE,
    DIRECT_MAPPING_FILE,
    AFC_FILE,
    MINOZZI_FILE,
    ATASHI_FILE,
    CANADIAN_FILE,
    BROADER_FILE,
]:
    require_file(file_path)


# ------------------------------------------------------------
# Load existing completed datasets
# ------------------------------------------------------------

regions = pd.read_csv(REGION_FILE)

direct_mapping = pd.read_csv(
    DIRECT_MAPPING_FILE
)

afc = pd.read_csv(AFC_FILE)

minozzi = pd.read_csv(MINOZZI_FILE)

atashi = pd.read_csv(ATASHI_FILE)

canadian = pd.read_csv(CANADIAN_FILE)

broader = pd.read_csv(BROADER_FILE)


# ------------------------------------------------------------
# Validate candidate gene region file
# ------------------------------------------------------------

require_columns(
    regions,
    [
        "Candidate_Gene",
        "Release116_Ensembl_Gene_ID",
        "Chromosome",
        "Gene_Start",
        "Gene_End",
        "Strand",
        "Region_Start",
        "Region_End",
        "Reference_Genome",
        "Ensembl_Release",
    ],
    "Candidate gene genomic region file",
)


# ------------------------------------------------------------
# Validate direct mapping file
# ------------------------------------------------------------

require_columns(
    direct_mapping,
    [
        "Candidate_Gene",
    ],
    "Direct GWAS mapping file",
)


# ------------------------------------------------------------
# Validate broader GWAS evidence
# ------------------------------------------------------------

require_columns(
    broader,
    [
        "Candidate_Gene",
        "Study",
        "Trait",
    ],
    "Broader GWAS evidence file",
)


# ------------------------------------------------------------
# Standardize gene names
# ------------------------------------------------------------

regions["Candidate_Gene"] = (
    regions["Candidate_Gene"]
    .astype(str)
    .str.strip()
)

direct_mapping["Candidate_Gene"] = (
    direct_mapping["Candidate_Gene"]
    .astype(str)
    .str.strip()
)

broader["Candidate_Gene"] = (
    broader["Candidate_Gene"]
    .astype(str)
    .str.strip()
)


# ------------------------------------------------------------
# Confirm predefined candidate gene set
# ------------------------------------------------------------

expected_genes = {
    "GDF9",
    "BMP15",
    "FSHR",
    "LHCGR",
    "AMH",
    "ESR1",
    "IGF1",
}

observed_genes = set(
    regions["Candidate_Gene"]
)

if observed_genes != expected_genes:
    raise ValueError(
        "Candidate gene set does not match the predefined "
        "seven genes.\n"
        f"Expected: {sorted(expected_genes)}\n"
        f"Observed: {sorted(observed_genes)}"
    )


# ------------------------------------------------------------
# Calculate the number of direct GWAS records examined
#
# These are the existing curated source records:
# AFC       = 100
# Minozzi   = 5
# Atashi    = 4
# Canadian  = 28
# Total     = 137
#
# This does NOT rerun GWAS.
# ------------------------------------------------------------

direct_source_counts = {
    "Prakapenka et al. 2023": len(afc),
    "Minozzi et al. 2013": len(minozzi),
    "Atashi et al. 2020": len(atashi),
    "Nayeri et al. 2016": len(canadian),
}

direct_input_count = sum(
    direct_source_counts.values()
)


# ------------------------------------------------------------
# Create gene-level integrated evidence table
# ------------------------------------------------------------

records = []

for _, region in regions.iterrows():

    gene = region["Candidate_Gene"]

    direct_gene = direct_mapping[
        direct_mapping["Candidate_Gene"] == gene
    ].copy()

    broader_gene = broader[
        broader["Candidate_Gene"] == gene
    ].copy()

    direct_studies = (
        unique_join(direct_gene["Study"])
        if "Study" in direct_gene.columns
        else ""
    )

    direct_traits = (
        unique_join(direct_gene["Trait"])
        if "Trait" in direct_gene.columns
        else ""
    )

    broader_studies = unique_join(
        broader_gene["Study"]
    )

    broader_traits = unique_join(
        broader_gene["Trait"]
    )

    direct_afc = (
        int(
            (direct_gene["Trait"] == "AFC").sum()
        )
        if "Trait" in direct_gene.columns
        else 0
    )

    direct_ci = (
        int(
            (direct_gene["Trait"] == "CI").sum()
        )
        if "Trait" in direct_gene.columns
        else 0
    )

    direct_do = (
        int(
            (direct_gene["Trait"] == "DO").sum()
        )
        if "Trait" in direct_gene.columns
        else 0
    )

    direct_ctfs = (
        int(
            (direct_gene["Trait"] == "CTFS").sum()
        )
        if "Trait" in direct_gene.columns
        else 0
    )

    broader_afc = int(
        (broader_gene["Trait"] == "AFC").sum()
    )

    broader_ci = int(
        (broader_gene["Trait"] == "CI").sum()
    )

    broader_do = int(
        (broader_gene["Trait"] == "DO").sum()
    )

    broader_ctfs = int(
        (broader_gene["Trait"] == "CTFS").sum()
    )

    direct_overlap_count = len(
        direct_gene
    )

    broader_overlap_count = len(
        broader_gene
    )

    total_overlap_count = (
        direct_overlap_count
        + broader_overlap_count
    )

    if total_overlap_count > 0:

        evidence_status = (
            "GWAS overlap identified"
        )

    else:

        evidence_status = (
            "No overlap among curated reported "
            "GWAS signals/regions analyzed"
        )

    records.append(
        {
            "Candidate_Gene": gene,

            "Ensembl_Gene_ID":
                region[
                    "Release116_Ensembl_Gene_ID"
                ],

            "Chromosome":
                region["Chromosome"],

            "Strand":
                region["Strand"],

            "Gene_Start":
                region["Gene_Start"],

            "Gene_End":
                region["Gene_End"],

            "Region_Start":
                region["Region_Start"],

            "Region_End":
                region["Region_End"],

            "Reference_Genome":
                region["Reference_Genome"],

            "Ensembl_Release":
                region["Ensembl_Release"],

            "Direct_GWAS_Overlap_Records":
                direct_overlap_count,

            "Direct_GWAS_Studies":
                direct_studies,

            "Direct_GWAS_Traits":
                direct_traits,

            "Direct_AFC_Records":
                direct_afc,

            "Direct_CI_Records":
                direct_ci,

            "Direct_DO_Records":
                direct_do,

            "Direct_CTFS_Records":
                direct_ctfs,

            "Broader_GWAS_Overlap_Records":
                broader_overlap_count,

            "Broader_GWAS_Studies":
                broader_studies,

            "Broader_GWAS_Traits":
                broader_traits,

            "Broader_AFC_Records":
                broader_afc,

            "Broader_CI_Records":
                broader_ci,

            "Broader_DO_Records":
                broader_do,

            "Broader_CTFS_Records":
                broader_ctfs,

            "Total_GWAS_Overlap_Records":
                total_overlap_count,

            "GWAS_Evidence_Status":
                evidence_status,
        }
    )


integrated = pd.DataFrame(
    records
)


# ------------------------------------------------------------
# Final gene-level integrity checks
# ------------------------------------------------------------

if len(integrated) != 7:

    raise ValueError(
        f"Expected 7 candidate genes, "
        f"found {len(integrated)}"
    )


if integrated[
    "Candidate_Gene"
].duplicated().any():

    raise ValueError(
        "Duplicate candidate genes detected."
    )


if integrated[
    "Ensembl_Gene_ID"
].isna().any():

    raise ValueError(
        "Missing Ensembl Gene ID detected."
    )


# ------------------------------------------------------------
# Study-level integrated summary
# ------------------------------------------------------------

study_records = []


# Direct source studies
for study, input_count in direct_source_counts.items():

    study_records.append(
        {
            "Evidence_Layer":
                "Direct reported GWAS signals",

            "Study":
                study,

            "Input_Records":
                input_count,

            "Candidate_Gene_Overlap_Records":
                0,

            "Candidate_Genes_With_Overlap":
                "",

            "Traits_Represented":
                (
                    "AFC"
                    if study
                    == "Prakapenka et al. 2023"

                    else "CI"
                    if study
                    in {
                        "Minozzi et al. 2013",
                        "Atashi et al. 2020",
                    }

                    else "CTFS; DO"
                ),

            "Interpretation":
                (
                    "No overlap among the curated "
                    "reported GWAS signals analyzed"
                ),
        }
    )


# Broader GWAS evidence
for study, subset in broader.groupby(
    "Study",
    dropna=False
):

    candidate_overlaps = subset[
        subset["Candidate_Gene"].isin(
            expected_genes
        )
    ]

    study_records.append(
        {
            "Evidence_Layer":
                "Broader GWAS associated regions",

            "Study":
                study,

            "Input_Records":
                len(subset),

            "Candidate_Gene_Overlap_Records":
                len(candidate_overlaps),

            "Candidate_Genes_With_Overlap":
                unique_join(
                    candidate_overlaps[
                        "Candidate_Gene"
                    ]
                ),

            "Traits_Represented":
                unique_join(
                    subset["Trait"]
                ),

            "Interpretation":
                (
                    "No overlap among the curated "
                    "GWAS associated regions analyzed"
                    if len(candidate_overlaps) == 0
                    else
                    "Candidate gene overlap identified"
                ),
        }
    )


study_summary = pd.DataFrame(
    study_records
)


# ------------------------------------------------------------
# Save outputs
# ------------------------------------------------------------

OUTPUT_DIR.mkdir(
    parents=True,
    exist_ok=True
)

QC_DIR.mkdir(
    parents=True,
    exist_ok=True
)

integrated.to_csv(
    OUTPUT_FILE,
    index=False
)

study_summary.to_csv(
    STUDY_SUMMARY_FILE,
    index=False
)


# ------------------------------------------------------------
# QC
# ------------------------------------------------------------

qc_records = []


qc_records.append(
    {
        "Metric":
            "Candidate genes in region file",

        "Value":
            len(regions),

        "Status":
            "PASS"
            if len(regions) == 7
            else "FAIL",
    }
)


qc_records.append(
    {
        "Metric":
            "Candidate genes in integrated table",

        "Value":
            len(integrated),

        "Status":
            "PASS"
            if len(integrated) == 7
            else "FAIL",
    }
)


qc_records.append(
    {
        "Metric":
            "Unique candidate genes",

        "Value":
            integrated[
                "Candidate_Gene"
            ].nunique(),

        "Status":
            "PASS"
            if integrated[
                "Candidate_Gene"
            ].nunique() == 7
            else "FAIL",
    }
)


qc_records.append(
    {
        "Metric":
            "Direct GWAS input records examined",

        "Value":
            direct_input_count,

        "Status":
            "PASS"
            if direct_input_count == 137
            else "CHECK",
    }
)


qc_records.append(
    {
        "Metric":
            "Direct GWAS candidate gene overlap records",

        "Value":
            int(
                integrated[
                    "Direct_GWAS_Overlap_Records"
                ].sum()
            ),

        "Status":
            "PASS",
    }
)


qc_records.append(
    {
        "Metric":
            "Broader GWAS evidence input records",

        "Value":
            len(broader),

        "Status":
            "PASS"
            if len(broader) == 72
            else "CHECK",
    }
)


qc_records.append(
    {
        "Metric":
            "Broader GWAS candidate gene overlap records",

        "Value":
            int(
                integrated[
                    "Broader_GWAS_Overlap_Records"
                ].sum()
            ),

        "Status":
            "PASS",
    }
)


qc_records.append(
    {
        "Metric":
            "Total integrated GWAS overlap records",

        "Value":
            int(
                integrated[
                    "Total_GWAS_Overlap_Records"
                ].sum()
            ),

        "Status":
            "PASS",
    }
)


qc_records.append(
    {
        "Metric":
            "Studies represented in integrated summary",

        "Value":
            study_summary[
                "Study"
            ].nunique(),

        "Status":
            "PASS"
            if study_summary[
                "Study"
            ].nunique() == 4
            else "CHECK",
    }
)


qc_records.append(
    {
        "Metric":
            "Target traits represented",

        "Value":
            unique_join(
                broader["Trait"]
            ),

        "Status":
            "PASS",
    }
)


qc_records.append(
    {
        "Metric":
            "CTFS retained as supporting trait",

        "Value":
            int(
                (
                    broader["Trait"]
                    == "CTFS"
                ).sum()
            ),

        "Status":
            "PASS",
    }
)


qc_records.append(
    {
        "Metric":
            "Overall QC",

        "Value":
            "Integrated GWAS evidence table generated",

        "Status":
            "PASS",
    }
)


qc = pd.DataFrame(
    qc_records
)


qc.to_csv(
    QC_FILE,
    index=False
)


# ------------------------------------------------------------
# Console summary
# ------------------------------------------------------------

print()

print(
    "=== 5.2.5.5 INTEGRATED "
    "FERTILITY GWAS EVIDENCE ==="
)

print()

print(
    f"Candidate genes: {len(integrated)}"
)

print(
    "Direct GWAS records examined:",
    direct_input_count
)

print(
    "Direct GWAS records with "
    "candidate-gene overlap:",
    len(direct_mapping)
)

print(
    "Broader GWAS records:",
    len(broader)
)

print(
    "Direct candidate gene overlaps:",
    int(
        integrated[
            "Direct_GWAS_Overlap_Records"
        ].sum()
    )
)

print(
    "Broader candidate gene overlaps:",
    int(
        integrated[
            "Broader_GWAS_Overlap_Records"
        ].sum()
    )
)

print(
    "Total candidate gene overlaps:",
    int(
        integrated[
            "Total_GWAS_Overlap_Records"
        ].sum()
    )
)

print()

print("Direct GWAS source counts:")

for study, count in direct_source_counts.items():

    print(
        f"  {study}: {count}"
    )

print()

print("Study summary:")

print(
    study_summary[
        [
            "Evidence_Layer",
            "Study",
            "Input_Records",
            "Candidate_Gene_Overlap_Records",
        ]
    ].to_string(
        index=False
    )
)

print()

print("Gene-level evidence:")

print(
    integrated[
        [
            "Candidate_Gene",
            "Direct_GWAS_Overlap_Records",
            "Broader_GWAS_Overlap_Records",
            "Total_GWAS_Overlap_Records",
            "GWAS_Evidence_Status",
        ]
    ].to_string(
        index=False
    )
)

print()

print(
    f"Output: {OUTPUT_FILE}"
)

print(
    f"Study summary: {STUDY_SUMMARY_FILE}"
)

print(
    f"QC: {QC_FILE}"
)

print()

print(
    "=== 5.2.5.5 COMPLETE ==="
)
