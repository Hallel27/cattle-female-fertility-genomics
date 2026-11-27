#!/usr/bin/env python3
import ast

import json
from pathlib import Path
import pandas as pd


# ============================================================
# PHASE 8 — PREPARE CANDIDATE-LEVEL SYSTEMATIC REVIEW EVIDENCE
# ============================================================
#
# Purpose:
# Recover the validated Phase 3 verified_gene_trait object from
# the systematic review notebook and create a permanent,
# reproducible candidate-level evidence object for Phase 8.
#
# This script does NOT perform scoring or prioritisation.
# CTFS is deliberately excluded from the Phase 8 integration
# object. Only AFC, CI and DO are retained.
# ============================================================


# ------------------------------------------------------------
# Paths
# ------------------------------------------------------------

PROJECT_ROOT = Path.home() / "Msc_Bioinformatics" / "notebooks" / "thesis"

NOTEBOOK = PROJECT_ROOT / "systematic_Review_Data_Audit_new.ipynb"

OUTPUT_DIR = (
    PROJECT_ROOT
    / "Phase4_Bioinformatics"
    / "12_candidate_gene_characterization"
    / "phase8_candidate_level_evidence"
)

OUTPUT_DIR.mkdir(parents=True, exist_ok=True)


# ------------------------------------------------------------
# Fixed a priori candidate genes
# ------------------------------------------------------------

CANDIDATE_GENES = [
    "GDF9",
    "BMP15",
    "FSHR",
    "LHCGR",
    "AMH",
    "ESR1",
    "IGF1",
]

TARGET_TRAITS = ["AFC", "CI", "DO"]


# ------------------------------------------------------------
# Load notebook
# ------------------------------------------------------------

if not NOTEBOOK.exists():
    raise FileNotFoundError(
        f"Systematic review notebook not found:\n{NOTEBOOK}"
    )

with open(NOTEBOOK, "r", encoding="utf-8") as handle:
    notebook = json.load(handle)


# ------------------------------------------------------------
# Recover candidate evidence from the documented Phase 3 construction cells
# ------------------------------------------------------------
#
# The earlier restoration-cell approach was incomplete because that
# restoration object did not reproduce the full accumulated
# verified_gene_trait workflow.
#
# We therefore recover the candidate records directly from the
# documented notebook construction cells:
#
#   Cell 231  — Study 35: FSHR/LHCGR AFC and CI
#   Cell 252  — Study 173: IGF-I AFC/CI/DO
#   Cell 262  — Batch 2, including Study 29 IGF1 CI
#   Cell 297  — Batch 9, including Study 81 LHCGR CI
#
# The records are extracted from the saved notebook source.
# No candidate evidence is manually entered here.
# ------------------------------------------------------------

print("=" * 75)
print("PHASE 8 — CANDIDATE-LEVEL SYSTEMATIC REVIEW EVIDENCE")
print("=" * 75)
print()
print("Source notebook:")
print(NOTEBOOK)

TARGET_CELLS = [231, 252, 262, 297]

recovered_records = []

for cell_index in TARGET_CELLS:

    source = "".join(
        notebook["cells"][cell_index].get("source", [])
    )

    tree = ast.parse(source)

    for node in ast.walk(tree):

        if not isinstance(node, ast.Call):
            continue

        if not isinstance(node.func, ast.Attribute):
            continue

        if node.func.attr != "DataFrame":
            continue

        if not node.args:
            continue

        try:
            data = ast.literal_eval(node.args[0])
        except Exception:
            continue

        columns = None

        for keyword in node.keywords:

            if keyword.arg == "columns":

                try:
                    columns = ast.literal_eval(keyword.value)
                except Exception:
                    columns = None

        if not isinstance(data, list):
            continue

        # Most relevant cells contain an explicit column list.
        # Cell 252 instead uses columns=verified_gene_trait.columns.
        # Its documented structure is:
        # Study ID, Author, Gene Symbol, Trait, Mapping Source, Mapping Status.
        if isinstance(columns, list):

            for row in data:

                if not isinstance(row, (list, tuple)):
                    continue

                values = dict(zip(columns, row))

                gene = str(
                    values.get("Gene Symbol", "")
                ).strip()

                trait = str(
                    values.get("Trait", "")
                ).strip()

                if gene == "IGF-I":
                    candidate_gene = "IGF1"
                else:
                    candidate_gene = gene

                if (
                    candidate_gene in CANDIDATE_GENES
                    and trait in TARGET_TRAITS
                ):

                    recovered_records.append(
                        {
                            "Study ID": values.get("Study ID"),
                            "Author": values.get("Author"),
                            "Gene Symbol": gene,
                            "Candidate Gene": candidate_gene,
                            "Trait": trait,
                            "Mapping Source": values.get(
                                "Mapping Source"
                            ),
                            "Mapping Status": values.get(
                                "Mapping Status"
                            ),
                            "Source Cell": cell_index,
                        }
                    )

        elif cell_index == 252:

            # Cell 252 explicitly documents the six Study 173
            # rows using verified_gene_trait.columns.
            # Recover only the candidate-gene rows from that
            # source cell; GH rows are not candidate genes.

            for row in data:

                if not isinstance(row, (list, tuple)):
                    continue

                if len(row) < 6:
                    continue

                study_id, author, gene, trait, mapping_source, mapping_status = row[:6]

                gene = str(gene).strip()
                trait = str(trait).strip()

                candidate_gene = (
                    "IGF1" if gene == "IGF-I" else gene
                )

                if (
                    candidate_gene in CANDIDATE_GENES
                    and trait in TARGET_TRAITS
                ):

                    recovered_records.append(
                        {
                            "Study ID": study_id,
                            "Author": author,
                            "Gene Symbol": gene,
                            "Candidate Gene": candidate_gene,
                            "Trait": trait,
                            "Mapping Source": mapping_source,
                            "Mapping Status": mapping_status,
                            "Source Cell": cell_index,
                        }
                    )

            gene = str(
                values.get("Gene Symbol", "")
            ).strip()

            trait = str(
                values.get("Trait", "")
            ).strip()

            if gene == "IGF-I":
                candidate_gene = "IGF1"
            else:
                candidate_gene = gene

            if (
                candidate_gene in CANDIDATE_GENES
                and trait in TARGET_TRAITS
            ):

                recovered_records.append(
                    {
                        "Study ID": values.get("Study ID"),
                        "Author": values.get("Author"),
                        "Gene Symbol": gene,
                        "Candidate Gene": candidate_gene,
                        "Trait": trait,
                        "Mapping Source": values.get(
                            "Mapping Source"
                        ),
                        "Mapping Status": values.get(
                            "Mapping Status"
                        ),
                        "Source Cell": cell_index,
                    }
                )


if not recovered_records:

    raise RuntimeError(
        "No candidate-level AFC/CI/DO evidence was recovered "
        "from the documented Phase 3 construction cells."
    )


verified_gene_trait = pd.DataFrame(
    recovered_records
)


verified_gene_trait["Study ID"] = pd.to_numeric(
    verified_gene_trait["Study ID"],
    errors="coerce"
)


verified_gene_trait = verified_gene_trait.dropna(
    subset=["Study ID"]
).copy()


verified_gene_trait["Study ID"] = (
    verified_gene_trait["Study ID"].astype(int)
)


# Remove duplicate representations of the same evidence.
verified_gene_trait = (
    verified_gene_trait
    .drop_duplicates(
        subset=[
            "Study ID",
            "Candidate Gene",
            "Trait",
        ]
    )
    .reset_index(drop=True)
)


print()
print(
    "Recovered candidate evidence records:",
    len(verified_gene_trait)
)

print(
    "Recovered supporting studies:",
    verified_gene_trait["Study ID"].nunique()
)

print()
print(
    verified_gene_trait[
        [
            "Study ID",
            "Gene Symbol",
            "Candidate Gene",
            "Trait",
            "Source Cell",
        ]
    ].sort_values(
        [
            "Candidate Gene",
            "Study ID",
            "Trait",
        ]
    ).to_string(index=False)
)

# ------------------------------------------------------------
# Standardise candidate gene names
# ------------------------------------------------------------

verified_gene_trait["Candidate Gene"] = (
    verified_gene_trait["Gene Symbol"]
    .replace({"IGF-I": "IGF1"})
)


# ------------------------------------------------------------
# Restrict to the seven a priori candidates
# ------------------------------------------------------------

candidate_evidence = verified_gene_trait[
    verified_gene_trait["Candidate Gene"].isin(CANDIDATE_GENES)
].copy()


# ------------------------------------------------------------
# Restrict Phase 8 direct fertility evidence to AFC, CI, DO
# ------------------------------------------------------------
#
# CTFS is deliberately excluded here.
# Historical CTFS data remain upstream and are not modified.
# ------------------------------------------------------------

candidate_evidence = candidate_evidence[
    candidate_evidence["Trait"].isin(TARGET_TRAITS)
].copy()


# ------------------------------------------------------------
# Remove exact duplicate study-gene-trait records
# ------------------------------------------------------------

candidate_evidence = (
    candidate_evidence
    .drop_duplicates(
        subset=[
            "Study ID",
            "Candidate Gene",
            "Trait",
        ]
    )
    .sort_values(
        ["Candidate Gene", "Trait", "Study ID"]
    )
    .reset_index(drop=True)
)


# ------------------------------------------------------------
# Save detailed candidate-level evidence
# ------------------------------------------------------------

detailed_output = OUTPUT_DIR / "candidate_level_review_evidence.csv"

candidate_evidence[
    [
        "Study ID",
        "Author",
        "Gene Symbol",
        "Candidate Gene",
        "Trait",
        "Mapping Source",
        "Mapping Status",
    ]
].to_csv(detailed_output, index=False)


# ------------------------------------------------------------
# Create reusable candidate-level summary
# ------------------------------------------------------------

summary_rows = []

for gene in CANDIDATE_GENES:

    gene_data = candidate_evidence[
        candidate_evidence["Candidate Gene"] == gene
    ]

    afc_studies = gene_data.loc[
        gene_data["Trait"] == "AFC",
        "Study ID"
    ].nunique()

    ci_studies = gene_data.loc[
        gene_data["Trait"] == "CI",
        "Study ID"
    ].nunique()

    do_studies = gene_data.loc[
        gene_data["Trait"] == "DO",
        "Study ID"
    ].nunique()

    total_studies = gene_data["Study ID"].nunique()

    traits_present = [
        trait
        for trait in TARGET_TRAITS
        if trait in set(gene_data["Trait"])
    ]

    summary_rows.append(
        {
            "Candidate_Gene": gene,
            "Review_AFC_Studies": afc_studies,
            "Review_CI_Studies": ci_studies,
            "Review_DO_Studies": do_studies,
            "Review_Total_Studies": total_studies,
            "Review_Traits_Represented": ", ".join(traits_present),
            "Review_Evidence_Status": (
                "Evidence present"
                if total_studies > 0
                else "No eligible review evidence identified"
            ),
        }
    )


summary = pd.DataFrame(summary_rows)


# ------------------------------------------------------------
# Save summary
# ------------------------------------------------------------

summary_output = OUTPUT_DIR / "candidate_level_review_summary.csv"

summary.to_csv(summary_output, index=False)


# ------------------------------------------------------------
# QC
# ------------------------------------------------------------

qc_rows = []


def add_qc(check, observed, expected, status):
    qc_rows.append(
        {
            "QC_Check": check,
            "Observed": observed,
            "Expected": expected,
            "Status": status,
        }
    )


# Seven candidates represented
observed_genes = set(summary["Candidate_Gene"])
expected_genes = set(CANDIDATE_GENES)

add_qc(
    "Candidate gene count",
    len(observed_genes),
    len(CANDIDATE_GENES),
    "PASS" if observed_genes == expected_genes else "FAIL",
)


# One summary row per candidate
duplicate_summary_genes = summary[
    summary["Candidate_Gene"].duplicated(keep=False)
]

add_qc(
    "Duplicate candidate summary rows",
    len(duplicate_summary_genes),
    0,
    "PASS" if len(duplicate_summary_genes) == 0 else "FAIL",
)


# Only target traits retained
observed_traits = sorted(candidate_evidence["Trait"].unique())
unexpected_traits = [
    trait for trait in observed_traits
    if trait not in TARGET_TRAITS
]

add_qc(
    "Unexpected traits in Phase 8 review evidence",
    ", ".join(unexpected_traits) if unexpected_traits else "None",
    "None",
    "PASS" if not unexpected_traits else "FAIL",
)


# CTFS explicitly absent
ctfs_count = int(
    (candidate_evidence["Trait"].astype(str).str.upper() == "CTFS").sum()
)

add_qc(
    "CTFS records in Phase 8 review evidence",
    ctfs_count,
    0,
    "PASS" if ctfs_count == 0 else "FAIL",
)


# Missing candidate genes
missing_genes = sorted(
    expected_genes - observed_genes
)

add_qc(
    "Missing candidate genes",
    ", ".join(missing_genes) if missing_genes else "None",
    "None",
    "PASS" if not missing_genes else "FAIL",
)


# Duplicate study-gene-trait records
duplicate_records = candidate_evidence[
    candidate_evidence.duplicated(
        subset=[
            "Study ID",
            "Candidate Gene",
            "Trait",
        ],
        keep=False,
    )
]

add_qc(
    "Duplicate Study × Candidate × Trait records",
    len(duplicate_records),
    0,
    "PASS" if len(duplicate_records) == 0 else "FAIL",
)


# Missing required values
missing_required = int(
    candidate_evidence[
        [
            "Study ID",
            "Candidate Gene",
            "Trait",
        ]
    ].isna().any(axis=1).sum()
)

add_qc(
    "Records with missing Study ID/Candidate Gene/Trait",
    missing_required,
    0,
    "PASS" if missing_required == 0 else "FAIL",
)


# Summary consistency
summary_total = (
    summary["Review_Total_Studies"].sum()
)

expected_summary_total = sum(
    candidate_evidence.groupby("Candidate Gene")["Study ID"]
    .nunique()
)

add_qc(
    "Summary study-count consistency",
    summary_total,
    expected_summary_total,
    "PASS"
    if summary_total == expected_summary_total
    else "FAIL",
)


qc = pd.DataFrame(qc_rows)

qc_output = (
    OUTPUT_DIR / "candidate_level_review_evidence_qc.csv"
)

qc.to_csv(qc_output, index=False)


# ------------------------------------------------------------
# Final reporting
# ------------------------------------------------------------

print()
print("=" * 75)
print("CANDIDATE-LEVEL REVIEW EVIDENCE SUMMARY")
print("=" * 75)
print()
print(summary.to_string(index=False))

print()
print("=" * 75)
print("QC")
print("=" * 75)
print()
print(qc.to_string(index=False))

print()
print("=" * 75)
print("OUTPUT FILES")
print("=" * 75)
print()
print(detailed_output)
print(summary_output)
print(qc_output)

print()
print("=" * 75)

if (qc["Status"] == "PASS").all():
    print("PHASE 8 CANDIDATE-LEVEL REVIEW EVIDENCE QC — PASS")
else:
    print("PHASE 8 CANDIDATE-LEVEL REVIEW EVIDENCE QC — REVIEW REQUIRED")

print("=" * 75)
