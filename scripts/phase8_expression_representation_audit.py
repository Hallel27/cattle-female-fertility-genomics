#!/usr/bin/env python3

from pathlib import Path
import pandas as pd


# ============================================================
# Phase 8.9.7.8 — Expression Evidence Representation Audit
# ============================================================

BASE = Path(
    "."
)

INPUT = (
    BASE
    / "12_candidate_gene_characterization"
    / "GSE74076_candidate_genes_formal_expression_summary.csv"
)

OUTDIR = (
    BASE
    / "12_candidate_gene_characterization"
    / "phase8_expression_domain"
)

OUTDIR.mkdir(parents=True, exist_ok=True)

SUMMARY_OUT = OUTDIR / "phase8_expression_representation_summary.csv"
VARIABLE_OUT = OUTDIR / "phase8_expression_representation_variable_audit.csv"
QC_OUT = OUTDIR / "phase8_expression_representation_qc.csv"


EXPECTED_GENES = [
    "GDF9",
    "BMP15",
    "FSHR",
    "LHCGR",
    "AMH",
    "ESR1",
    "IGF1",
]

EXPECTED_COLUMNS = [
    "Candidate_Gene",
    "Current_Ensembl_Gene_ID",
    "Historical_Ensembl_Gene_ID",
    "logFC_Primary",
    "logCPM_Primary",
    "F_Primary",
    "PValue_Primary",
    "FDR_Primary",
    "logFC_Endometrium",
    "PValue_Endometrium",
    "FDR_Endometrium",
    "logFC_CorpusLuteum",
    "PValue_CorpusLuteum",
    "FDR_CorpusLuteum",
    "logFC_Interaction",
    "PValue_Interaction",
    "FDR_Interaction",
]


# ------------------------------------------------------------
# Read authoritative completed analysis
# ------------------------------------------------------------

if not INPUT.exists():
    raise FileNotFoundError(f"Authoritative input not found: {INPUT}")

df = pd.read_csv(INPUT)


# ------------------------------------------------------------
# Structural QC
# ------------------------------------------------------------

missing_columns = [
    col for col in EXPECTED_COLUMNS
    if col not in df.columns
]

if missing_columns:
    raise ValueError(
        f"Missing expected columns: {missing_columns}"
    )

duplicate_genes = (
    df["Candidate_Gene"]
    .duplicated()
    .sum()
)

unexpected_genes = sorted(
    set(df["Candidate_Gene"]) - set(EXPECTED_GENES)
)

missing_genes = sorted(
    set(EXPECTED_GENES) - set(df["Candidate_Gene"])
)

gene_order_ok = (
    set(df["Candidate_Gene"]) == set(EXPECTED_GENES)
)


# ------------------------------------------------------------
# Evidence availability and significance audit
# ------------------------------------------------------------

analysis_variables = {
    "Primary": {
        "logFC": "logFC_Primary",
        "PValue": "PValue_Primary",
        "FDR": "FDR_Primary",
    },
    "Endometrium": {
        "logFC": "logFC_Endometrium",
        "PValue": "PValue_Endometrium",
        "FDR": "FDR_Endometrium",
    },
    "CorpusLuteum": {
        "logFC": "logFC_CorpusLuteum",
        "PValue": "PValue_CorpusLuteum",
        "FDR": "FDR_CorpusLuteum",
    },
    "Interaction": {
        "logFC": "logFC_Interaction",
        "PValue": "PValue_Interaction",
        "FDR": "FDR_Interaction",
    },
}


records = []

for _, row in df.iterrows():

    gene = row["Candidate_Gene"]

    available_components = []
    significant_components = []
    directional_components = []

    for analysis, cols in analysis_variables.items():

        logfc = row[cols["logFC"]]
        pvalue = row[cols["PValue"]]
        fdr = row[cols["FDR"]]

        complete = (
            pd.notna(logfc)
            and pd.notna(pvalue)
            and pd.notna(fdr)
        )

        if complete:
            available_components.append(analysis)

            directional_components.append(
                analysis
            )

            if fdr < 0.05:
                significant_components.append(
                    analysis
                )

    if len(available_components) == 0:
        evidence_state = "Insufficient/unavailable"

    elif len(significant_components) > 0:
        evidence_state = "Adjusted-significant"

    else:
        evidence_state = "Available; no adjusted-significant result"

    records.append(
        {
            "Candidate_Gene": gene,
            "Expression_Analyses_Available": len(
                available_components
            ),
            "Available_Analyses": ";".join(
                available_components
            ),
            "Adjusted_Significant_Analyses": len(
                significant_components
            ),
            "Significant_Analyses": ";".join(
                significant_components
            ),
            "Evidence_State": evidence_state,
        }
    )


summary = pd.DataFrame(records)


# ------------------------------------------------------------
# Variable representation audit
# ------------------------------------------------------------

variable_records = [

    {
        "Variable": "logFC",
        "Native_Information": "Effect direction and magnitude",
        "Representation_Role": "Quantitative input",
        "Transformation_Decision": "Retain native scale; no arbitrary transformation",
        "Rationale": "Preserves observed expression direction and magnitude",
    },

    {
        "Variable": "PValue",
        "Native_Information": "Unadjusted statistical evidence",
        "Representation_Role": "Evidence-strength determinant",
        "Transformation_Decision": "Retain as provenance/statistical context; not converted to an arbitrary score",
        "Rationale": "Already generated by the completed differential-expression analysis",
    },

    {
        "Variable": "FDR",
        "Native_Information": "Multiple-testing-adjusted statistical evidence",
        "Representation_Role": "Evidence-strength/state determinant",
        "Transformation_Decision": "Retain native value; adjusted significance assessed at FDR < 0.05",
        "Rationale": "Provides the appropriate adjusted statistical context",
    },

    {
        "Variable": "Tissue",
        "Native_Information": "Endometrium versus corpus luteum",
        "Representation_Role": "Context/stratification",
        "Transformation_Decision": "Retain categorically",
        "Rationale": "Expression evidence is tissue-dependent",
    },

    {
        "Variable": "Primary analysis",
        "Native_Information": "Fertility effect adjusted for tissue",
        "Representation_Role": "Context/stratification",
        "Transformation_Decision": "Retain separately",
        "Rationale": "Represents the primary fertility-related expression analysis",
    },

    {
        "Variable": "Tissue × fertility interaction",
        "Native_Information": "Evidence for tissue-dependent fertility effects",
        "Representation_Role": "Context/stratification and evidence-strength determinant",
        "Transformation_Decision": "Retain separately; no arbitrary interaction score",
        "Rationale": "Interaction tests a distinct biological/statistical question",
    },

    {
        "Variable": "Expression availability",
        "Native_Information": "Whether candidate-level expression results were available",
        "Representation_Role": "Evidence-state determinant",
        "Transformation_Decision": "Insufficient/unavailable when results are NA",
        "Rationale": "Missing expression information is not interpreted as zero or negative evidence",
    },
]

variable_audit = pd.DataFrame(variable_records)


# ------------------------------------------------------------
# QC summary
# ------------------------------------------------------------

total_genes = len(EXPECTED_GENES)
genes_present = df["Candidate_Gene"].isin(EXPECTED_GENES).sum()

available_gene_count = (
    summary["Expression_Analyses_Available"] > 0
).sum()

unavailable_gene_count = (
    summary["Expression_Analyses_Available"] == 0
).sum()

significant_gene_count = (
    summary["Adjusted_Significant_Analyses"] > 0
).sum()

qc_records = [
    {
        "QC_Check": "Authoritative input exists",
        "Result": "PASS" if INPUT.exists() else "FAIL",
        "Value": str(INPUT),
    },
    {
        "QC_Check": "Expected columns present",
        "Result": "PASS" if not missing_columns else "FAIL",
        "Value": len(missing_columns),
    },
    {
        "QC_Check": "Expected candidate genes represented",
        "Result": "PASS" if gene_order_ok else "FAIL",
        "Value": f"{genes_present}/{total_genes}",
    },
    {
        "QC_Check": "Missing candidate genes",
        "Result": "PASS" if not missing_genes else "FAIL",
        "Value": ";".join(missing_genes),
    },
    {
        "QC_Check": "Unexpected candidate genes",
        "Result": "PASS" if not unexpected_genes else "FAIL",
        "Value": ";".join(unexpected_genes),
    },
    {
        "QC_Check": "Duplicate candidate rows",
        "Result": "PASS" if duplicate_genes == 0 else "FAIL",
        "Value": duplicate_genes,
    },
    {
        "QC_Check": "Candidates with expression results",
        "Result": "PASS",
        "Value": available_gene_count,
    },
    {
        "QC_Check": "Candidates with unavailable expression",
        "Result": "PASS",
        "Value": unavailable_gene_count,
    },
    {
        "QC_Check": "Candidates with FDR < 0.05 result",
        "Result": "PASS",
        "Value": significant_gene_count,
    },
    {
        "QC_Check": "No differential-expression rerun",
        "Result": "PASS",
        "Value": "Representation audit only",
    },
    {
        "QC_Check": "No manual expression values entered",
        "Result": "PASS",
        "Value": "All values read directly from authoritative CSV",
    },
]


qc = pd.DataFrame(qc_records)


# ------------------------------------------------------------
# Save outputs
# ------------------------------------------------------------

summary.to_csv(SUMMARY_OUT, index=False)
variable_audit.to_csv(VARIABLE_OUT, index=False)
qc.to_csv(QC_OUT, index=False)


# ------------------------------------------------------------
# Console report
# ------------------------------------------------------------

print("\n=== PHASE 8.9.7.8 EXPRESSION REPRESENTATION AUDIT ===\n")

print("Authoritative input:")
print(INPUT)

print("\nCandidate-level expression representation:")
print(summary.to_string(index=False))

print("\nVariable representation audit:")
print(variable_audit.to_string(index=False))

print("\nQC:")
print(qc.to_string(index=False))

overall_pass = (
    not missing_columns
    and gene_order_ok
    and not missing_genes
    and not unexpected_genes
    and duplicate_genes == 0
)

print(
    f"\nOverall QC: {'PASS' if overall_pass else 'FAIL'}"
)

print("\nSaved:")
print(SUMMARY_OUT)
print(VARIABLE_OUT)
print(QC_OUT)
