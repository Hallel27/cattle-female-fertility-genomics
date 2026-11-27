#!/usr/bin/env python3
"""Build a transparent Phase 8 prioritisation decision matrix.

This script reuses existing evidence outputs. It does not calculate
composite scores, weights, ranks, or impute missing evidence.
"""

from pathlib import Path
import sys
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
BASE = ROOT / "12_candidate_gene_characterization"

INPUTS = {
    "candidate": BASE / "phase8_integrated_evidence_profiles" /
        "phase8_integrated_candidate_profiles.csv",
    "trait": BASE / "phase8_integrated_evidence_profiles" /
        "phase8_integrated_trait_profiles.csv",
    "direct": BASE / "phase8_integrated_evidence_profiles" /
        "phase8_integrated_direct_fertility_records.csv",
    "coverage": BASE / "phase8_cross_domain_representation_audit" /
        "phase8_candidate_domain_coverage_audit.csv",
}

OUT = BASE / "phase8_prioritisation_decision_matrix"
OUT.mkdir(parents=True, exist_ok=True)

GENES = ["GDF9", "BMP15", "FSHR", "LHCGR", "AMH", "ESR1", "IGF1"]
TRAITS = ["AFC", "CI", "DO"]


def read_input(key):
    path = INPUTS[key]
    if not path.exists():
        raise FileNotFoundError(f"Missing required input: {path}")
    return pd.read_csv(path)


def require_columns(df, columns, label):
    missing = [col for col in columns if col not in df.columns]
    if missing:
        raise ValueError(
            f"{label} is missing columns: {missing}\n"
            f"Available columns: {df.columns.tolist()}"
        )


def main():
    candidate = read_input("candidate")
    trait = read_input("trait")
    direct = read_input("direct")
    coverage = read_input("coverage")

    require_columns(
        candidate,
        [
            "Candidate_Gene", "Functional_Variant_Fraction",
            "Tier_1_to_3_Fraction", "Direct_Fertility_Record_Count",
            "Direct_Fertility_Unique_Study_Count",
            "GO_Association_Count", "KEGG_Pathway_Association_Count",
            "Reactome_Pathway_Association_Count", "Degree", "Betweenness",
            "CL_logFC", "CL_FDR",
        ],
        "Candidate profiles",
    )
    require_columns(
        trait,
        [
            "Candidate_Gene", "Trait", "Evidence_Availability",
            "Evidence_State", "Evidence_Strength",
            "Consistency_Qualifier", "Study_Count",
            "Evidence_Record_Count", "Study_IDs",
        ],
        "Trait profiles",
    )
    require_columns(
        direct,
        [
            "Candidate_Gene", "Study_ID", "Trait",
            "Corrected_Review_Mapping_Present",
            "Evidence_Data_Status",
        ],
        "Direct-fertility records",
    )
    require_columns(
        coverage,
        [
            "Candidate_Gene", "Direct_Fertility_Status",
            "Functional_Variant_Status", "Functional_Pathway_Status",
            "Expression_Status", "Network_Status",
        ],
        "Domain coverage audit",
    )

    # Validate the expected seven genes and 21 candidate-trait combinations.
    expected_pairs = {(gene, trait_name)
                      for gene in GENES for trait_name in TRAITS}

    if len(candidate) != 7 or set(candidate["Candidate_Gene"]) != set(GENES):
        raise ValueError("Candidate profiles do not contain exactly 7 expected genes.")

    if len(trait) != 21:
        raise ValueError(f"Expected 21 trait profiles; found {len(trait)}.")

    actual_pairs = set(zip(trait["Candidate_Gene"], trait["Trait"]))
    if actual_pairs != expected_pairs:
        raise ValueError("Trait profiles do not contain all expected gene-trait pairs.")

    if trait.duplicated(["Candidate_Gene", "Trait"]).any():
        raise ValueError("Duplicate candidate-trait profiles found.")

    if len(direct) != 9:
        raise ValueError(f"Expected 9 direct-fertility records; found {len(direct)}.")

    if not direct["Corrected_Review_Mapping_Present"].fillna(False).all():
        raise ValueError("At least one direct record lacks a corrected mapping match.")

    if len(coverage) != 7 or set(coverage["Candidate_Gene"]) != set(GENES):
        raise ValueError("Coverage audit does not contain exactly the expected 7 genes.")

    # Keep the trait-specific evidence visible.
    trait_cols = [
        "Candidate_Gene", "Trait", "Evidence_Availability",
        "Evidence_State", "Evidence_Strength", "Consistency_Qualifier",
        "Study_Count", "Evidence_Record_Count", "Study_IDs",
    ]
    trait_matrix = trait[trait_cols].copy()

    trait_matrix["Interpretation_Rule"] = (
        "Retain this trait-specific evidence state; do not convert "
        "categorical strength into a numeric score."
    )
    trait_matrix["Missing_Evidence_Rule"] = (
        "No qualifying evidence is not evidence of biological absence."
    )

    # Assemble one decision row per candidate.
    matrix = candidate.merge(
        coverage, on="Candidate_Gene", how="left",
        validate="one_to_one", suffixes=("", "_Coverage")
    )

    for trait_name in TRAITS:
        subset = trait[trait["Trait"] == trait_name].set_index("Candidate_Gene")

        for source_col, prefix in [
            ("Evidence_Availability", "Availability"),
            ("Evidence_State", "State"),
            ("Evidence_Strength", "Strength"),
            ("Consistency_Qualifier", "Consistency"),
            ("Study_Count", "Study_Count"),
            ("Evidence_Record_Count", "Record_Count"),
            ("Study_IDs", "Study_IDs"),
        ]:
            matrix[f"{trait_name}_{prefix}"] = (
                matrix["Candidate_Gene"].map(subset[source_col])
            )

    # Make interpretation rules explicit instead of inventing a score.
    matrix["Functional_Variant_Interpretation"] = (
        "Functional_Variant_Fraction is the sole currently admitted "
        "quantitative input; interpret within its catalogue context."
    )
    matrix["Tier_Fraction_Interpretation"] = (
        "Tier_1_to_3_Fraction is sensitivity/context only; do not add "
        "it as an independent quantitative contribution."
    )
    matrix["Pathway_Interpretation"] = (
        "Structured functional support; GO, KEGG and Reactome are "
        "related annotation systems, not independent votes."
    )
    matrix["Expression_Interpretation"] = (
        "Retain tissue, analysis type and native statistics; expression "
        "is supporting context, not direct proof of AFC, CI or DO effects."
    )
    matrix["Network_Interpretation"] = (
        "Topology and interactions are supporting context; do not "
        "equate connectivity with fertility evidence strength."
    )
    matrix["Direct_Evidence_Caveat"] = matrix.apply(
        lambda row: (
            "Candidate-specific records identified; eight records remain "
            "flagged for source-level verification. Study 29's IGF1-CI "
            "gene-level effect size and direction remain unavailable."
            if row["Candidate_Gene"] == "IGF1" else
            "Candidate-specific records identified; source-level verification "
            "caveat remains for the records entered by the Phase 8 builder."
            if row["Direct_Fertility_Record_Count"] > 0 else
            "No qualifying candidate-specific record identified in the "
            "curated review; this is not evidence of biological absence."
        ),
        axis=1,
    )
    matrix["Decision_Status"] = (
        "Evidence assembled; comparative interpretation required"
    )
    matrix["Prioritisation_Score"] = pd.NA
    matrix["Final_Rank"] = pd.NA

    # Explicitly prevent numeric scores or rankings from being generated.
    write_path = OUT / "phase8_prioritisation_decision_matrix.csv"
    trait_path = OUT / "phase8_trait_specific_decision_matrix.csv"
    qc_path = OUT / "phase8_prioritisation_decision_matrix_qc.csv"

    matrix.to_csv(write_path, index=False)
    trait_matrix.to_csv(trait_path, index=False)

    checks = [
        ("Seven candidate rows", len(matrix) == 7, str(len(matrix))),
        ("Twenty-one trait rows", len(trait_matrix) == 21, str(len(trait_matrix))),
        ("Nine direct records retained", len(direct) == 9, str(len(direct))),
        (
            "Corrected mappings present",
            bool(direct["Corrected_Review_Mapping_Present"].fillna(False).all()),
            "All 9 records matched",
        ),
        (
            "No composite score generated",
            matrix["Prioritisation_Score"].isna().all(),
            "Score column intentionally blank",
        ),
        (
            "No final rank generated",
            matrix["Final_Rank"].isna().all(),
            "Rank column intentionally blank",
        ),
        (
            "No duplicate candidate-trait rows",
            not trait_matrix.duplicated(["Candidate_Gene", "Trait"]).any(),
            "Candidate-trait keys are unique",
        ),
        (
            "Variant fractions retained",
            matrix["Functional_Variant_Fraction"].notna().all(),
            "Canonical fraction retained for all candidates",
        ),
    ]

    qc = pd.DataFrame(
        [
            {"Check": name, "Status": "PASS" if passed else "FAIL",
             "Detail": detail}
            for name, passed, detail in checks
        ]
    )
    qc.to_csv(qc_path, index=False)

    if not all(passed for _, passed, _ in checks):
        raise ValueError("Decision-matrix QC failed; inspect the QC CSV.")

    print("\nPHASE 8 PRIORITISATION DECISION MATRIX CREATED")
    print(f"Candidate matrix: {write_path} ({len(matrix)} rows)")
    print(f"Trait matrix:     {trait_path} ({len(trait_matrix)} rows)")
    print(f"QC report:        {qc_path}")
    print(f"QC checks passed: {len(qc)}/{len(qc)}")
    print("No composite score, weights, or final ranking calculated.")


if __name__ == "__main__":
    try:
        main()
    except Exception as exc:
        print(f"\nDECISION MATRIX STOPPED: {exc}", file=sys.stderr)
        sys.exit(1)
