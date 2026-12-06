#!/usr/bin/env python3
"""Integrate existing Phase 8 evidence without generating a prioritisation score."""

from pathlib import Path
import sys
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "12_candidate_gene_characterization" / \
      "phase8_refresh_staging" / "phase8_integrated_evidence_profiles"
OUT.mkdir(parents=True, exist_ok=True)

GENES = ["GDF9", "BMP15", "FSHR", "LHCGR", "AMH", "ESR1", "IGF1"]
TRAITS = ["AFC", "CI", "DO"]

FILES = {
    "trait": ROOT / "12_candidate_gene_characterization" /
        "phase8_direct_fertility_trait_representation" /
        "phase8_direct_fertility_trait_representation.csv",
    "domains": ROOT / "12_candidate_gene_characterization" /
        "phase8_refresh_staging" /
        "phase8_domain_evidence_characterisation" /
        "phase8_1_9_candidate_domain_characterisation.csv",
    "variants": ROOT / "12_candidate_gene_characterization" /
        "phase8_refresh_staging" /
        "phase8_functional_variant_domain" /
        "phase8_functional_variant_domain_summary.csv",
    "direct": ROOT / "12_candidate_gene_characterization" /
        "phase8_direct_fertility_evidence" /
        "phase8_direct_fertility_evidence_source_review.csv",
    "mapping": ROOT / "12_candidate_gene_characterization" /
        "phase8_candidate_level_evidence" /
        "candidate_level_review_evidence_study29_corrected.csv",
}

def read_csv(key):
    path = FILES[key]
    if not path.exists():
        raise FileNotFoundError(f"Required input is missing: {path}")
    return pd.read_csv(path)

def require_columns(df, columns, label):
    missing = [c for c in columns if c not in df.columns]
    if missing:
        raise ValueError(
            f"{label}: missing required columns {missing}. "
            f"Available columns: {list(df.columns)}"
        )

def find_column(df, alternatives, label, required=True):
    for name in alternatives:
        if name in df.columns:
            return name
    if required:
        raise ValueError(
            f"{label}: none of these columns were found: {alternatives}. "
            f"Available columns: {list(df.columns)}"
        )
    return None

def normalise_key(df, target, alternatives, label):
    source = find_column(df, alternatives, label)
    df[target] = df[source].astype("string").str.strip()
    return source

def write_csv(df, name):
    df.to_csv(OUT / name, index=False)

def main():
    trait = read_csv("trait")
    domains = read_csv("domains")
    variants = read_csv("variants")
    direct = read_csv("direct")
    mapping = read_csv("mapping")

    # Establish and validate the gene/trait keys.
    for frame, label in [
        (trait, "trait representation"),
        (domains, "candidate domain characterisation"),
        (variants, "functional variant summary"),
        (direct, "direct-fertility source review"),
        (mapping, "corrected candidate review mapping"),
    ]:
        normalise_key(
            frame, "Candidate_Gene",
            ["Candidate_Gene", "Candidate Gene", "Gene", "Gene_Symbol"],
            f"{label} candidate-gene key"
        )

    require_columns(
        trait,
        ["Candidate_Gene", "Trait", "Evidence_Availability",
         "Evidence_State", "Evidence_Strength", "Study_Count",
         "Evidence_Record_Count", "Study_IDs"],
        "Trait representation"
    )
    require_columns(domains, ["Candidate_Gene"],
                    "Candidate domain characterisation")
    require_columns(
        variants,
        ["Candidate_Gene", "Functional_Variant_Fraction",
         "Tier_1_to_3_Fraction"],
        "Functional variant summary"
    )

    trait["Trait"] = trait["Trait"].astype("string").str.strip().str.upper()
    normalise_key(
        direct, "Study_ID",
        ["Study_ID", "Study ID", "Study", "Study_Number"],
        "Direct source study key"
    )
    normalise_key(
        mapping, "Study_ID",
        ["Study_ID", "Study ID", "Study", "Study_Number"],
        "Review mapping study key"
    )
    normalise_key(
        direct, "Trait",
        ["Trait", "Fertility_Trait", "Trait_Name"],
        "Direct source trait key"
    )
    normalise_key(
        mapping, "Trait",
        ["Trait", "Fertility_Trait", "Trait_Name"],
        "Review mapping trait key"
    )
    direct["Trait"] = direct["Trait"].str.upper()
    mapping["Trait"] = mapping["Trait"].str.upper()

    # Validate the expected candidate set and trait structure.
    expected_pairs = {(g, t) for g in GENES for t in TRAITS}
    actual_pairs = list(zip(trait["Candidate_Gene"], trait["Trait"]))
    if len(trait) != 21 or set(actual_pairs) != expected_pairs:
        raise ValueError(
            "Trait representation must contain exactly 21 unique "
            "Candidate_Gene × Trait combinations for the seven genes "
            "and AFC/CI/DO."
        )
    if trait.duplicated(["Candidate_Gene", "Trait"]).any():
        raise ValueError("Duplicate Candidate_Gene × Trait rows found.")
    if set(domains["Candidate_Gene"].dropna()) != set(GENES):
        raise ValueError("Domain characterisation does not contain exactly "
                         "the expected seven genes.")
    if set(variants["Candidate_Gene"].dropna()) != set(GENES):
        raise ValueError("Variant summary does not contain exactly "
                         "the expected seven genes.")
    if direct.shape[0] != 9:
        raise ValueError(
            f"Expected 9 direct-fertility records; found {direct.shape[0]}. "
            "Stop and inspect the source rather than silently changing it."
        )

    # Confirm the corrected mapping covers the same candidate/study/trait keys.
    mapping_keys = mapping[
        ["Candidate_Gene", "Study_ID", "Trait"]
    ].drop_duplicates()
    if mapping_keys.duplicated(
        ["Candidate_Gene", "Study_ID", "Trait"]
    ).any():
        raise ValueError("Duplicate keys in corrected review mapping.")

    direct_keys = direct[
        ["Candidate_Gene", "Study_ID", "Trait"]
    ].copy()
    if direct_keys.duplicated(
        ["Candidate_Gene", "Study_ID", "Trait"]
    ).any():
        raise ValueError("Duplicate candidate/study/trait direct records.")

    # Preserve the nine source records. Mapping fields are provenance only.
    mapping_extra = mapping[
        ["Candidate_Gene", "Study_ID", "Trait"]
    ].copy()
    mapping_extra["Corrected_Review_Mapping_Present"] = True

    record_profiles = direct.merge(
        mapping_extra,
        on=["Candidate_Gene", "Study_ID", "Trait"],
        how="left",
        validate="one_to_one"
    )
    record_profiles["Corrected_Review_Mapping_Present"] = (
        record_profiles["Corrected_Review_Mapping_Present"]
        .fillna(False).astype(bool)
    )
    record_profiles["Quantitative_Prioritisation_Use"] = (
        "Not converted to a score; retain reported values and limitations"
    )
    record_profiles["Interpretation_Caveat"] = (
        "Candidate-specific evidence is limited to the reported record; "
        "unavailable statistics are not imputed."
    )
    write_csv(record_profiles, "phase8_integrated_direct_fertility_records.csv")

    # Build gene-level direct-evidence summaries without converting strength
    # categories into numbers.
    direct_summary = []
    for gene in GENES:
        subset = direct[direct["Candidate_Gene"] == gene]
        row = {
            "Candidate_Gene": gene,
            "Direct_Fertility_Record_Count": int(len(subset)),
            "Direct_Fertility_Unique_Study_Count":
                int(subset["Study_ID"].nunique()),
        }
        for trait_name in TRAITS:
            ts = subset[subset["Trait"] == trait_name]
            row[f"{trait_name}_Direct_Record_Count"] = int(len(ts))
            row[f"{trait_name}_Direct_Study_Count"] = int(
                ts["Study_ID"].nunique()
            )
        row["Direct_Evidence_Interpretation"] = (
            "Qualifying records are summarised descriptively; no record "
            "count or categorical strength is used as a numeric score."
            if len(subset) else
            "No qualifying candidate-specific record identified in the "
            "curated review; this does not establish biological absence."
        )
        direct_summary.append(row)

    direct_summary = pd.DataFrame(direct_summary)

    # Add the one currently admitted quantitative variable and the
    # sensitivity/context variable from the authoritative variant summary.
    variant_keep = variants[
        ["Candidate_Gene", "Functional_Variant_Fraction",
         "Tier_1_to_3_Fraction"]
    ].copy()

    candidate_profiles = (
        domains
        .merge(variant_keep, on="Candidate_Gene",
               how="left", validate="one_to_one")
        .merge(direct_summary, on="Candidate_Gene",
               how="left", validate="one_to_one")
    )
    candidate_profiles["Functional_Variant_Fraction_Use"] = (
        "Only currently admitted quantitative input; retain as a fraction"
    )
    candidate_profiles["Tier_1_to_3_Fraction_Use"] = (
        "Sensitivity/context only; not an additional score"
    )
    candidate_profiles["Other_Domains_Use"] = (
        "Structured supporting evidence; no arbitrary points or weights"
    )
    candidate_profiles["Prioritisation_Score"] = pd.NA
    candidate_profiles["Final_Rank"] = pd.NA
    write_csv(candidate_profiles, "phase8_integrated_candidate_profiles.csv")

    # Make 21 trait-specific profiles. Candidate-level domain variables are
    # explicitly labelled as context, not as trait-specific observations.
    context = domains.copy()
    context = context.rename(columns={
        c: f"Context_{c}" for c in context.columns
        if c != "Candidate_Gene"
    })
    trait_counts = direct.groupby(
        ["Candidate_Gene", "Trait"]
    ).agg(
        Direct_Source_Record_Count=("Study_ID", "size"),
        Direct_Source_Study_Count=("Study_ID", "nunique"),
    ).reset_index()

    trait_profiles = (
        trait
        .merge(context, on="Candidate_Gene",
               how="left", validate="many_to_one")
        .merge(variant_keep, on="Candidate_Gene",
               how="left", validate="many_to_one")
        .merge(trait_counts, on=["Candidate_Gene", "Trait"],
               how="left", validate="one_to_one")
    )
    for col in ["Direct_Source_Record_Count", "Direct_Source_Study_Count"]:
        trait_profiles[col] = trait_profiles[col].fillna(0).astype(int)

    trait_profiles["Supporting_Domains_Are_Trait_Specific"] = False
    trait_profiles["Supporting_Domain_Interpretation"] = (
        "Candidate-level context only; not direct evidence for this trait"
    )
    trait_profiles["Evidence_Strength_Use"] = (
        "Retained descriptively; not converted to a numeric value"
    )
    trait_profiles["Quantitative_Directional_Value_Use"] = (
        "Retained as supplied; not admitted as a prioritisation input "
        "without separate validation"
    )
    trait_profiles["Prioritisation_Score"] = pd.NA
    trait_profiles["Final_Rank"] = pd.NA
    write_csv(trait_profiles, "phase8_integrated_trait_profiles.csv")

    # Structural QC: failures stop the run; limitations remain documented.
    qc = []

    def check(name, passed, detail):
        qc.append({
            "Check": name,
            "Status": "PASS" if passed else "FAIL",
            "Detail": detail
        })
        if not passed:
            raise ValueError(f"QC failed: {name} — {detail}")

    check(
        "Expected candidate set",
        set(candidate_profiles["Candidate_Gene"]) == set(GENES),
        "Seven expected candidate genes present."
    )
    check(
        "Candidate profile row count",
        len(candidate_profiles) == 7,
        f"Observed {len(candidate_profiles)} candidate rows."
    )
    check(
        "Trait profile row count",
        len(trait_profiles) == 21,
        f"Observed {len(trait_profiles)} candidate × trait rows."
    )
    check(
        "Trait combinations unique",
        not trait_profiles.duplicated(
            ["Candidate_Gene", "Trait"]
        ).any(),
        "No duplicate candidate × trait rows."
    )
    check(
        "Direct record preservation",
        len(record_profiles) == 9,
        f"Preserved {len(record_profiles)} source records."
    )
    check(
        "Direct record mapping coverage",
        bool(record_profiles[
            "Corrected_Review_Mapping_Present"
        ].all()),
        f"{int(record_profiles['Corrected_Review_Mapping_Present'].sum())}"
        f"/{len(record_profiles)} records match corrected mapping keys."
    )
    check(
        "No prioritisation scores generated",
        candidate_profiles["Prioritisation_Score"].isna().all()
        and trait_profiles["Prioritisation_Score"].isna().all(),
        "No composite score calculated."
    )
    check(
        "No final ranks generated",
        candidate_profiles["Final_Rank"].isna().all()
        and trait_profiles["Final_Rank"].isna().all(),
        "No final ranking calculated."
    )
    check(
        "Variant fractions retained",
        candidate_profiles["Functional_Variant_Fraction"].notna().all(),
        "Canonical functional-variant fraction retained for all genes."
    )

    qc_df = pd.DataFrame(qc)
    write_csv(qc_df, "phase8_integrated_evidence_profiles_qc.csv")

    print("\nPHASE 8 INTEGRATION COMPLETED")
    print(f"Output directory: {OUT}")
    print(f"Candidate profiles: {len(candidate_profiles)} rows")
    print(f"Trait profiles: {len(trait_profiles)} rows")
    print(f"Direct-fertility records preserved: {len(record_profiles)}")
    print(f"QC checks: {len(qc_df)}; all passed")
    print("No composite prioritisation score or final ranking was calculated.")

if __name__ == "__main__":
    try:
        main()
    except Exception as exc:
        print(f"\nINTEGRATION STOPPED: {exc}", file=sys.stderr)
        sys.exit(1)
