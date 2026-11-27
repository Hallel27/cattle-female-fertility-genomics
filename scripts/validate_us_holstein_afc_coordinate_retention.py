#!/usr/bin/env python3
"""
Assembly-equivalence and coordinate-retention audit for Prakapenka et al. (2023) AFC records.

Purpose
-------
Validate whether the 100 AFC records extracted from Table S2 are eligible
for coordinate retention when harmonising ARS-UCD1.2 coordinates to
ARS-UCD2.0, based on documented assembly equivalence for assembled
chromosomes.

This script does NOT perform LiftOver.
It does NOT modify source datasets.
It does NOT independently align genome sequences.

Source assembly:
    ARS-UCD1.2
    RefSeq: GCF_002263795.1

Target assembly:
    ARS-UCD2.0
    RefSeq: GCF_002263795.3

Assembly-equivalence rationale:
    Published assembly comparisons describe the relevant assembled
    chromosomes as equivalent between the assemblies, with differences
    involving the Y chromosome and unassigned contaminant scaffolds.
    The present AFC dataset is evaluated for numbered autosomes only.

Outputs
-------
    12_candidate_gene_characterization/gwas_alternative_sources/
        afc_coordinate_retention_audit/
            afc_coordinate_retention_audit.json

Author-generated reproducibility/QC script.
"""

from pathlib import Path
import json
import pandas as pd
from datetime import datetime, timezone

BASE = Path(__file__).resolve().parents[1]

INPUT = (
    BASE
    / "08_public_datasets"
    / "AFC_GWAS"
    / "us_holstein_AFC_TableS2_raw.csv"
)

OUTPUT_DIR = (
    BASE
    / "12_candidate_gene_characterization"
    / "gwas_alternative_sources"
    / "afc_coordinate_retention_audit"
)

OUTPUT_JSON = OUTPUT_DIR / "afc_coordinate_retention_audit.json"

SOURCE_ASSEMBLY = "ARS-UCD1.2"
SOURCE_ACCESSION = "GCF_002263795.1"

TARGET_ASSEMBLY = "ARS-UCD2.0"
TARGET_ACCESSION = "GCF_002263795.3"

EXPECTED_RECORDS = 100
VALID_AUTOSOMES = set(range(1, 30))

ASSEMBLY_COMPARISON_REFERENCES = [
    "https://www.ncbi.nlm.nih.gov/refseq/annotation_euk/Bos_taurus/GCF_002263795.3-RS_2023_09/",
    "https://bovinegenome.org/",
]

def main():
    OUTPUT_DIR.mkdir(parents=True, exist_ok=True)

    df = pd.read_csv(INPUT)

    required_columns = ["SNP", "Chr", "position"]
    missing_columns = [
        column for column in required_columns
        if column not in df.columns
    ]

    if missing_columns:
        raise ValueError(
            "Missing required input columns: "
            + ", ".join(missing_columns)
        )

    chromosome_numeric = pd.to_numeric(df["Chr"], errors="coerce")
    position_numeric = pd.to_numeric(df["position"], errors="coerce")

    chromosomes_valid = (
        chromosome_numeric.notna()
        & chromosome_numeric.isin(VALID_AUTOSOMES)
    )

    positions_valid = (
        position_numeric.notna()
        & (position_numeric > 0)
        & (position_numeric % 1 == 0)
    )

    snp_ids_present = (
        df["SNP"].notna()
        & df["SNP"].astype(str).str.strip().ne("")
    )

    duplicate_snp_ids = (
        df.loc[df["SNP"].duplicated(keep=False), "SNP"]
        .astype(str)
        .unique()
        .tolist()
    )

    chromosome_counts = {
        str(int(chromosome)): int(count)
        for chromosome, count in
        chromosome_numeric.value_counts().sort_index().items()
        if pd.notna(chromosome)
    }

    checks = {
        "expected_record_count": len(df) == EXPECTED_RECORDS,
        "snp_identifiers_present": bool(snp_ids_present.all()),
        "numbered_autosomes_only": bool(chromosomes_valid.all()),
        "positive_integer_positions": bool(positions_valid.all()),
        "no_duplicate_snp_ids": len(duplicate_snp_ids) == 0,
    }

    overall_pass = all(checks.values())

    report = {
        "audit_name": "Prakapenka AFC coordinate-retention audit",
        "generated_utc": datetime.now(timezone.utc).isoformat(),
        "input_file": str(INPUT.relative_to(BASE)),
        "source_assembly": SOURCE_ASSEMBLY,
        "source_accession": SOURCE_ACCESSION,
        "target_assembly": TARGET_ASSEMBLY,
        "target_accession": TARGET_ACCESSION,
        "records": int(len(df)),
        "chromosomes": sorted(
            int(chromosome)
            for chromosome in chromosome_numeric.dropna().unique()
        ),
        "records_per_chromosome": chromosome_counts,
        "duplicate_snp_ids": duplicate_snp_ids,
        "checks": checks,
        "overall_qc_pass": overall_pass,
        "coordinate_conversion_performed": False,
        "coordinate_retention_assessment": (
            "Assembly coordinate equivalence has not been independently "
            "established. Structural QC evaluates record integrity only "
            "and does not validate coordinate retention between assemblies."
        ),
        "assembly_comparison_reference_urls": (
            ASSEMBLY_COMPARISON_REFERENCES
        ),
        "limitations": [
            "This script does not independently align the assemblies.",
            "This script does not perform LiftOver.",
            "QC confirms dataset structure and chromosome eligibility, "
            "not independent sequence-level coordinate equivalence.",
            "Assembly-equivalence rationale must be supported by the "
            "cited assembly documentation in the thesis."
        ],
    }

    with open(OUTPUT_JSON, "w", encoding="utf-8") as handle:
        json.dump(report, handle, indent=2)

    print("=" * 70)
    print("AFC COORDINATE-RETENTION AUDIT")
    print("=" * 70)
    print("Records:", len(df))
    print("Chromosomes:", report["chromosomes"])
    print("s per chromosome:", chromosome_counts)
    print("\nQC checks:")

    for name, passed in checks.items():
        print(f"{name}: {'PASS' if passed else 'FAIL'}")

    print("\nOverall QC:", "PASS" if overall_pass else "FAIL")
    print("Coordinate conversion performed: NO")
    print("Audit report:", OUTPUT_JSON)

    if not overall_pass:
        raise SystemExit(
            "QC FAILED. Coordinate retention must not be accepted."
        )

if __name__ == "__main__":
    main()
