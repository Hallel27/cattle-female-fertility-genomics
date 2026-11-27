#!/usr/bin/env python3

import csv
from pathlib import Path


BASE = Path(
    "."
)

INPUT = (
    BASE
    / "08_public_datasets/CI_GWAS/Minozzi_2013/"
      "Minozzi_2013_CI_ARS-UCD2.0.csv"
)

UNMAPPED = (
    BASE
    / "08_public_datasets/CI_GWAS/Minozzi_2013/"
      "Minozzi_2013_CI_unmapped.bed"
)

OUTPUT = (
    BASE
    / "10_quality_control/Minozzi_2013_CI_coordinate_harmonization_qc.csv"
)


def main():

    print("=" * 72)
    print("Minozzi 2013 CI Coordinate Harmonization QC")
    print("UMD3.1 → ARS-UCD2.0")
    print("=" * 72)

    if not INPUT.exists():
        raise FileNotFoundError(f"Input dataset not found: {INPUT}")

    if not UNMAPPED.exists():
        raise FileNotFoundError(f"Unmapped file not found: {UNMAPPED}")

    with INPUT.open(newline="", encoding="utf-8") as f:
        rows = list(csv.DictReader(f))

    checks = []

    # 1. Record count
    checks.append({
        "Check": "Input record count",
        "Expected": "5",
        "Observed": str(len(rows)),
        "Status": "PASS" if len(rows) == 5 else "FAIL"
    })

    # 2. SNP ID completeness
    missing_snp = sum(
        not row["SNP_ID"].strip()
        for row in rows
    )

    checks.append({
        "Check": "Missing SNP IDs",
        "Expected": "0",
        "Observed": str(missing_snp),
        "Status": "PASS" if missing_snp == 0 else "FAIL"
    })

    # 3. UMD3.1 coordinate completeness
    missing_source_coords = sum(
        not row["Chromosome_UMD3.1"].strip()
        or not row["Position_UMD3.1"].strip()
        for row in rows
    )

    checks.append({
        "Check": "Missing UMD3.1 coordinates",
        "Expected": "0",
        "Observed": str(missing_source_coords),
        "Status": "PASS"
        if missing_source_coords == 0
        else "FAIL"
    })

    # 4. ARS-UCD2.0 coordinate completeness
    missing_target_coords = sum(
        not row["ARS_UCD2.0_Chromosome"].strip()
        or not row["ARS_UCD2.0_Position_bp"].strip()
        for row in rows
    )

    checks.append({
        "Check": "Missing ARS-UCD2.0 coordinates",
        "Expected": "0",
        "Observed": str(missing_target_coords),
        "Status": "PASS"
        if missing_target_coords == 0
        else "FAIL"
    })

    # 5. Coordinate status
    mapped = sum(
        row["Coordinate_Status"] == "Mapped"
        for row in rows
    )

    checks.append({
        "Check": "Mapped records",
        "Expected": "5",
        "Observed": str(mapped),
        "Status": "PASS" if mapped == 5 else "FAIL"
    })

    # 6. Unmapped records
    with UNMAPPED.open(encoding="utf-8") as f:
        unmapped_lines = [
            line for line in f
            if line.strip()
        ]

    unmapped_count = len(unmapped_lines)

    checks.append({
        "Check": "Unmapped records",
        "Expected": "0",
        "Observed": str(unmapped_count),
        "Status": "PASS" if unmapped_count == 0 else "FAIL"
    })

    # 7. Mapping rate
    mapping_rate = (
        mapped / len(rows) * 100
        if rows
        else 0
    )

    checks.append({
        "Check": "Mapping rate",
        "Expected": "100%",
        "Observed": f"{mapping_rate:.1f}%",
        "Status": "PASS" if mapping_rate == 100 else "FAIL"
    })

    # 8. Duplicate SNP IDs
    snp_ids = [row["SNP_ID"] for row in rows]
    duplicate_ids = len(snp_ids) - len(set(snp_ids))

    checks.append({
        "Check": "Duplicate SNP IDs",
        "Expected": "0",
        "Observed": str(duplicate_ids),
        "Status": "PASS" if duplicate_ids == 0 else "FAIL"
    })

    # 9. Assembly
    wrong_source = sum(
        row["Source_Assembly"] != "UMD3.1"
        for row in rows
    )

    checks.append({
        "Check": "Source assembly",
        "Expected": "UMD3.1",
        "Observed": (
            "UMD3.1"
            if wrong_source == 0
            else "Unexpected value"
        ),
        "Status": "PASS" if wrong_source == 0 else "FAIL"
    })

    wrong_target = sum(
        row["Target_Assembly"] != "ARS-UCD2.0"
        for row in rows
    )

    checks.append({
        "Check": "Target assembly",
        "Expected": "ARS-UCD2.0",
        "Observed": (
            "ARS-UCD2.0"
            if wrong_target == 0
            else "Unexpected value"
        ),
        "Status": "PASS" if wrong_target == 0 else "FAIL"
    })

    overall = (
        "PASS"
        if all(check["Status"] == "PASS" for check in checks)
        else "FAIL"
    )

    checks.append({
        "Check": "OVERALL_STATUS",
        "Expected": "PASS",
        "Observed": overall,
        "Status": overall
    })

    OUTPUT.parent.mkdir(parents=True, exist_ok=True)

    with OUTPUT.open("w", newline="", encoding="utf-8") as f:
        writer = csv.DictWriter(
            f,
            fieldnames=["Check", "Expected", "Observed", "Status"]
        )
        writer.writeheader()
        writer.writerows(checks)

    print("\nQC results:")
    for check in checks:
        print(
            f"{check['Check']}: "
            f"{check['Observed']} "
            f"[{check['Status']}]"
        )

    print(f"\nOutput: {OUTPUT}")
    print("=" * 72)


if __name__ == "__main__":
    main()
