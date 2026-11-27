#!/usr/bin/env python3

import csv
import subprocess
from pathlib import Path


BASE = Path(".")

INPUT = (
    BASE
    / "08_public_datasets/CI_GWAS/Minozzi_2013/Minozzi_2013_CI_source.csv"
)

CHAIN = BASE / "08_public_datasets/UMD3.1_to_ARS-UCD2.0.over.chain.gz"

LIFTOVER = BASE / "08_public_datasets/liftOver"

OUTPUT_DIR = BASE / "08_public_datasets/CI_GWAS/Minozzi_2013"

OUTPUT = OUTPUT_DIR / "Minozzi_2013_CI_ARS-UCD2.0.csv"

ORIGINAL_BED = OUTPUT_DIR / "Minozzi_2013_CI_UMD3.1.bed"
HARMONIZED_BED = OUTPUT_DIR / "Minozzi_2013_CI_ARS-UCD2.0.bed"
UNMAPPED_BED = OUTPUT_DIR / "Minozzi_2013_CI_unmapped.bed"


# RefSeq chromosome names used by the UMD3.1 → ARS-UCD2.0 chain.
SOURCE_CHROMOSOMES = {
    "BTA2": "AC_000159.1",
    "BTA5": "AC_000162.1",
    "BTA8": "AC_000165.1",
    "BTA24": "AC_000181.1",
    "BTA28": "AC_000185.1",
}

TARGET_ASSEMBLY = "ARS-UCD2.0"


def main():
    print("=" * 72)
    print("Minozzi 2013 CI Coordinate Harmonization")
    print("UMD3.1 → ARS-UCD2.0")
    print("=" * 72)

    if not INPUT.exists():
        raise FileNotFoundError(f"Input file not found: {INPUT}")

    if not CHAIN.exists():
        raise FileNotFoundError(f"Chain file not found: {CHAIN}")

    if not LIFTOVER.exists():
        raise FileNotFoundError(f"liftOver executable not found: {LIFTOVER}")

    OUTPUT_DIR.mkdir(parents=True, exist_ok=True)

    # ------------------------------------------------------------------
    # Read source records
    # ------------------------------------------------------------------
    with INPUT.open(newline="", encoding="utf-8") as f:
        records = list(csv.DictReader(f))

    if len(records) != 5:
        raise ValueError(
            f"Expected 5 Minozzi CI records, found {len(records)}."
        )

    print(f"Source records loaded: {len(records)}")

    # ------------------------------------------------------------------
    # Create 1-bp BED intervals.
    # BED is 0-based, half-open, so:
    # start = 1-based position - 1
    # end   = 1-based position
    # ------------------------------------------------------------------
    with ORIGINAL_BED.open("w", encoding="utf-8") as f:
        for i, row in enumerate(records):
            bta = row["Chromosome_UMD3.1"]
            position = int(row["Position_UMD3.1"])
            snp = row["SNP_ID"]

            if bta not in SOURCE_CHROMOSOMES:
                raise ValueError(
                    f"No RefSeq chromosome mapping defined for {bta}"
                )

            refseq = SOURCE_CHROMOSOMES[bta]
            start = position - 1
            end = position

            f.write(
                f"{refseq}\t{start}\t{end}\t{snp}\n"
            )

    print(f"Original BED written: {ORIGINAL_BED}")

    # ------------------------------------------------------------------
    # Run UCSC liftOver
    # ------------------------------------------------------------------
    command = [
        str(LIFTOVER),
        str(ORIGINAL_BED),
        str(CHAIN),
        str(HARMONIZED_BED),
        str(UNMAPPED_BED),
    ]

    print("\nRunning LiftOver...")
    result = subprocess.run(
        command,
        capture_output=True,
        text=True,
    )

    if result.returncode != 0:
        print(result.stdout)
        print(result.stderr)
        raise RuntimeError("LiftOver failed.")

    if result.stdout.strip():
        print(result.stdout.strip())

    if result.stderr.strip():
        print(result.stderr.strip())

    # ------------------------------------------------------------------
    # Read lifted coordinates
    # ------------------------------------------------------------------
    lifted = {}

    with HARMONIZED_BED.open(encoding="utf-8") as f:
        for line in f:
            if not line.strip():
                continue

            fields = line.rstrip("\n").split("\t")

            if len(fields) < 4:
                raise ValueError(
                    f"Unexpected LiftOver output line: {line}"
                )

            target_chrom = fields[0]
            target_start = int(fields[1])
            target_end = int(fields[2])
            snp = fields[3]

            # Convert BED back to 1-based position.
            target_position = target_start + 1

            lifted[snp] = {
                "ARS_UCD2.0_Chromosome": target_chrom,
                "ARS_UCD2.0_Position_bp": target_position,
                "LiftOver_target_end": target_end,
            }

    # ------------------------------------------------------------------
    # Check unmapped records
    # ------------------------------------------------------------------
    unmapped = []

    if UNMAPPED_BED.exists():
        with UNMAPPED_BED.open(encoding="utf-8") as f:
            for line in f:
                if line.strip():
                    fields = line.rstrip("\n").split("\t")
                    if len(fields) >= 4:
                        unmapped.append(fields[3])

    print("\nLiftOver results:")
    print(f"  Input records   : {len(records)}")
    print(f"  Mapped records  : {len(lifted)}")
    print(f"  Unmapped records: {len(unmapped)}")

    if unmapped:
        print("\nUnmapped SNPs:")
        for snp in unmapped:
            print(f"  {snp}")

    # ------------------------------------------------------------------
    # Build final harmonized dataset
    # ------------------------------------------------------------------
    output_rows = []

    for row in records:
        snp = row["SNP_ID"]

        new_row = dict(row)

        new_row["Source_Assembly"] = "UMD3.1"
        new_row["Target_Assembly"] = TARGET_ASSEMBLY

        if snp in lifted:
            new_row["ARS_UCD2.0_Chromosome"] = lifted[snp][
                "ARS_UCD2.0_Chromosome"
            ]
            new_row["ARS_UCD2.0_Position_bp"] = lifted[snp][
                "ARS_UCD2.0_Position_bp"
            ]
            new_row["Coordinate_Status"] = "Mapped"
        else:
            new_row["ARS_UCD2.0_Chromosome"] = ""
            new_row["ARS_UCD2.0_Position_bp"] = ""
            new_row["Coordinate_Status"] = "Unmapped"

        output_rows.append(new_row)

    fieldnames = list(output_rows[0].keys())

    with OUTPUT.open("w", newline="", encoding="utf-8") as f:
        writer = csv.DictWriter(f, fieldnames=fieldnames)
        writer.writeheader()
        writer.writerows(output_rows)

    # ------------------------------------------------------------------
    # Final validation
    # ------------------------------------------------------------------
    mapped_count = sum(
        row["Coordinate_Status"] == "Mapped"
        for row in output_rows
    )

    if mapped_count != len(records):
        raise ValueError(
            f"Validation failed: {mapped_count}/{len(records)} records mapped."
        )

    if len(lifted) != len(records):
        raise ValueError(
            f"Validation failed: LiftOver produced {len(lifted)} "
            f"mapped records for {len(records)} inputs."
        )

    print("\nValidation: PASS")
    print(f"  Records extracted : {len(records)}")
    print(f"  Records mapped    : {mapped_count}")
    print(f"  Records unmapped  : {len(records) - mapped_count}")
    print(f"  Mapping rate      : {mapped_count / len(records) * 100:.1f}%")
    print(f"\nOutput: {OUTPUT}")
    print("=" * 72)


if __name__ == "__main__":
    main()
