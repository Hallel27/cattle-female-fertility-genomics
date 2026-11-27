#!/usr/bin/env python3

"""
Extract the five Calving Interval (CI) SNP associations from
Table 2 of Minozzi et al. (2013).

Source:
Minozzi et al. (2013)
Genome Wide Analysis of Fertility and Production Traits
in Italian Holstein Cattle

PLoS ONE 8(11): e80219
DOI: 10.1371/journal.pone.0080219

Source assembly: UMD3.1

The numerical values are extracted directly from the
PDF-derived TXT file.

No numerical results are manually entered into this script.
"""

from pathlib import Path
import csv
import re
import sys


# =====================================================================
# PATHS
# =====================================================================

PROJECT_ROOT = Path(__file__).resolve().parents[1]

SOURCE_TEXT = (
    PROJECT_ROOT
    / "08_public_datasets"
    / "CI_GWAS"
    / "Minozzi_2013"
    / "raw"
    / "Minozzi_2013_PLoS_ONE_e80219.txt"
)

OUTPUT_CSV = (
    PROJECT_ROOT
    / "08_public_datasets"
    / "CI_GWAS"
    / "Minozzi_2013"
    / "Minozzi_2013_CI_source.csv"
)


# =====================================================================
# PROVENANCE
# =====================================================================

STUDY = "Minozzi et al. 2013"

TITLE = (
    "Genome Wide Analysis of Fertility and Production Traits "
    "in Italian Holstein Cattle"
)

JOURNAL = "PLoS ONE"

DOI = "10.1371/journal.pone.0080219"

POPULATION = "2,093 Italian Holstein proven bulls"

GENOTYPING_PLATFORM = "Illumina BovineSNP50 BeadChip"

SOURCE_ASSEMBLY = "UMD3.1"

SOURCE_TABLE = "Table 2"

TARGET_TRAIT = "Calving Interval (CI)"


# =====================================================================
# EXPECTED SNP IDENTIFIERS
# =====================================================================

EXPECTED_SNP_IDS = [
    "ARS-BFGL-NGS-102467",
    "BTA-72978-no-rs",
    "ARS-BFGL-NGS-8769",
    "Hapmap59517-rs29027550",
    "BTB-00974967",
]


# =====================================================================
# READ SOURCE
# =====================================================================

def read_source_text():

    if not SOURCE_TEXT.exists():

        raise FileNotFoundError(
            f"Source text file not found:\n{SOURCE_TEXT}"
        )

    text = SOURCE_TEXT.read_text(
        encoding="utf-8",
        errors="replace"
    )

    if not text.strip():

        raise ValueError(
            "Source text file is empty."
        )

    return text


# =====================================================================
# LOCATE TABLE 2 CI BLOCK
# =====================================================================

def locate_ci_block(text):

    lines = text.splitlines()

    # Locate Table 2.
    table2_index = None

    for i, line in enumerate(lines):

        if (
            "Table 2. List of the top SNP identified for each trait"
            in line
        ):

            table2_index = i
            break

    if table2_index is None:

        raise ValueError(
            "Could not locate Table 2."
        )

    # Locate CI heading after Table 2.
    ci_index = None

    for i in range(table2_index, len(lines)):

        if re.search(
            r"Calving Interval\s*\(CI\)",
            lines[i],
            flags=re.IGNORECASE
        ):

            ci_index = i
            break

    if ci_index is None:

        raise ValueError(
            "Could not locate Calving Interval (CI) in Table 2."
        )

    # Locate the next trait heading.
    nr56_index = None

    for i in range(ci_index + 1, len(lines)):

        if re.search(
            r"Non return rate\s*\(NR56\)",
            lines[i],
            flags=re.IGNORECASE
        ):

            nr56_index = i
            break

    if nr56_index is None:

        raise ValueError(
            "Could not locate the end of the CI section."
        )

    return lines, ci_index, nr56_index


# =====================================================================
# EXTRACT THE LEFT CI COLUMN
# =====================================================================

def get_left_column(line):
    """
    Table 2 is a two-column table.

    The CI data are in the left half of each line.
    The right half contains another trait.

    The PDF extraction uses approximately 85 characters
    for the left table column.

    We therefore retain only the left side.
    """

    return line[:85].rstrip()


# =====================================================================
# EXTRACT CI RECORDS
# =====================================================================

def extract_ci_records(lines, ci_index, nr56_index):

    # Numeric pattern.
    number = (
        r"[-+]?"
        r"(?:\d+(?:[.,]\d*)?|[.,]\d+)"
        r"(?:\s*[Ee][-+]?\d+)?"
    )

    numeric_pattern = re.compile(
        rf"\s*"
        rf"(\d+)\s+"
        rf"(\d+)\s+"
        rf"(\d+)\s+"
        rf"({number})\s+"
        rf"({number})\s+"
        rf"({number})"
    )

    records = []

    i = ci_index + 1

    while i < nr56_index:

        left = get_left_column(lines[i]).strip()

        # -------------------------------------------------------------
        # First record:
        #
        # ARS-BFGL-NGS-102467
        #
        # numerical values occur on the next line.
        # -------------------------------------------------------------

        if left.startswith("ARS-BFGL-NGS-102467"):

            snp_id = "ARS-BFGL-NGS-102467"

            numeric_line = get_left_column(
                lines[i + 1]
            ).strip()

            match = numeric_pattern.match(
                numeric_line
            )

            if not match:

                raise ValueError(
                    "Could not extract numerical row for "
                    "ARS-BFGL-NGS-102467."
                )

            records.append(
                build_record(
                    snp_id,
                    match
                )
            )

            i += 2
            continue

        # -------------------------------------------------------------
        # Second record
        # -------------------------------------------------------------

        if left.startswith("BTA-72978-no-rs"):

            snp_id = "BTA-72978-no-rs"

            match = numeric_pattern.search(
                left
            )

            if not match:

                raise ValueError(
                    "Could not extract numerical row for "
                    "BTA-72978-no-rs."
                )

            records.append(
                build_record(
                    snp_id,
                    match
                )
            )

            i += 1
            continue

        # -------------------------------------------------------------
        # Third record
        # -------------------------------------------------------------

        if left.startswith("ARS-BFGL-NGS-8769"):

            snp_id = "ARS-BFGL-NGS-8769"

            match = numeric_pattern.search(
                left
            )

            if not match:

                raise ValueError(
                    "Could not extract numerical row for "
                    "ARS-BFGL-NGS-8769."
                )

            records.append(
                build_record(
                    snp_id,
                    match
                )
            )

            i += 1
            continue

        # -------------------------------------------------------------
        # Fourth record.
        #
        # SNP name is split:
        #
        # Hapmap59517-
        # numerical row
        # rs29027550 ab
        #
        # The numerical row is the next line.
        # -------------------------------------------------------------

        if left.startswith("Hapmap59517-"):

            snp_id = "Hapmap59517-rs29027550"

            numeric_line = get_left_column(
                lines[i + 1]
            ).strip()

            match = numeric_pattern.match(
                numeric_line
            )

            if not match:

                raise ValueError(
                    "Could not extract numerical row for "
                    "Hapmap59517-rs29027550."
                )

            records.append(
                build_record(
                    snp_id,
                    match
                )
            )

            i += 3
            continue

        # -------------------------------------------------------------
        # Fifth record
        # -------------------------------------------------------------

        if left.startswith("BTB-00974967"):

            snp_id = "BTB-00974967"

            match = numeric_pattern.search(
                left
            )

            if not match:

                raise ValueError(
                    "Could not extract numerical row for "
                    "BTB-00974967."
                )

            records.append(
                build_record(
                    snp_id,
                    match
                )
            )

            i += 1
            continue

        i += 1

    return records


# =====================================================================
# BUILD RECORD
# =====================================================================

def build_record(snp_id, match):

    chromosome = "BTA" + match.group(1)

    position = int(
        match.group(2)
    )

    sample_n = int(
        match.group(3)
    )

    effect = (
        match.group(4)
        .replace(",", ".")
        .replace(" ", "")
    )

    p_value = (
        match.group(5)
        .replace(",", ".")
        .replace(" ", "")
    )

    maf = (
        match.group(6)
        .replace(",", ".")
        .replace(" ", "")
    )

    return {
        "Study": STUDY,
        "Title": TITLE,
        "Journal": JOURNAL,
        "DOI": DOI,
        "Population": POPULATION,
        "Genotyping_platform": GENOTYPING_PLATFORM,
        "Trait": TARGET_TRAIT,
        "SNP_ID": snp_id,
        "Chromosome_UMD3.1": chromosome,
        "Position_UMD3.1": position,
        "N": sample_n,
        "Effect": effect,
        "P_value": p_value,
        "MAF": maf,
        "Source_assembly": SOURCE_ASSEMBLY,
        "Source_table": SOURCE_TABLE,
    }


# =====================================================================
# VALIDATION
# =====================================================================

def validate_records(records):

    if len(records) != 5:

        raise ValueError(
            f"Expected exactly 5 CI records, "
            f"but extracted {len(records)}."
        )

    extracted_ids = [
        record["SNP_ID"]
        for record in records
    ]

    if set(extracted_ids) != set(EXPECTED_SNP_IDS):

        raise ValueError(
            "The extracted SNP identifiers do not match "
            "the expected five CI SNPs.\n"
            f"Expected: {EXPECTED_SNP_IDS}\n"
            f"Extracted: {extracted_ids}"
        )

    if len(set(extracted_ids)) != 5:

        raise ValueError(
            "Duplicate SNP identifiers detected."
        )

    for record in records:

        required = [
            "SNP_ID",
            "Chromosome_UMD3.1",
            "Position_UMD3.1",
            "N",
            "Effect",
            "P_value",
            "MAF",
        ]

        for field in required:

            if (
                record.get(field) is None
                or str(record[field]).strip() == ""
            ):

                raise ValueError(
                    f"Missing {field} for "
                    f"{record['SNP_ID']}"
                )

        if record["Trait"] != TARGET_TRAIT:

            raise ValueError(
                f"Incorrect trait for "
                f"{record['SNP_ID']}"
            )

        if record["Source_assembly"] != SOURCE_ASSEMBLY:

            raise ValueError(
                f"Incorrect source assembly for "
                f"{record['SNP_ID']}"
            )


# =====================================================================
# WRITE CSV
# =====================================================================

def write_output(records):

    OUTPUT_CSV.parent.mkdir(
        parents=True,
        exist_ok=True
    )

    fieldnames = [
        "Study",
        "Title",
        "Journal",
        "DOI",
        "Population",
        "Genotyping_platform",
        "Trait",
        "SNP_ID",
        "Chromosome_UMD3.1",
        "Position_UMD3.1",
        "N",
        "Effect",
        "P_value",
        "MAF",
        "Source_assembly",
        "Source_table",
    ]

    with OUTPUT_CSV.open(
        "w",
        newline="",
        encoding="utf-8"
    ) as handle:

        writer = csv.DictWriter(
            handle,
            fieldnames=fieldnames
        )

        writer.writeheader()

        writer.writerows(records)


# =====================================================================
# MAIN
# =====================================================================

def main():

    print("=" * 72)
    print("Minozzi et al. 2013 CI extraction")
    print("=" * 72)

    print(f"Source text : {SOURCE_TEXT}")
    print(f"Output CSV  : {OUTPUT_CSV}")
    print()

    text = read_source_text()

    print(
        f"Source text loaded successfully "
        f"({len(text):,} characters)."
    )

    lines, ci_index, nr56_index = (
        locate_ci_block(text)
    )

    print(
        f"Table 2 CI section located at "
        f"source-text lines "
        f"{ci_index + 1}-{nr56_index + 1}."
    )

    records = extract_ci_records(
        lines,
        ci_index,
        nr56_index
    )

    validate_records(records)

    write_output(records)

    print()
    print("Extraction completed successfully.")
    print()
    print(f"Records extracted : {len(records)}")
    print()
    print("Extracted CI records:")
    print("-" * 72)

    for record in records:

        print(
            f"{record['SNP_ID']} | "
            f"{record['Chromosome_UMD3.1']} | "
            f"{record['Position_UMD3.1']} | "
            f"N={record['N']} | "
            f"Effect={record['Effect']} | "
            f"P={record['P_value']} | "
            f"MAF={record['MAF']}"
        )

    print("-" * 72)
    print(f"Output: {OUTPUT_CSV}")
    print("Validation: PASS")
    print("=" * 72)


if __name__ == "__main__":

    try:

        main()

    except Exception as exc:

        print()
        print("ERROR:")
        print(exc)
        print()

        sys.exit(1)
