from pathlib import Path
import pandas as pd


# ============================================================
# Atashi et al. (2020) CI Supplementary Data Inventory
# Purpose: Inventory and baseline QC of the 10 extracted
# supplementary Excel files.
# Raw and extracted source files are not modified.
# ============================================================

PROJECT_DIR = Path.home() / "Msc_Bioinformatics/notebooks/thesis/Phase4_Bioinformatics"

INPUT_DIR = (
    PROJECT_DIR
    / "08_public_datasets"
    / "CI_GWAS"
    / "Atashi_2020"
    / "extracted"
)

OUTPUT_DIR = PROJECT_DIR / "10_quality_control"

OUTPUT_FILE = OUTPUT_DIR / "Atashi_CI_supplement_inventory_qc.csv"


REQUIRED_COLUMNS = [
    "Start SNP number or SNP name for the window",
    "End SNP number or SNP name for the window",
    "window size (number of SNP)",
    "Start (ChrNumber)",
    "start (Position) for the window",
    "End (ChrNumber)",
    "end (Position) for the window",
]


def main():
    OUTPUT_DIR.mkdir(parents=True, exist_ok=True)

    files = sorted(INPUT_DIR.glob("*.xlsx"))

    if len(files) != 10:
        raise ValueError(
            f"Expected 10 Atashi Excel files, but found {len(files)}."
        )

    records = []

    for file in files:
        df = pd.read_excel(file)

        missing_columns = [
            column for column in REQUIRED_COLUMNS
            if column not in df.columns
        ]

        if missing_columns:
            raise ValueError(
                f"{file.name} is missing required columns: {missing_columns}"
            )

        variance_column = [
            column
            for column in df.columns
            if column.startswith("variance explained")
        ]

        if len(variance_column) != 1:
            raise ValueError(
                f"{file.name}: expected exactly one variance-explained "
                f"column, found {len(variance_column)}."
            )

        variance_column = variance_column[0]

        start_chr = df["Start (ChrNumber)"].dropna().astype(str).unique()
        end_chr = df["End (ChrNumber)"].dropna().astype(str).unique()

        window_sizes = (
            pd.to_numeric(
                df["window size (number of SNP)"],
                errors="coerce"
            )
            .dropna()
            .unique()
        )

        missing_total = int(df.isna().sum().sum())

        variance_numeric = pd.to_numeric(
            df[variance_column],
            errors="coerce"
        )

        records.append({
            "File": file.name,
            "Parity": (
                "Primiparous"
                if file.name.startswith("Primiparous")
                else "Multiparous"
            ),
            "Rows": len(df),
            "Columns": len(df.columns),
            "Sheet": pd.ExcelFile(file).sheet_names[0],
            "Window_sizes": ",".join(
                str(int(x)) for x in sorted(window_sizes)
            ),
            "Start_chromosomes": ",".join(sorted(start_chr)),
            "End_chromosomes": ",".join(sorted(end_chr)),
            "Missing_values": missing_total,
            "Variance_column": variance_column,
            "Variance_numeric_values": int(variance_numeric.notna().sum()),
            "Variance_min": variance_numeric.min(),
            "Variance_max": variance_numeric.max(),
            "Status": "PASS",
        })

    inventory = pd.DataFrame(records)

    inventory.to_csv(OUTPUT_FILE, index=False)

    print("=" * 70)
    print("Atashi et al. (2020) CI Supplementary Data Inventory")
    print("=" * 70)
    print(f"Files inspected: {len(files)}")
    print(f"Output: {OUTPUT_FILE}")
    print()
    print(inventory.to_string(index=False))
    print()
    print("OVERALL STATUS: PASS")


if __name__ == "__main__":
    main()
