from pathlib import Path
import pandas as pd


# ============================================================
# Atashi et al. (2020) CI Associated Window Extraction
#
# Study:
# A Genome-Wide Association Study for Calving Interval
# in Holstein Dairy Cows Using Weighted Single-Step
# Genomic BLUP Approach.
#
# Primary criterion reported by the study:
# 50 adjacent SNP windows explaining >= 0.20%
# of total additive genetic variance.
#
# Raw/extracted source files are not modified.
# ============================================================

PROJECT_DIR = Path.home() / "Msc_Bioinformatics/notebooks/thesis/Phase4_Bioinformatics"

INPUT_DIR = (
    PROJECT_DIR
    / "08_public_datasets"
    / "CI_GWAS"
    / "Atashi_2020"
    / "extracted"
)

OUTPUT_DIR = (
    PROJECT_DIR
    / "08_public_datasets"
    / "CI_GWAS"
    / "Atashi_2020"
)

QC_DIR = PROJECT_DIR / "10_quality_control"

OUTPUT_FILE = OUTPUT_DIR / "Atashi_CI_50SNP_associated_windows.csv"
QC_FILE = QC_DIR / "Atashi_CI_50SNP_associated_windows_qc.csv"

THRESHOLD = 0.20


REQUIRED_COLUMNS = [
    "Start SNP number or SNP name for the window",
    "End SNP number or SNP name for the window",
    "window size (number of SNP)",
    "Start (ChrNumber)",
    "start (Position) for the window",
    "End (ChrNumber)",
    "end (Position) for the window",
]


def process_file(file_path, parity):

    df = pd.read_excel(file_path)

    missing_columns = [
        column for column in REQUIRED_COLUMNS
        if column not in df.columns
    ]

    if missing_columns:
        raise ValueError(
            f"{file_path.name} is missing columns: {missing_columns}"
        )

    variance_columns = [
        column
        for column in df.columns
        if column.startswith("variance explained")
    ]

    if len(variance_columns) != 1:
        raise ValueError(
            f"{file_path.name}: expected one variance column."
        )

    variance_column = variance_columns[0]

    df["Variance_explained_percent"] = pd.to_numeric(
        df[variance_column],
        errors="coerce"
    )

    df["Window_size"] = pd.to_numeric(
        df["window size (number of SNP)"],
        errors="coerce"
    )

    df["Parity"] = parity
    df["Source_file"] = file_path.name

    selected = df[
        (df["Window_size"] == 50)
        & (df["Variance_explained_percent"] >= THRESHOLD)
    ].copy()

    return selected


def main():

    QC_DIR.mkdir(parents=True, exist_ok=True)

    primiparous_file = INPUT_DIR / "Primiparous50.xlsx"
    multiparous_file = INPUT_DIR / "Multiparous50.xlsx"

    if not primiparous_file.exists():
        raise FileNotFoundError(primiparous_file)

    if not multiparous_file.exists():
        raise FileNotFoundError(multiparous_file)

    primiparous = process_file(
        primiparous_file,
        "Primiparous"
    )

    multiparous = process_file(
        multiparous_file,
        "Multiparous"
    )

    combined = pd.concat(
        [primiparous, multiparous],
        ignore_index=True
    )

    # Basic QC
    qc_records = []

    qc_records.append({
        "Check": "Source files",
        "Result": 2,
        "Expected": 2,
        "Status": "PASS"
    })

    qc_records.append({
        "Check": "Primiparous associated windows",
        "Result": len(primiparous),
        "Expected": ">=0",
        "Status": "PASS"
    })

    qc_records.append({
        "Check": "Multiparous associated windows",
        "Result": len(multiparous),
        "Expected": ">=0",
        "Status": "PASS"
    })

    qc_records.append({
        "Check": "Combined associated windows",
        "Result": len(combined),
        "Expected": ">=0",
        "Status": "PASS"
    })

    qc_records.append({
        "Check": "Missing variance values",
        "Result": int(
            combined["Variance_explained_percent"].isna().sum()
        ),
        "Expected": 0,
        "Status": (
            "PASS"
            if combined["Variance_explained_percent"].notna().all()
            else "FAIL"
        )
    })

    qc_records.append({
        "Check": "Window size",
        "Result": int(
            (combined["Window_size"] == 50).sum()
        ),
        "Expected": len(combined),
        "Status": (
            "PASS"
            if (combined["Window_size"] == 50).all()
            else "FAIL"
        )
    })

    qc_records.append({
        "Check": "Threshold",
        "Result": int(
            (combined["Variance_explained_percent"] >= THRESHOLD).sum()
        ),
        "Expected": len(combined),
        "Status": (
            "PASS"
            if (
                combined["Variance_explained_percent"] >= THRESHOLD
            ).all()
            else "FAIL"
        )
    })

    qc = pd.DataFrame(qc_records)

    if not qc["Status"].eq("PASS").all():
        raise ValueError("Atashi associated-window QC failed.")

    combined.to_csv(OUTPUT_FILE, index=False)
    qc.to_csv(QC_FILE, index=False)

    print("=" * 70)
    print("Atashi CI Associated Window Extraction")
    print("=" * 70)
    print(f"Threshold: >= {THRESHOLD}%")
    print(f"Primiparous windows: {len(primiparous)}")
    print(f"Multiparous windows: {len(multiparous)}")
    print(f"Combined windows: {len(combined)}")
    print()
    print(f"Output: {OUTPUT_FILE}")
    print(f"QC:     {QC_FILE}")
    print()
    print("OVERALL STATUS: PASS")


if __name__ == "__main__":
    main()
