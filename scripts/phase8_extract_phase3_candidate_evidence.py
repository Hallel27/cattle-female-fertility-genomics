#!/usr/bin/env python3

import json
from pathlib import Path
import pandas as pd


# ============================================================
# PHASE 8 — RECOVER AUTHORITATIVE PHASE 3 CANDIDATE EVIDENCE
# ============================================================

from project_paths import get_thesis_dir
THESIS_ROOT = get_thesis_dir()

NOTEBOOK = THESIS_ROOT / "systematic_Review_Data_Audit_new.ipynb"

SOURCE_CSV = (
    THESIS_ROOT
    / "Phase4_Bioinformatics"
    / "12_candidate_gene_characterization"
    / "phase8_candidate_level_evidence"
    / "candidate_level_review_evidence.csv"
)

OUTPUT_DIR = (
    THESIS_ROOT
    / "Phase4_Bioinformatics"
    / "12_candidate_gene_characterization"
    / "phase8_candidate_level_evidence"
)

OUTPUT_FILE = OUTPUT_DIR / "phase3_candidate_evidence_for_phase8.csv"
QC_FILE = OUTPUT_DIR / "phase3_candidate_evidence_for_phase8_qc.csv"


CANDIDATE_GENES = [
    "GDF9",
    "BMP15",
    "FSHR",
    "LHCGR",
    "AMH",
    "ESR1",
    "IGF1",
]


EXPECTED_RECORDS = 9


# ============================================================
# 1. LOAD CORRECTED CANDIDATE × STUDY × TRAIT RECORDS
# ============================================================

if not SOURCE_CSV.exists():
    raise FileNotFoundError(
        f"Corrected candidate evidence file not found:\n{SOURCE_CSV}"
    )

candidate = pd.read_csv(SOURCE_CSV)

required_candidate_columns = [
    "Study ID",
    "Author",
    "Candidate Gene",
    "Trait",
    "Mapping Source",
    "Mapping Status",
]

missing = [
    c for c in required_candidate_columns
    if c not in candidate.columns
]

if missing:
    raise ValueError(
        f"Missing required columns in corrected candidate evidence: {missing}"
    )

candidate = candidate[
    required_candidate_columns
].copy()

candidate["Candidate Gene"] = (
    candidate["Candidate Gene"]
    .astype(str)
    .str.strip()
    .replace({"IGF-I": "IGF1"})
)

candidate["Trait"] = (
    candidate["Trait"]
    .astype(str)
    .str.strip()
)


# ============================================================
# 2. STRICT RECORD-LEVEL QC
# ============================================================

if len(candidate) != EXPECTED_RECORDS:
    raise ValueError(
        f"Expected {EXPECTED_RECORDS} corrected candidate records, "
        f"found {len(candidate)}."
    )

if not set(candidate["Candidate Gene"]).issubset(set(CANDIDATE_GENES)):
    raise ValueError(
        "Unexpected candidate gene detected."
    )

if candidate[
    ["Study ID", "Candidate Gene", "Trait"]
].duplicated().any():
    raise ValueError(
        "Duplicate Study × Candidate × Trait record detected."
    )

unexpected_traits = set(candidate["Trait"]) - {"AFC", "CI", "DO"}

if unexpected_traits:
    raise ValueError(
        f"Unexpected traits detected: {unexpected_traits}"
    )


# ============================================================
# 3. LOAD THE NOTEBOOK
# ============================================================

if not NOTEBOOK.exists():
    raise FileNotFoundError(
        f"Authoritative Phase 3 notebook not found:\n{NOTEBOOK}"
    )

with open(NOTEBOOK, "r", encoding="utf-8") as handle:
    notebook = json.load(handle)


cells = notebook.get("cells", [])


# ============================================================
# 4. LOCATE FINAL PHASE 3I CANDIDATE INTEGRATION CELL
# ============================================================

candidate_integrated_cells = []

for index, cell in enumerate(cells):

    if cell.get("cell_type") != "code":
        continue

    source = "".join(cell.get("source", []))

    if (
        "candidate_integrated" in source
        and "Significance Classification" in source
        and "Final Direction" in source
        and "Association Strength" in source
        and "Strength of Evidence" in source
    ):
        candidate_integrated_cells.append(index)


if not candidate_integrated_cells:
    raise RuntimeError(
        "No Phase 3 candidate_integrated cell containing the "
        "required evidence fields was found."
    )


# Use the latest such cell because the notebook contains
# historical versions of the candidate analysis.
target_cell_index = candidate_integrated_cells[-1]

target_cell = cells[target_cell_index]

print("=" * 75)
print("PHASE 8 — PHASE 3 CANDIDATE EVIDENCE RECOVERY")
print("=" * 75)
print()
print("Notebook:", NOTEBOOK)
print("Selected Phase 3 cell index:", target_cell_index)
print()
print("The latest candidate-integrated Phase 3 cell was selected.")
print("No Phase 3 classification is being recreated here.")


# ============================================================
# 5. SEARCH NOTEBOOK OUTPUTS FOR THE AUTHORITATIVE TABLE
# ============================================================

required_evidence_fields = [
    "Study ID",
    "Author",
    "Candidate Gene",
    "Trait",
    "Association Strength",
    "Strength of Evidence",
    "Significance Classification",
    "Final Direction",
]


def output_text(output):
    """
    Convert standard notebook output fields into text.
    """
    pieces = []

    if "text" in output:
        value = output["text"]
        if isinstance(value, list):
            pieces.extend(value)
        else:
            pieces.append(value)

    data = output.get("data", {})

    for key, value in data.items():
        if key in (
            "text/plain",
            "text/html",
            "text/markdown",
        ):
            if isinstance(value, list):
                pieces.extend(value)
            else:
                pieces.append(value)

    return "\n".join(str(x) for x in pieces)


all_outputs = []

for index, cell in enumerate(cells):

    if cell.get("cell_type") != "code":
        continue

    source = "".join(cell.get("source", []))

    if "candidate_integrated" not in source:
        continue

    for output in cell.get("outputs", []):
        text = output_text(output)

        if text:
            all_outputs.append(
                {
                    "cell_index": index,
                    "text": text,
                }
            )


print()
print("Candidate-integrated notebook outputs found:", len(all_outputs))


# ============================================================
# 6. REPORT WHETHER THE EXECUTED TABLE IS STORED
# ============================================================

if not all_outputs:

    print()
    print(
        "No executed candidate-integrated dataframe output is stored "
        "in the notebook JSON."
    )
    print()
    print(
        "Therefore this script will NOT manufacture or infer "
        "classification values."
    )
    print()
    print(
        "The source notebook contains the Phase 3 construction, "
        "but the executed dataframe values are not embedded here."
    )

    raise RuntimeError(
        "STOP: Phase 3 candidate-integrated output is not stored "
        "as executable notebook output. No evidence values were "
        "imputed."
    )


# ============================================================
# 7. DISPLAY AVAILABLE SOURCE OUTPUT FOR CONTROLLED RECOVERY
# ============================================================

for item in all_outputs:
    print()
    print("-" * 75)
    print("SOURCE CELL:", item["cell_index"])
    print("-" * 75)
    print(item["text"][:12000])


print()
print("=" * 75)
print("STOPPED BEFORE WRITING OUTPUT")
print("=" * 75)
print()
print(
    "The source output has been located. No Phase 8 evidence "
    "classification has been generated or altered."
)
