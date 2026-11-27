#!/usr/bin/env python3

import csv
import json
from pathlib import Path

BASE = Path(".")
GO_DIR = BASE / "12_candidate_gene_characterization" / "go_characterization"
RAW_DIR = GO_DIR / "raw"
QC_DIR = BASE / "10_quality_control" / "go_characterization"

INPUT = GO_DIR / "candidate_gene_go_annotations_complete.csv"
XREF_RAW = RAW_DIR / "ensembl_release116_gene_go_xrefs.json"
OLS_RAW = RAW_DIR / "ols_recovered_missing_go_terms.json"

OUTPUT = GO_DIR / "candidate_gene_go_annotations_final.csv"
QC_OUTPUT = QC_DIR / "candidate_gene_go_final_qc.csv"

EXPECTED_GENES = {
    "GDF9": "ENSBTAG00000009478",
    "BMP15": "ENSBTAG00000045782",
    "FSHR": "ENSBTAG00000032424",
    "LHCGR": "ENSBTAG00000016573",
    "AMH": "ENSBTAG00000073397",
    "ESR1": "ENSBTAG00000007159",
    "IGF1": "ENSBTAG00000011082",
}

RECOVERED_IDS = {
    "GO:0001228",
    "GO:0001541",
    "GO:0050821",
    "GO:0051117",
    "GO:0051123",
    "GO:1902430",
    "GO:1902894",
    "GO:1904075",
    "GO:2001237",
}

VALID_NAMESPACES = {
    "biological_process",
    "molecular_function",
    "cellular_component",
}


print("=" * 60)
print("FINAL GO NAMESPACE VALIDATION")
print("=" * 60)


# ------------------------------------------------------------
# LOAD THE 191 RECORD DATASET
# ------------------------------------------------------------

with open(INPUT, newline="", encoding="utf-8") as f:
    rows = list(csv.DictReader(f))

print(f"Input records: {len(rows)}")

if len(rows) != 191:
    raise SystemExit(
        f"ERROR: Expected 191 records but found {len(rows)}."
    )


# ------------------------------------------------------------
# LOAD THE NINE PREVIOUSLY RECOVERED GO TERM RECORDS
# ------------------------------------------------------------

with open(OLS_RAW, encoding="utf-8") as f:
    ols_data = json.load(f)


print(f"Recovered GO metadata records: {len(ols_data)}")


if set(ols_data.keys()) != RECOVERED_IDS:
    print("Expected recovered IDs:")
    print(sorted(RECOVERED_IDS))
    print("Found recovered IDs:")
    print(sorted(ols_data.keys()))
    raise SystemExit(
        "ERROR: Recovered GO ID set does not match expected set."
    )


# ------------------------------------------------------------
# INSPECT THE EXISTING RECOVERED METADATA
# ------------------------------------------------------------

print()
print("Recovered GO terms:")

for go_id in sorted(RECOVERED_IDS):

    record = ols_data[go_id]

    if isinstance(record, dict):

        name = (
            record.get("GO_Name")
            or record.get("label")
            or ""
        )

        namespace = (
            record.get("GO_Namespace")
            or record.get("namespace")
            or ""
        )

        print(
            f"{go_id}: "
            f"{name} | "
            f"namespace={namespace or '[not stored]'}"
        )


# ------------------------------------------------------------
# APPLY ONLY VALID EXISTING NAMESPACE VALUES
# ------------------------------------------------------------

for row in rows:

    go_id = row["GO_ID"]

    if go_id not in RECOVERED_IDS:
        continue

    record = ols_data[go_id]

    namespace = ""

    if isinstance(record, dict):
        namespace = (
            record.get("GO_Namespace")
            or record.get("namespace")
            or ""
        )

    if namespace in VALID_NAMESPACES:
        row["GO_Namespace"] = namespace


# ------------------------------------------------------------
# FINAL DATASET INTEGRITY
# ------------------------------------------------------------

unique_go = {
    row["GO_ID"]
    for row in rows
}

gene_ids = {
    row["Ensembl_Gene_ID"]
    for row in rows
}

gene_go_pairs = [
    (
        row["Ensembl_Gene_ID"],
        row["GO_ID"]
    )
    for row in rows
]

duplicate_count = (
    len(gene_go_pairs)
    - len(set(gene_go_pairs))
)

recovered_present = (
    RECOVERED_IDS.issubset(unique_go)
)

gene_id_pass = (
    gene_ids == set(EXPECTED_GENES.values())
)

namespace_count = sum(
    1
    for row in rows
    if row.get("GO_Namespace", "").strip()
)

namespace_valid = all(
    row.get("GO_Namespace", "").strip()
    in VALID_NAMESPACES
    for row in rows
)


# ------------------------------------------------------------
# COMPARE AGAINST ORIGINAL ENSEMBL XREF ASSOCIATIONS
# ------------------------------------------------------------

with open(XREF_RAW, encoding="utf-8") as f:
    xref = json.load(f)


expected_pairs = set()

for gene_id in EXPECTED_GENES.values():

    for item in xref.get(gene_id, []):

        go_id = (
            item.get("GO_ID")
            or item.get("id")
        )

        if go_id:
            expected_pairs.add(
                (d, go_id)
            )


observed_pairs = set(gene_go_pairs)

association_set_pass = (
    observed_pairs == expected_pairs
)


# ------------------------------------------------------------
# WRITE FINAL DATASET
# ------------------------------------------------------------

fieldnames = list(rows[0].keys())

with open(OUTPUT, "w", newline="", encoding="utf-8") as f:

    writer = csv.writer(
        f,
        fieldnames=fieldnames
    )

    writer.writeheader()
    writer.writerows(rows)


# -----------------------------------------------------
# QC
# ------------------------------------------------------------

qc = [

    (
        "Final association record count",
        len(rows),
        191,
        len(rows) == 191
    ),

    (
        "Unique GO term count",
        len(unique_go),
        159,
        len(unique_go) == 159
    ),

    (
        "Candidate gene count",
        len(gene_ids),
        7,
        gene_id_pass
    ),

    (
        "Recovered GO IDs present",
        len(RECOVERED_IDS & unique_go),
        9,
        recovered_present
    ),

    (
        "GO namespace records populated",
        namespace_count,
        191,
        namespace_count == 191
    ),

    (
        "GO namespaces valid",
        namespace_count,
        191,
        namespace_valid
    ),

    (
        "Duplicate gene-GO associations",
        duplicate_count,
        0,
        duplicate_count == 0
    ),

    (
        "Original Ensembl gene-GO association set preserved",
        len(observed_pairs),
        len(expected_pairs),
        association_set_pass
    ),
]


with open(QC_OUTPUT, "w", newline="", encoding="utf-8") as f:

    writer = csv.writer(f)

    writer.writerow([
        "QC_Check",
        "Observed",
        "Expected",
        "Status"
    ])

    for name, observed, expected, passed in qc:

        writer.writerow([
            name,
            observed,
            expected,
            "PASS" if passed else "FAIL"
        ])


# ------------------------------------------------------------
# DISPLAY FINAL QC
# -----------------------------------------------------

print()
print("=" * 60)
print("FINC")
print("=" * 60)

for name, observed, expected, passed in qc:

    print(
        f"{name}: "
        f"{'PASS' if passed else 'FAIL'} | "
        f"observed={observed} | "
        f"expected={expected}"
    )


print()
print(f"Final dataset: {OUTPUT}")
print(f"Final QC:      {QC_OUTPUT}")


if all(item[3] for item in qc):

    print()
    print("=" * 60)
    print("5.4.2 GO CHARACTERIZATION DATASET: COMPLETE")
    print("=" * 60)

else:

    print()
    print("=" * 60)
    print("5.4.2 GO CHARACTZATION: QC NOT YET COMPLETE")
    print("=" * 60)

    raise SystemExit(1)
