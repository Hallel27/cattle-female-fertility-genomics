#!/usr/bin/env python3

import csv
import json
from pathlib import Path

BASE = Path(".")
GO_DIR = BASE / "12_candidate_gene_characterization" / "go_characterization"
RAW_DIR = GO_DIR / "raw"
QC_DIR = BASE / "10_quality_control" / "go_characterization"

INPUT = GO_DIR / "candidate_gene_go_annotations_complete.csv"
XREF = RAW_DIR / "ensembl_release116_gene_go_xrefs.json"
NAMESPACE = RAW_DIR / "quickgo_recovered_namespaces.json"

OUTPUT = GO_DIR / "candidate_gene_go_annotations_final.csv"
QC = QC_DIR / "candidate_gene_go_final_qc.csv"

EXPECTED_GENES = {
    "GDF9": "ENSBTAG00000009478",
    "BMP15": "ENSBTAG00000045782",
    "FSHR": "ENSBTAG00000032424",
    "LHCGR": "ENSBTAG00000016573",
    "AMH": "ENSBTAG00000073397",
    "ESR1": "ENSBTAG00000007159",
    "IGF1": "ENSBTAG00000011082",
}

EXPECTED_RECOVERED = {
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

# ------------------------------------------------------------
# LOAD
# ------------------------------------------------------------

with open(INPUT, newline="", encoding="utf-8") as f:
    rows = list(csv.DictReader(f))

with open(NAMESPACE, encoding="utf-8") as f:
    namespace_data = json.load(f)

with open(XREF, encoding="utf-8") as f:
    xref = json.load(f)

print("=" * 60)
print("FINAL GO DATASET MERGE AND QC")
print("=" * 60)

print(f"Input association records: {len(rows)}")
print(f"QuickGO namespace records: {len(namespace_data)}")

# ------------------------------------------------------------
# VALIDATE QUICKGO RECOVERY BEFORE MERGING
# ------------------------------------------------------------

if set(namespace_data) != EXPECTED_RECOVERED:
    raise SystemExit(
        "ERROR: QuickGO GO ID set does not exactly match the "
        "nine expected recovered GO IDs."
    )

for go_id in EXPECTED_RECOVERED:
    namespace = namespace_data[go_id].get("GO_Namespace", "")

    if namespace not in VALID_NAMESPACES:
        raise SystemExit(
            f"ERROR: Invalid namespace for {go_id}: {namespace}"
        )

print("QuickGO recovered GO ID set: PASS")
print("QuickGO namespace validation: PASS")

# ------------------------------------------------------------
# MERGE NAMESPACE ONLY
# ------------------------------------------------------------

merged_count = 0

for row in rows:

    go_id = row["GO_ID"]

    if go_id in namespace_data:

        row["GO_Namespace"] = namespace_data[go_id]["GO_Namespace"]

        if not row.get("GO_Name", "").strip():
            row["GO_Name"] = namespace_data[go_id]["GO_Name"]

        merged_count += 1

print(f"Namespaces merged into records: {merged_count}")

if merged_count != 9:
    raise SystemExit(
        f"ERROR: Expected to merge 9 namespace records, "
        f"but merged {merged_count}."
    )

# ------------------------------------------------------------
# BASIC DATASET QC
# ------------------------------------------------------------

unique_go = {row["GO_ID"] for row in rows}

gene_ids = {
    row["Ensembl_Gene_ID"]
    for row in rows
}

gene_go_pairs = {
    (
        row["Ensembl_Gene_ID"],
        row["GO_ID"]
    )
    for row in rows
}

duplicate_count = len(rows) - len(gene_go_pairs)

namespace_count = sum(
    bool(row.get("GO_Namespace", "").strip())
    for row in rows
)

invalid_namespace_count = sum(
    row.get("GO_Namespace", "").strip()
    not in VALID_NAMESPACES
    for row in rows
)

# ------------------------------------------------------------
# ORIGINAL ENSEMBL ASSOCIATION SET
# ------------------------------------------------------------

expected_pairs = set()

for gene_symbol, record in xref.items():

    gene_id = record.get("Ensembl_Gene_ID")

    if not gene_id:
        continue

    for item in record.get("response", []):

        go_id = item.get("primary_id") or item.get("display_id")

        if go_id and go_id.startswith("GO:"):
            expected_pairs.add((gene_id, go_id))

observed_pairs = {
    (
        row["Ensembl_Gene_ID"],
        row["GO_ID"]
    )
    for row in rows
}

# -----------------------------------------------------
# QC CHECKS
# ------------------------------------------------------------

checks = [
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
        gene_ids == set(EXPECTED_GENES.values())
    ),
    (
        "Recovered GO IDs present",
        len(EXPECTED_RECOVERED & unique_go),
        9,
        EXPECTED_RECOVERED.issubset(unique_go)
    ),
    (
        "GO namespace records populated",
        namespace_count,
        191,
        namespace_count == 191
    ),
    (
        "Invalid GO namespaces",
        invalid_namespace_count,
        0,
        invalid_namespace_count == 0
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
        observed_pairs == expected_pairs
    ),
]

# ------------------------------------------------------------
# SAVE FINAL DATASET
# ------------------------------------------------------------

fieldnames = list(rows[0].keys())

with open(OUTPUT, "w", newline="", encoding="utf-8") as f:

    writer = csv.DictWriter(f, fieldnames=fieldnames)
    writer.writeheader()
    writer.writerows(rows)

# ------------------------------------------------------------
# SAVE FINAL QC
# ------------------------------------------------------------

with open(QC, "w", newline="", encoding="utf-8") as f:

    writer = csv.writer(f)

    writer.writerow([
        "QC_Check",
        "Observed",
        "Expected",
        "Status"
    ])

    for name, observed, expected, passed in checks:

        writer.writerow([
            name,
            observed,
            expected,
            "PASS" if passed else "FAIL"
        ])

# ------------------------------------------------------------
# DISPLAY
# ------------------------------------------------------------

print()
print("=" * 60)
print("FINAL QC")
print("=" * 60)

for name, observed, expected, passed in checks:

    print(
        f"{name}: "
        f"{'PASS' if passed else 'FAIL'} | "
        f"observed={observed} | "
        f"expected={expected}"
    )

print()
print(f"Final dataset: {OUTPUT}")
print(f"Final QC:      {QC}")

if all(check[3] for check in checks):

    print()
    print("=" * 60)
    print("5.4.2 GO CHARACTERIZATION: COMPLETE")
    print("=" * 60)

else:

    print()
    print("=" * 60)
    print("5.4.2 GO CHARACTERIZATION: QC FAILED")
    print("=" * 60)

    raise SystemExit(1)
