#!/usr/bin/env python3

from pathlib import Path
import csv
import gzip
import re
import sys


BASE = Path(__file__).resolve().parent.parent
GEO_DIR = BASE / "08_public_datasets" / "GSE74076"
OUT_DIR = BASE / "12_candidate_gene_characterization"
QC_DIR = BASE / "10_quality_control"

MATRIX_OUTPUT = OUT_DIR / "GSE74076_full_count_matrix.csv"
METADATA_OUTPUT = OUT_DIR / "GSE74076_full_count_metadata.csv"
QC_OUTPUT = QC_DIR / "GSE74076_full_count_matrix_qc.csv"


EXPECTED_SAMPLES = 26
EXPECTED_GENES = 24616


def classify_sample(sample_name):
    if sample_name.startswith("Endo_H"):
        return "Endometrium", "High fertility"

    if sample_name.startswith("Endo_L"):
        return "Endometrium", "Low fertility"

    if sample_name.startswith("CL_H"):
        return "Corpus luteum", "High fertility"

    if sample_name.startswith("CL_L"):
        return "Corpus luteum", "Low fertility"

    raise ValueError(f"Unrecognized sample name: {sample_name}")


def get_sample_files():
    files = sorted(GEO_DIR.glob("*.txt.gz"))

    if len(files) != EXPECTED_SAMPLES:
        raise RuntimeError(
            f"Expected {EXPECTED_SAMPLES} sample files, found {len(files)}"
        )

    return files


def read_count_file(path):
    counts = {}

    with gzip.open(path, "rt") as handle:
        header = handle.readline().strip().split()

        if len(header) != 2:
            raise ValueError(f"Unexpected header in {path.name}: {header}")

        if header[0] != "bovine_gene_id":
            raise ValueError(
                f"Unexpected gene ID column in {path.name}: {header[0]}"
            )

        sample_name = header[1]

        for line_number, line in enumerate(handle, start=2):
            parts = line.strip().split()

            if not parts:
                continue

            if len(parts) != 2:
                raise ValueError(
                    f"Unexpected number of columns in {path.name} "
                    f"at line {line_number}: {parts}"
                )

            gene_id, count = parts

            if gene_id in counts:
                raise ValueError(
                    f"Duplicate gene ID {gene_id} in {path.name}"
                )

            try:
                count = int(count)
            except ValueError:
                raise ValueError(
                    f"Non-integer count for {gene_id} in {path.name}: {count}"
                )

            if count < 0:
                raise ValueError(
                    f"Negative count for {gene_id} in {path.name}: {count}"
                )

            counts[gene_id] = count

    return sample_name, counts


def main():

    sample_files = get_sample_files()

    sample_names = []
    sample_counts = {}
    gene_sets = []

    for path in sample_files:
        sample_name, counts = read_count_file(path)

        if sample_name in sample_names:
            raise RuntimeError(
                f"Duplicate sample name detected: {sample_name}"
            )

        sample_names.append(sample_name)
        sample_counts[sample_name] = counts
        gene_sets.append(set(counts.keys()))

    common_genes = set.intersection(*gene_sets)
    union_genes = set.union(*gene_sets)

    if len(common_genes) != len(union_genes):
        raise RuntimeError(
            "Gene ID sets differ between samples. "
            f"Common genes: {len(common_genes)}; "
            f"Union genes: {len(union_genes)}"
        )

    genes = sorted(common_genes)

    if len(genes) != EXPECTED_GENES:
        raise RuntimeError(
            f"Expected {EXPECTED_GENES} genes, found {len(genes)}"
        )

    # Write full count matrix.
    with MATRIX_OUTPUT.open("w", newline="") as handle:
        writer = csv.writer(handle)

        writer.writerow(["Gene_ID"] + sample_names)

        for gene_id in genes:
            writer.writerow(
                [gene_id]
                + [sample_counts[sample][gene_id] for sample in sample_names]
            )

    # Write metadata.
    with METADATA_OUTPUT.open("w", newline="") as handle:
        writer = csv.writer(handle)

        writer.writerow(
            [
                "Sample",
                "Tissue",
                "Fertility_Group",
                "Source_Dataset",
            ]
        )

        for sample in sample_names:
            tissue, fertility = classify_sample(sample)

            writer.writerow(
                [
                    sample,
                    tissue,
                    fertility,
                    "GSE74076",
                ]
            )

    # QC.
    tissue_counts = {}
    fertility_counts = {}

    for sample in sample_names:
        tissue, fertility = classify_sample(sample)

        tissue_counts[tissue] = tissue_counts.get(tissue, 0) + 1
        fertility_counts[fertility] = fertility_counts.get(fertility, 0) + 1

    qc_rows = []

    qc_rows.append(
        {
            "QC_Item": "Expression sample records",
            "Value": len(sample_names),
            "Expected": EXPECTED_SAMPLES,
            "Status": (
                "PASS"
                if len(sample_names) == EXPECTED_SAMPLES
                else "FAIL"
            ),
        }
    )

    qc_rows.append(
        {
            "QC_Item": "Expression genes",
            "Value": len(genes),
            "Expected": EXPECTED_GENES,
            "Status": (
                "PASS"
                if len(genes) == EXPECTED_GENES
                else "FAIL"
            ),
        }
    )

    qc_rows.append(
        {
            "QC_Item": "Duplicate sample names",
            "Value": len(sample_names) - len(set(sample_names)),
            "Expected": 0,
            "Status": (
                "PASS"
                if len(sample_names) == len(set(sample_names))
                else "FAIL"
            ),
        }
    )

    qc_rows.append(
        {
            "QC_Item": "Endometrium samples",
            "Value": tissue_counts.get("Endometrium", 0),
            "Expected": 14,
            "Status": (
                "PASS"
                if tissue_counts.get("Endometrium", 0) == 14
                else "FAIL"
            ),
        }
    )

    qc_rows.append(
        {
            "QC_Item": "Corpus luteum samples",
            "Value": tissue_counts.get("Corpus luteum", 0),
            "Expected": 12,
            "Status": (
                "PASS"
                if tissue_counts.get("Corpus luteum", 0) == 12
                else "FAIL"
            ),
        }
    )

    qc_rows.append(
        {
            "QC_Item": "High fertility samples",
            "Value": fertility_counts.get("High fertility", 0),
            "Expected": 15,
            "Status": (
                "PASS"
                if fertility_counts.get("High fertility", 0) == 15
                else "FAIL"
            ),
        }
    )

    qc_rows.append(
        {
            "QC_Item": "Low fertility samples",
            "Value": fertility_counts.get("Low fertility", 0),
            "Expected": 11,
            "Status": (
                "PASS"
                if fertility_counts.get("Low fertility", 0) == 11
                else "FAIL"
            ),
        }
    )

    overall = all(row["Status"] == "PASS" for row in qc_rows)

    qc_rows.append(
        {
            "QC_Item": "Overall GSE74076 full count matrix QC",
            "Value": "PASS" if overall else "FAIL",
            "Expected": "PASS",
            "Status": "PASS" if overall else "FAIL",
        }
    )

    with QC_OUTPUT.open("w", newline="") as handle:
        writer = csv.DictWriter(
            handle,
            fieldnames=["QC_Item", "Value", "Expected", "Status"],
        )

        writer.writeheader()
        writer.writerows(qc_rows)

    print("=== GSE74076 FULL COUNT MATRIX ===")
    print(f"Samples: {len(sample_names)}")
    print(f"Genes: {len(genes)}")
    print()
    print("Tissue distribution:")

    for tissue, count in tissue_counts.items():
        print(f"  {tissue}: {count}")

    print()
    print("Fertility group distribution:")

    for group, count in fertility_counts.items():
        print(f"  {group}: {count}")

    print()
    print(f"Count matrix: {MATRIX_OUTPUT}")
    print(f"Metadata: {METADATA_OUTPUT}")
    print(f"QC: {QC_OUTPUT}")
    print(f"Overall QC: {'PASS' if overall else 'FAIL'}")


if __name__ == "__main__":
    main()
