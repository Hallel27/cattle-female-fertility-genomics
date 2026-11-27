#!/usr/bin/env python3

import csv
import os
from collections import Counter


BASE = os.path.expanduser(
    "~/Msc_Bioinformatics/notebooks/thesis/Phase4_Bioinformatics"
)

VEP_FILE = os.path.join(
    BASE,
    "06_variants/vep_input/candidate_gene_variants_VEP116.txt"
)

TRACE_FILE = os.path.join(
    BASE,
    "06_variants/vep_input/candidate_gene_variants_VEP116_traceability.tsv"
)

OUTPUT_FILE = os.path.join(
    BASE,
    "12_candidate_gene_characterization/candidate_gene_VEP_annotations.csv"
)

QC_FILE = os.path.join(
    BASE,
    "10_quality_control/candidate_gene_VEP_annotations_qc.csv"
)

CANDIDATE_GENES = {
    "GDF9",
    "BMP15",
    "FSHR",
    "LHCGR",
    "AMH",
    "ESR1",
    "IGF1",
}


def read_vep_annotations():
    """Read VEP output and retain annotations for the seven candidate genes."""

    annotations = []

    with open(VEP_FILE, "r", encoding="utf-8") as handle:
        header = None

        for line in handle:
            line = line.rstrip("\n")

            if line.startswith("#Uploaded_variation"):
                header = line.lstrip("#").split("\t")
                continue

            if line.startswith("#") or not line.strip():
                continue

            if header is None:
                raise RuntimeError("VEP header was not found.")

            fields = line.split("\t")

            if len(fields) != len(header):
                raise RuntimeError(
                    f"VEP row has {len(fields)} fields but header has "
                    f"{len(header)} fields."
                )

            row = dict(zip(header, fields))

            if row.get("SYMBOL") in CANDIDATE_GENES:
                annotations.append(row)

    return annotations


def read_traceability():
    """Map VEP record IDs back to their original source variants."""

    trace = {}

    with open(TRACE_FILE, "r", encoding="utf-8") as handle:
        reader = csv.DictReader(handle, delimiter="\t")

        required = {
            "Source_Variant_ID",
            "VEP_Record_ID",
            "Candidate_Gene",
            "Source_Alleles",
            "Reference_Allele",
            "Alternate_Allele",
            "Alternate_Index",
            "Representation",
        }

        missing = required - set(reader.fieldnames or [])

        if missing:
            raise RuntimeError(
                "Traceability file is missing required columns: "
                + ", ".join(sorted(missing))
            )

        for row in reader:
            trace[row["VEP_Record_ID"]] = row

    return trace


def main():

    if not os.path.exists(VEP_FILE):
        raise FileNotFoundError(VEP_FILE)

    if not os.path.exists(TRACE_FILE):
        raise FileNotFoundError(TRACE_FILE)

    os.makedirs(os.path.dirname(OUTPUT_FILE), exist_ok=True)
    os.makedirs(os.path.dirname(QC_FILE), exist_ok=True)

    annotations = read_vep_annotations()
    traceability = read_traceability()

    output_columns = [
        "Candidate_Gene",
        "Original_Variant_ID",
        "VEP_Record_ID",
        "VEP_Location",
        "VEP_Allele",
        "Gene_ID",
        "Transcript_ID",
        "Feature_Type",
        "Consequence",
        "cDNA_Position",
        "CDS_Position",
        "Protein_Position",
        "Amino_Acids",
        "Codons",
        "Existing_Variation",
        "IMPACT",
        "Distance",
        "Strand",
        "Flags",
        "Variant_Class",
        "Symbol",
        "Symbol_Source",
        "Biotype",
        "Canonical",
        "Protein_ID",
        "Gene_Phenotype",
        "SIFT",
        "Source_Alleles",
        "Reference_Allele",
        "Alternate_Allele",
        "Alternate_Index",
        "Representation",
    ]

    output_rows = []
    missing_traceability = 0

    for row in annotations:

        vep_record_id = row["Uploaded_variation"]
        trace = traceability.get(vep_record_id)

        if trace is None:
            missing_traceability += 1

            original_variant_id = ""
            source_alleles = ""
            reference_allele = ""
            alternate_allele = ""
            alternate_index = ""
            representation = ""
            candidate_gene = row["SYMBOL"]

        else:
            original_variant_id = trace["Source_Variant_ID"]
            source_alleles = trace["Source_Alleles"]
            reference_allele = trace["Reference_Allele"]
            alternate_allele = trace["Alternate_Allele"]
            alternate_index = trace["Alternate_Index"]
            representation = trace["Representation"]
            candidate_gene = trace["Candidate_Gene"]

        output_rows.append({
            "Candidate_Gene": candidate_gene,
            "Original_Variant_ID": original_variant_id,
            "VEP_Record_ID": vep_record_id,
            "VEP_Location": row["Location"],
            "VEP_Allele": row["Allele"],
            "Gene_ID": row["Gene"],
            "Transcript_ID": row["Feature"],
            "Feature_Type": row["Feature_type"],
            "Consequence": row["Consequence"],
            "cDNA_Position": row["cDNA_position"],
            "CDS_Position": row["CDS_position"],
            "Protein_Position": row["Protein_position"],
            "Amino_Acids": row["Amino_acids"],
            "Codons": row["Codons"],
            "Existing_Variation": row["Existing_variation"],
            "IMPACT": row["IMPACT"],
            "Distance": row["DISTANCE"],
            "Strand": row["STRAND"],
            "Flags": row["FLAGS"],
            "Variant_Class": row["VARIANT_CLASS"],
            "Symbol": row["SYMBOL"],
            "Symbol_Source": row["SYMBOL_SOURCE"],
            "Biotype": row["BIOTYPE"],
            "Canonical": row["CANONICAL"],
            "Protein_ID": row["ENSP"],
            "Gene_Phenotype": row["GENE_PHENO"],
            "SIFT": row["SIFT"],
            "Source_Alleles": source_alleles,
            "Reference_Allele": reference_allele,
            "Alternate_Allele": alternate_allele,
            "Alternate_Index": alternate_index,
            "Representation": representation,
        })

    output_rows.sort(
        key=lambda x: (
            x["Candidate_Gene"],
            x["Original_Variant_ID"],
            x["VEP_Record_ID"],
            x["Transcript_ID"],
        )
    )

    with open(OUTPUT_FILE, "w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(
            handle,
            fieldnames=output_columns
        )
        writer.writeheader()
        writer.writerows(output_rows)

    gene_counts = Counter(
        row["Candidate_Gene"]
        for row in output_rows
    )

    consequence_counts = Counter(
        row["Consequence"]
        for row in output_rows
    )

    canonical_counts = Counter(
        row["Canonical"]
        for row in output_rows
    )

    sift_annotated = sum(
        1
        for row in output_rows
        if row["SIFT"] not in ("", "-")
    )

    protein_annotated = sum(
        1
        for row in output_rows
        if row["Protein_ID"] not in ("", "-")
    )

    original_variant_ids = {
        row["Original_Variant_ID"]
        for row in output_rows
        if row["Original_Variant_ID"]
    }

    vep_record_ids = {
        row["VEP_Record_ID"]
        for row in output_rows
        if row["VEP_Record_ID"]
    }

    unexpected_genes = set(gene_counts) - CANDIDATE_GENES

    qc_rows = [
        {
            "QC_Item": "VEP input annotation file exists",
            "Expected": "Yes",
            "Observed": "Yes",
            "Status": "PASS",
        },
        {
            "QC_Item": "Candidate gene annotations retained",
            "Expected": ">0",
            "Observed": str(len(output_rows)),
            "Status": "PASS" if len(output_rows) > 0 else "FAIL",
        },
        {
            "QC_Item": "Candidate genes represented",
            "Expected": "7",
            "Observed": str(len(gene_counts)),
            "Status": "PASS" if len(gene_counts) == 7 else "FAIL",
        },
        {
            "QC_Item": "Unexpected gene labels",
            "Expected": "0",
            "Observed": str(len(unexpected_genes)),
            "Status": "PASS" if not unexpected_genes else "FAIL",
        },
        {
            "QC_Item": "Unique VEP record IDs represented",
            "Expected": str(len(vep_record_ids)),
            "Observed": str(len(vep_record_ids)),
            "Status": (
                "PASS"
                if len(vep_record_ids) > 0
                else "FAIL"
            ),
        },
        {
            "QC_Item": "Missing traceability records",
            "Expected": "0",
            "Observed": str(missing_traceability),
            "Status": (
                "PASS"
                if missing_traceability == 0
                else "FAIL"
            ),
        },
        {
            "QC_Item": "Original variants represented",
            "Expected": ">0",
            "Observed": str(len(original_variant_ids)),
            "Status": (
                "PASS"
                if len(original_variant_ids) > 0
                else "FAIL"
            ),
        },
        {
            "QC_Item": "Protein annotations",
            "Expected": ">0",
            "Observed": str(protein_annotated),
            "Status": (
                "PASS"
                if protein_annotated > 0
                else "FAIL"
            ),
        },
        {
            "QC_Item": "SIFT annotations",
            "Expected": ">0",
            "Observed": str(sift_annotated),
            "Status": (
                "PASS"
                if sift_annotated > 0
                else "FAIL"
            ),
        },
        {
            "QC_Item": "Output file created",
            "Expected": "Yes",
            "Observed": (
                "Yes"
                if os.path.exists(OUTPUT_FILE)
                else "No"
            ),
            "Status": (
                "PASS"
                if os.path.exists(OUTPUT_FILE)
                else "FAIL"
            ),
        },
    ]

    overall_status = (
        "PASS"
        if all(row["Status"] == "PASS" for row in qc_rows)
        else "FAIL"
    )

    qc_rows.append({
        "QC_Item": "OVERALL STATUS",
        "Expected": "PASS",
        "Observed": overall_status,
        "Status": overall_status,
    })

    with open(QC_FILE, "w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(
            handle,
            fieldnames=[
                "QC_Item",
                "Expected",
                "Observed",
                "Status",
            ]
        )
        writer.writeheader()
        writer.writerows(qc_rows)

    print("VEP CANDIDATE GENE EXTRACTION")
    print("=" * 55)
    print(f"VEP annotations retained:       {len(output_rows)}")
    print(f"Original variants represented:   {len(original_variant_ids)}")
    print(f"Unique VEP record IDs:           {len(vep_record_ids)}")
    print(f"Candidate genes represented:     {len(gene_counts)}")
    print(f"Protein annotations:             {protein_annotated}")
    print(f"SIFT annotations:                {sift_annotated}")
    print(f"Missing traceability records:    {missing_traceability}")
    print()
    print("Annotations by candidate gene:")

    for gene in sorted(CANDIDATE_GENES):
        print(f"  {gene}: {gene_counts.get(gene, 0)}")

    print()
    print("Top consequence classes:")

    for consequence, count in consequence_counts.most_common(15):
        print(f"  {consequence}: {count}")

    print()
    print("Canonical field values:")

    for value, count in canonical_counts.items():
        print(f"  {value}: {count}")

    print()
    print(f"Output: {OUTPUT_FILE}")
    print(f"QC:     {QC_FILE}")
    print(f"OVERALL STATUS: {overall_status}")


if __name__ == "__main__":
    main()
