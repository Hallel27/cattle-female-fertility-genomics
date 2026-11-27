#!/usr/bin/env python3

import csv
import json
import time
from pathlib import Path
from urllib.request import Request, urlopen
from urllib.parse import quote


BASE = Path.home() / "Msc_Bioinformatics/notebooks/thesis/Phase4_Bioinformatics"

INPUT = BASE / "02_gene_annotations/candidate_gene_annotations.csv"

OUTDIR = BASE / "12_candidate_gene_characterization/functional_annotation"
RAWDIR = OUTDIR / "raw"
QC_DIR = BASE / "10_quality_control/functional_annotation"

RAW_JSON = RAWDIR / "ensembl_release116_gene_lookup.json"
OUTPUT = OUTDIR / "candidate_gene_functional_annotation.csv"
QC = QC_DIR / "candidate_gene_functional_annotation_qc.csv"

ENSEMBL_REST = "https://rest.ensembl.org"

EXPECTED_RELEASE = "116"
EXPECTED_ASSEMBLY = "ARS-UCD2.0"

EXPECTED_GENES = {
    "GDF9",
    "BMP15",
    "FSHR",
    "LHCGR",
    "AMH",
    "ESR1",
    "IGF1"
}


def read_release116_annotations():

    records = []

    with INPUT.open(newline="", encoding="utf-8") as f:

        reader = csv.DictReader(f)

        required = {
            "Candidate_Gene",
            "Ensembl_Gene_ID",
            "Reference_Genome",
            "Ensembl_Release"
        }

        missing = required - set(reader.fieldnames or [])

        if missing:
            raise ValueError(
                f"Missing required columns in {INPUT}: "
                f"{sorted(missing)}"
            )

        for row in reader:

            gene = row["Candidate_Gene"].strip()
            ensembl_id = row["Ensembl_Gene_ID"].strip()

            if gene and ensembl_id:

                records.append({
                    "Candidate_Gene": gene,
                    "Ensembl_Gene_ID": ensembl_id,
                    "Reference_Genome": row["Reference_Genome"].strip(),
                    "Ensembl_Release": row["Ensembl_Release"].strip()
                })

    return records


def get_json(url, attempts=4, delay=3):

    last_error = None

    for attempt in range(1, attempts + 1):

        try:

            request = Request(
                url,
                headers={
                    "Accept": "application/json",
                    "Content-Type": "application/json",
                    "User-Agent": "MSc-Bioinformatics-Phase5.4"
                }
            )

            with urlopen(request, timeout=60) as response:

                return json.loads(
                    response.read().decode("utf-8")
                )

        except Exception as exc:

            last_error = exc

            print(
                f"  API attempt {attempt}/{attempts} failed: "
                f"{type(exc).__name__}: {exc}"
            )

            if attempt < attempts:
                time.sleep(delay)

    raise RuntimeError(
        f"Ensembl REST request failed after "
        f"{attempts} attempts.\n"
        f"URL: {url}\n"
        f"Last error: {last_error}"
    )


def verify_ensembl_ids(records):

    verified = []

    for record in records:

        gene = record["Candidate_Gene"]
        ensembl_id = record["Ensembl_Gene_ID"]

        print(
            f"Checking {gene}: {ensembl_id}"
        )

        url = (
            f"{ENSEMBL_REST}/lookup/id/"
            f"{quote(ensembl_id)}?expand=1"
        )

        data = get_json(url)

        verified.append({
            "Candidate_Gene": gene,
            "Ensembl_Gene_ID": ensembl_id,
            "Lookup_ID": data.get("id", ""),
            "Display_Name": data.get("display_name", ""),
            "Description": data.get("description", ""),
            "Assembly": data.get("assembly_name", ""),
            "Chromosome": data.get("seq_region_name", ""),
            "Start": data.get("start", ""),
            "End": data.get("end", ""),
            "Strand": data.get("strand", ""),
            "Biotype": data.get("biotype", ""),
            "Species": data.get("species", "")
        })

        time.sleep(0.2)

    return verified


def main():

    print("==============================================")
    print("5.4.1 CANDIDATE FUNCTIONAL ANNOTATION")
    print("==============================================")

    records = read_release116_annotations()

    print(
        f"Candidate genes: {len(records)}"
    )

    print(
        "Genes:",
        ", ".join(
            r["Candidate_Gene"]
            for r in records
        )
    )

    print("\n===== RELEASE 116 INPUT VERIFICATION =====")

    input_genes = {
        r["Candidate_Gene"]
        for r in records
    }

    input_ids = {
        r["Ensembl_Gene_ID"]
        for r in records
    }

    print(
        f"Genes represented: {len(input_genes)}"
    )

    print(
        f"Unique Ensembl IDs: {len(input_ids)}"
    )

    print(
        "Reference genomes:",
        sorted({
            r["Reference_Genome"]
            for r in records
        })
    )

    print(
        "Ensembl releases:",
        sorted({
            r["Ensembl_Release"]
            for r in records
        })
    )

    # ---------------------------------------------------------
    # Ensembl REST verification
    # ---------------------------------------------------------

    print("\n===== ENSEMBL IDENTIFIER VERIFICATION =====")

    verified = verify_ensembl_ids(records)

    with RAW_JSON.open(
        "w",
        encoding="utf-8"
    ) as f:

        json.dump(
            verified,
            f,
            indent=2,
            ensure_ascii=False
        )

    for row in verified:

        print(
            f"{row['Candidate_Gene']}: "
            f"{row['Ensembl_Gene_ID']} | "
            f"lookup={row['Lookup_ID']} | "
            f"assembly={row['Assembly']} | "
            f"species={row['Species']}"
        )

    # ---------------------------------------------------------
    # Standardized functional annotation
    # ---------------------------------------------------------

    annotation_rows = []

    for row in verified:

        annotation_rows.append({

            "Candidate_Gene":
                row["Candidate_Gene"],

            "Ensembl_Gene_ID":
                row["Ensembl_Gene_ID"],

            "Gene_Symbol":
                row["Display_Name"],

            "Description":
                row["Description"],

            "Species":
                row["Species"],

            "Assembly":
                row["Assembly"],

            "Chromosome":
                row["Chromosome"],

            "Start":
                row["Start"],

            "End":
                row["End"],

            "Strand":
                row["Strand"],

            "Biotype":
                row["Biotype"],

            "Annotation_Source":
                "Ensembl Release 116 REST",

            "Ensembl_Release":
                EXPECTED_RELEASE
        })

    fieldnames = [
        "Candidate_Gene",
        "Ensembl_Gene_ID",
        "Gene_Symbol",
        "Description",
        "Species",
        "Assembly",
        "Chromosome",
        "Start",
        "End",
        "Strand",
        "Biotype",
        "Annotation_Source",
        "Ensembl_Release"
    ]

    with OUTPUT.open(
        "w",
        newline="",
        encoding="utf-8"
    ) as f:

        writer = csv.DictWriter(
            f,
            fieldnames=fieldnames
        )

        writer.writeheader()
        writer.writerows(annotation_rows)

    # ---------------------------------------------------------
    # QC
    # ---------------------------------------------------------

    observed_genes = {
        row["Candidate_Gene"]
        for row in annotation_rows
    }

    missing_genes = sorted(
        EXPECTED_GENES - observed_genes
    )

    duplicate_ids = (
        len(annotation_rows)
        != len({
            row["Ensembl_Gene_ID"]
            for row in annotation_rows
        })
    )

    wrong_assembly = [
        row["Candidate_Gene"]
        for row in annotation_rows
        if row["Assembly"] != EXPECTED_ASSEMBLY
    ]

    wrong_species = [
        row["Candidate_Gene"]
        for row in annotation_rows
        if row["Species"].lower()
        not in {"bos_taurus", "bos taurus"}
    ]

    wrong_release = [
        row["Candidate_Gene"]
        for row in records
        if row["Ensembl_Release"] != EXPECTED_RELEASE
    ]

    wrong_input_assembly = [
        row["Candidate_Gene"]
        for row in records
        if row["Reference_Genome"] != EXPECTED_ASSEMBLY
    ]

    mismatched_lookup_ids = [
        row["Candidate_Gene"]
        for row in verified
        if row["Lookup_ID"] != row["Ensembl_Gene_ID"]
    ]

    qc_rows = [

        [
            "Candidate genes expected",
            len(EXPECTED_GENES),
            7,
            "PASS"
            if len(EXPECTED_GENES) == 7
            else "FAIL"
        ],

        [
            "Candidate genes in input",
            len(input_genes),
            7,
            "PASS"
            if input_genes == EXPECTED_GENES
            else "FAIL"
        ],

        [
            "Unique Ensembl gene IDs",
            len(input_ids),
            7,
            "PASS"
            if len(input_ids) == 7
            else "FAIL"
        ],

        [
            "Input reference assembly",
            "; ".join(
                sorted({
                    r["Reference_Genome"]
                    for r in records
                })
            ),
            EXPECTED_ASSEMBLY,
            "PASS"
            if not wrong_input_assembly
            else "FAIL"
        ],

        [
            "Input Ensembl release",
            "; ".join(
                sorted({
                    r["Ensembl_Release"]
                    for r in records
                })
            ),
            EXPECTED_RELEASE,
            "PASS"
            if not wrong_release
            else "FAIL"
        ],

        [
            "Genes represented after REST",
            len(observed_genes),
            7,
            "PASS"
            if len(observed_genes) == 7
            else "FAIL"
        ],

        [
            "Missing candidate genes",
            "; ".join(missing_genes)
            if missing_genes
            else "None",
            "None",
            "PASS"
            if not missing_genes
            else "FAIL"
        ],

        [
            "Duplicate Ensembl IDs",
            "Yes"
            if duplicate_ids
            else "No",
            "No",
            "FAIL"
            if duplicate_ids
            else "PASS"
        ],

        [
            "REST assembly",
            "; ".join(
                sorted({
                    r["Assembly"]
                    for r in verified
                })
            ),
            EXPECTED_ASSEMBLY,
            "PASS"
            if not wrong_assembly
            else "FAIL"
        ],

        [
            "REST species",
            "; ".join(
                sorted({
                    r["Species"]
                    for r in verified
                })
            ),
            "Bos taurus",
            "PASS"
            if not wrong_species
            else "FAIL"
        ],

        [
            "REST ID reconciliation",
            "All matched"
            if not mismatched_lookup_ids
            else "; ".join(mismatched_lookup_ids),
            "All matched",
            "PASS"
            if not mismatched_lookup_ids
            else "FAIL"
        ]
    ]

    with QC.open(
        "w",
        newline="",
        encoding="utf-8"
    ) as f:

        writer = csv.writer(f)

        writer.writerow([
            "QC_Item",
            "Observed",
            "Expected",
            "Status"
        ])

        writer.writerows(qc_rows)

    print("\n===== FUNCTIONAL ANNOTATION QC =====")

    for row in qc_rows:

        print(
            f"{row[0]}: "
            f"{row[1]} | "
            f"{row[3]}"
        )

    print("\n===== STANDARDIZED ANNOTATION =====")

    for row in annotation_rows:

        print(
            f"{row['Candidate_Gene']}: "
            f"{row['Gene_Symbol']} | "
            f"{row['Biotype']} | "
            f"{row['Description']}"
        )

    print("\nOutput:")
    print(OUTPUT)

    print("\nQC:")
    print(QC)

    print("\nRaw Ensembl responses:")
    print(RAW_JSON)

    print("\n==============================================")
    print("5.4.1 FUNCTIONAL ANNOTATION COMPLETED")
    print("==============================================")


if __name__ == "__main__":
    main()
