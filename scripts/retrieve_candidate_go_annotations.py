#!/usr/bin/env python3

import csv
import json
import time
from pathlib import Path
from urllib.request import Request, urlopen
from urllib.error import HTTPError, URLError


BASE_DIR = Path(__file__).resolve().parents[1]

INPUT_FILE = (
    BASE_DIR
    / "02_gene_annotations"
    / "candidate_gene_annotations.csv"
)

OUTPUT_DIR = (
    BASE_DIR
    / "12_candidate_gene_characterization"
    / "go_characterization"
)

RAW_DIR = OUTPUT_DIR / "raw"

QC_DIR = (
    BASE_DIR
    / "10_quality_control"
    / "go_characterization"
)

OUTPUT_FILE = OUTPUT_DIR / "candidate_gene_go_annotations.csv"
SUMMARY_FILE = OUTPUT_DIR / "candidate_gene_go_summary.csv"
QC_FILE = QC_DIR / "candidate_gene_go_qc.csv"

RAW_XREF_FILE = (
    RAW_DIR / "ensembl_release116_gene_go_xrefs.json"
)

RAW_GO_FILE = (
    RAW_DIR / "ensembl_release116_go_terms.json"
)

ENSEMBL_REST = "https://rest.ensembl.org"

EXPECTED_RELEASE = "116"
EXPECTED_ASSEMBLY = "ARS-UCD2.0"
EXPECTED_SPECIES = "bos_taurus"


def get_json(url, retries=4, delay=3):

    headers = {
        "Content-Type": "application/json",
        "Accept": "application/json",
        "User-Agent": (
            "MSc-Bioinformatics-Thesis-GO-Characterization/1.0"
        )
    }

    for attempt in range(1, retries + 1):

        try:

            request = Request(url, headers=headers)

            with urlopen(request, timeout=60) as response:

                return json.loads(
                    response.read().decode("utf-8")
                )

        except (
            HTTPError,
            URLError,
            TimeoutError
        ) as error:

            if attempt == retries:
                raise

            print(
                f"Request failed "
                f"(attempt {attempt}/{retries}): {error}. "
                f"Retrying..."
            )

            time.sleep(delay * attempt)

    raise RuntimeError(
        "Unable to retrieve Ensembl response."
    )


def read_candidate_genes():

    with open(
        INPUT_FILE,
        newline="",
        encoding="utf-8"
    ) as handle:

        reader = csv.DictReader(handle)

        rows = list(reader)

    if not rows:
        raise ValueError(
            "Candidate gene annotation file is empty."
        )

    required_columns = {
        "Candidate_Gene",
        "Ensembl_Gene_ID",
        "Reference_Genome",
        "Ensembl_Release"
    }

    missing = (
        required_columns
        - set(rows[0].keys())
    )

    if missing:

        raise ValueError(
            "Missing required columns: "
            + ", ".join(sorted(missing))
        )

    return rows


def retrieve_gene_go_xrefs(gene_id):

    url = (
        f"{ENSEMBL_REST}/xrefs/id/{gene_id}"
        "?all_levels=1"
        "&external_db=GO"
        "&content-type=application/json"
    )

    return get_json(url)


def retrieve_go_term(go_id):

    url = (
        f"{ENSEMBL_REST}/ontology/id/{go_id}"
        "?simple=1"
        "&content-type=application/json"
    )

    return get_json(url)


def extract_go_ids(xref_response):

    go_ids = set()

    if not isinstance(xref_response, list):
        return sorted(go_ids)

    for item in xref_response:

        if not isinstance(item, dict):
            continue

        dbname = str(
            item.get("dbname", "")
        ).upper()

        primary_id = (
            item.get("primary_id")
            or item.get("display_id")
            or ""
        )

        if (
            dbname == "GO"
            and str(primary_id).startswith("GO:")
        ):

            go_ids.add(str(primary_id))

    return sorted(go_ids)


def main():

    print("=" * 55)
    print("5.4.2 GENE ONTOLOGY CHARACTERIZATION")
    print("=" * 55)

    OUTPUT_DIR.mkdir(
        parents=True,
        exist_ok=True
    )

    RAW_DIR.mkdir(
        parents=True,
        exist_ok=True
    )

    QC_DIR.mkdir(
        parents=True,
        exist_ok=True
    )

    genes = read_candidate_genes()

    print(
        f"Candidate genes: {len(genes)}"
    )

    print(
        "Genes:",
        ", ".join(
            row["Candidate_Gene"]
            for row in genes
        )
    )

    print("\n===== INPUT VERIFICATION =====")

    unique_ids = {
        row["Ensembl_Gene_ID"]
        for row in genes
    }

    assemblies = {
        row["Reference_Genome"]
        for row in genes
    }

    releases = {
        row["Ensembl_Release"]
        for row in genes
    }

    print(
        f"Genes represented: {len(genes)} | "
        f"{'PASS' if len(genes) == 7 else 'CHECK'}"
    )

    print(
        f"Unique Ensembl IDs: {len(unique_ids)} | "
        f"{'PASS' if len(unique_ids) == 7 else 'CHECK'}"
    )

    print(
        f"Reference genome: {sorted(assemblies)} | "
        f"{'PASS' if assemblies == {EXPECTED_ASSEMBLY} else 'CHECK'}"
    )

    print(
        f"Ensembl release: {sorted(releases)} | "
        f"{'PASS' if releases == {EXPECTED_RELEASE} else 'CHECK'}"
    )

    # ---------------------------------------------------------
    # STEP 1: RETRIEVE GENE -> GO CROSS REFERENCES
    # ---------------------------------------------------------

    print(
        "\n===== RETRIEVING GENE → GO REFERENCES ====="
    )

    raw_xrefs = {}
    gene_go_ids = {}

    for row in genes:

        gene = row["Candidate_Gene"]
        gene_id = row["Ensembl_Gene_ID"]

        print(
            f"Checking {gene}: {gene_id}"
        )

        response = retrieve_gene_go_xrefs(
            gene_id
        )

        raw_xrefs[gene] = {
            "Ensembl_Gene_ID": gene_id,
            "response": response
        }

        go_ids = extract_go_ids(
            response
        )

        gene_go_ids[gene] = go_ids

        print(
            f"  GO IDs retrieved: {len(go_ids)}"
        )

        time.sleep(0.5)

    with open(
        RAW_XREF_FILE,
        "w",
        encoding="utf-8"
    ) as handle:

        json.dump(
            raw_xrefs,
            handle,
            indent=2,
            ensure_ascii=False
        )

    # ---------------------------------------------------------
    # STEP 2: RETRIEVE GO TERM DETAILS
    # ---------------------------------------------------------

    all_go_ids = sorted(
        {
            go_id
            for go_ids in gene_go_ids.values()
            for go_id in go_ids
        }
    )

    print(
        "\nUnique GO terms across all genes:",
        len(all_go_ids)
    )

    print(
        "\n===== RETRIEVING GO TERM INFORMATION ====="
    )

    raw_go_terms = {}

    for index, go_id in enumerate(
        all_go_ids,
        start=1
    ):

        print(
            f"[{index}/{len(all_go_ids)}] {go_id}"
        )

        try:

            response = retrieve_go_term(
                go_id
            )

            raw_go_terms[go_id] = response

        except Exception as error:

            print(
                f"  WARNING: unable to retrieve "
                f"{go_id}: {error}"
            )

            raw_go_terms[go_id] = {
                "error": str(error)
            }

        time.sleep(0.2)

    with open(
        RAW_GO_FILE,
        "w",
        encoding="utf-8"
    ) as handle:

        json.dump(
            raw_go_terms,
            handle,
            indent=2,
            ensure_ascii=False
        )

    # ---------------------------------------------------------
    # STEP 3: STANDARDIZED GENE-GO DATASET
    # ---------------------------------------------------------

    records = []

    for row in genes:

        gene = row["Candidate_Gene"]
        gene_id = row["Ensembl_Gene_ID"]

        for go_id in gene_go_ids[gene]:

            term = raw_go_terms.get(
                go_id,
                {}
            )

            if "error" in term:
                continue

            namespace = (
                term.get("namespace")
                or term.get("namespace_label")
                or ""
            )

            name = (
                term.get("name")
                or ""
            )

            definition = (
                term.get("definition")
                or ""
            )

            records.append({

                "Candidate_Gene": gene,

                "Ensembl_Gene_ID": gene_id,

                "GO_ID": go_id,

                "GO_Name": name,

                "GO_Namespace": namespace,

                "GO_Definition": definition,

                "Ensembl_Release": (
                    row["Ensembl_Release"]
                ),

                "Reference_Genome": (
                    row["Reference_Genome"]
                ),

                "Species": EXPECTED_SPECIES
            })

    fieldnames = [
        "Candidate_Gene",
        "Ensembl_Gene_ID",
        "GO_ID",
        "GO_Name",
        "GO_Namespace",
        "GO_Definition",
        "Ensembl_Release",
        "Reference_Genome",
        "Species"
    ]

    with open(
        OUTPUT_FILE,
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

    # ---------------------------------------------------------
    # STEP 4: SUMMARY
    # ---------------------------------------------------------

    print(
        "\n===== GO ANNOTATION SUMMARY ====="
    )

    summary = []

    for row in genes:

        gene = row["Candidate_Gene"]

        gene_records = [
            record
            for record in records
            if record["Candidate_Gene"] == gene
        ]

        bp = sum(
            r["GO_Namespace"]
            == "biological_process"
            for r in gene_records
        )

        mf = sum(
            r["GO_Namespace"]
            == "molecular_function"
            for r in gene_records
        )

        cc = sum(
            r["GO_Namespace"]
            == "cellular_component"
            for r in gene_records
        )

        summary.append({

            "Candidate_Gene": gene,

            "Ensembl_Gene_ID": (
                row["Ensembl_Gene_ID"]
            ),

            "Total_GO_Terms": (
                len(gene_records)
            ),

            "Biological_Process": bp,

            "Molecular_Function": mf,

            "Cellular_Component": cc,

            "Ensembl_Release": (
                row["Ensembl_Release"]
            ),

            "Reference_Genome": (
                row["Reference_Genome"]
            )
        })

        print(
            f"{gene}: "
            f"total={len(gene_records)} | "
            f"BP={bp} | "
            f"MF={mf} | "
            f"CC={cc}"
        )

    with open(
        SUMMARY_FILE,
        "w",
        newline="",
        encoding="utf-8"
    ) as handle:

        writer = csv.DictWriter(
            handle,
            fieldnames=list(
                summary[0].keys()
            )
        )

        writer.writeheader()
        writer.writerows(summary)

    # ---------------------------------------------------------
    # STEP 5: QC
    # ---------------------------------------------------------

    print("\n===== QC =====")

    genes_with_go = {
        gene
        for gene, go_ids
        in gene_go_ids.items()
        if len(go_ids) > 0
    }

    missing_genes = sorted(
        set(
            row["Candidate_Gene"]
            for row in genes
        )
        - genes_with_go
    )

    duplicate_keys = (
        len(records)
        != len(
            {
                (
                    r["Candidate_Gene"],
                    r["GO_ID"]
                )
                for r in records
            }
        )
    )

    invalid_go_ids = [
        go_id
        for go_id in all_go_ids
        if not go_id.startswith("GO:")
    ]

    qc = [

        {
            "QC_Check":
                "Expected candidate genes",
            "Result":
                len(genes) == 7,
            "Details":
                f"{len(genes)} genes"
        },

        {
            "QC_Check":
                "Unique Ensembl gene IDs",
            "Result":
                len(unique_ids) == 7,
            "Details":
                f"{len(unique_ids)} unique IDs"
        },

        {
            "QC_Check":
                "ARS-UCD2.0 input",
            "Result":
                assemblies
                == {EXPECTED_ASSEMBLY},
            "Details":
                str(sorted(assemblies))
        },

        {
            "QC_Check":
                "Ensembl Release 116 input",
            "Result":
                releases
                == {EXPECTED_RELEASE},
            "Details":
                str(sorted(releases))
        },

        {
            "QC_Check":
                "Genes with GO annotations",
            "Result":
                len(genes_with_go) == 7,
            "Details":
                f"{len(genes_with_go)} genes"
        },

        {
            "QC_Check":
                "Missing candidate genes",
            "Result":
                len(missing_genes) == 0,
            "Details":
                (
                    "None"
                    if not missing_genes
                    else ", ".join(
                        missing_genes
                    )
                )
        },

        {
            "QC_Check":
                "GO identifiers valid",
            "Result":
                len(invalid_go_ids) == 0,
            "Details":
                (
                    "All begin with GO:"
                    if not invalid_go_ids
                    else str(invalid_go_ids)
                )
        },

        {
            "QC_Check":
                "Duplicate gene-GO records",
            "Result":
                not duplicate_keys,
            "Details":
                (
                    "No duplicates"
                    if not duplicate_keys
                    else "Duplicates detected"
                )
        }

    ]

    for item in qc:

        print(
            f"{item['QC_Check']}: "
            f"{'PASS' if item['Result'] else 'CHECK'}"
        )

    with open(
        QC_FILE,
        "w",
        newline="",
        encoding="utf-8"
    ) as handle:

        writer = csv.DictWriter(
            handle,
            fieldnames=[
                "QC_Check",
                "Result",
                "Details"
            ]
        )

        writer.writeheader()
        writer.writerows(qc)

    # ---------------------------------------------------------
    # OUTPUTS
    # ---------------------------------------------------------

    print("\n===== OUTPUTS =====")

    print(
        f"GO annotations: {OUTPUT_FILE}"
    )

    print(
        f"GO summary: {SUMMARY_FILE}"
    )

    print(
        f"QC: {QC_FILE}"
    )

    print(
        f"Raw gene-GO references: "
        f"{RAW_XREF_FILE}"
    )

    print(
        f"Raw GO term information: "
        f"{RAW_GO_FILE}"
    )

    print("\n" + "=" * 55)
    print(
        "5.4.2 GO CHARACTERIZATION COMPLETED"
    )
    print("=" * 55)


if __name__ == "__main__":
    main()
