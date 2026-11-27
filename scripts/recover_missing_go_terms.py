#!/usr/bin/env python3

import csv
import json
import time
from pathlib import Path
from urllib.parse import quote
from urllib.request import Request, urlopen
from urllib.error import HTTPError, URLError


BASE_DIR = Path(__file__).resolve().parents[1]

GO_DIR = (
    BASE_DIR
    / "12_candidate_gene_characterization"
    / "go_characterization"
)

RAW_DIR = GO_DIR / "raw"

INPUT_FILE = (
    GO_DIR / "candidate_gene_go_annotations.csv"
)

XREF_FILE = (
    RAW_DIR / "ensembl_release116_gene_go_xrefs.json"
)

TERM_FILE = (
    RAW_DIR / "ensembl_release116_go_terms.json"
)

RECOVERY_RAW_FILE = (
    RAW_DIR / "ols_recovered_missing_go_terms.json"
)

OUTPUT_FILE = (
    GO_DIR / "candidate_gene_go_annotations_complete.csv"
)

QC_FILE = (
    BASE_DIR
    / "10_quality_control"
    / "go_characterization"
    / "candidate_gene_go_recovery_qc.csv"
)

OLS_BASE = (
    "https://www.ebi.ac.uk/ols4/api/ontologies/go/terms"
)


def get_json(url, retries=4, delay=3):

    headers = {
        "Accept": "application/json",
        "User-Agent": (
            "MSc-Bioinformatics-Thesis-GO-Recovery/1.0"
        )
    }

    for attempt in range(1, retries + 1):

        try:

            request = Request(
                url,
                headers=headers
            )

            with urlopen(
                request,
                timeout=60
            ) as response:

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
                f"(attempt {attempt}/{retries}): "
                f"{error}. Retrying..."
            )

            time.sleep(delay * attempt)

    raise RuntimeError(
        "Unable to retrieve OLS response."
    )


def get_requested_go_ids():

    with open(
        XREF_FILE,
        encoding="utf-8"
    ) as handle:

        xrefs = json.load(handle)

    requested = set()

    for gene_data in xrefs.values():

        response = gene_data.get(
            "response",
            []
        )

        if not isinstance(
            response,
            list
        ):
            continue

        for item in response:

            if not isinstance(
                item,
                dict
            ):
                continue

            dbname = str(
                item.get(
                    "dbname",
                    ""
                )
            ).upper()

            primary_id = (
                item.get("primary_id")
                or item.get("display_id")
                or ""
            )

            if (
                dbname == "GO"
                and str(primary_id).startswith(
                    "GO:"
                )
            ):

                requested.add(
                    str(primary_id)
                )

    return sorted(requested)


def get_failed_go_ids(
    requested,
    existing_terms
):

    failed = []

    for go_id in requested:

        result = existing_terms.get(
            go_id
        )

        if (
            not result
            or "error" in result
        ):

            failed.append(go_id)

    return failed


def retrieve_ols_term(go_id):

    encoded = quote(
        go_id,
        safe=""
    )

    url = (
        f"{OLS_BASE}"
        f"?obo_id={encoded}"
    )

    return get_json(url)


def extract_term(response):

    embedded = response.get(
        "_embedded",
        {}
    )

    terms = embedded.get(
        "terms",
        []
    )

    if not terms:
        return None

    term = terms[0]

    label = (
        term.get("label")
        or ""
    )

    description = term.get(
        "description",
        []
    )

    if isinstance(
        description,
        list
    ):
        definition = (
            description[0]
            if description
            else ""
        )
    else:
        definition = str(
            description
        )

    obo_id = (
        term.get("obo_id")
        or term.get("short_form")
        or ""
    )

    return {
        "GO_ID": obo_id,
        "GO_Name": label,
        "GO_Definition": definition,
        "OLS_IRI": term.get(
            "iri",
            ""
        )
    }


def main():

    print("=" * 60)
    print("RECOVER MISSING GO TERM INFORMATION")
    print("=" * 60)

    with open(
        TERM_FILE,
        encoding="utf-8"
    ) as handle:

        existing_terms = json.load(
            handle
        )

    requested = get_requested_go_ids()

    failed = get_failed_go_ids(
        requested,
        existing_terms
    )

    print(
        f"Total GO IDs requested: "
        f"{len(requested)}"
    )

    print(
        f"Missing/incomplete GO IDs: "
        f"{len(failed)}"
    )

    print("\nTerms to recover:")

    for go_id in failed:
        print(f"  {go_id}")

    recovered = {}
    recovery_status = []

    print(
        "\n===== OLS RECOVERY ====="
    )

    for index, go_id in enumerate(
        failed,
        start=1
    ):

        print(
            f"[{index}/{len(failed)}] "
            f"{go_id}"
        )

        try:

            response = retrieve_ols_term(
                go_id
            )

            term = extract_term(
                response
            )

            if term is None:

                print(
                    "  No term returned"
                )

                recovery_status.append({
                    "GO_ID": go_id,
                    "Status": "FAILED",
                    "Source": "EBI OLS",
                    "Details":
                        "No term returned"
                })

            else:

                recovered[go_id] = term

                print(
                    f"  {term['GO_Name']}"
                )

                recovery_status.append({
                    "GO_ID": go_id,
                    "Status": "RECOVERED",
                    "Source": "EBI OLS",
                    "Details":
                        term["GO_Name"]
                })

        except Exception as error:

            print(
                f"  FAILED: {error}"
            )

            recovery_status.append({
                "GO_ID": go_id,
                "Status": "FAILED",
                "Source": "EBI OLS",
                "Details": str(error)
            })

        time.sleep(0.5)

    with open(
        RECOVERY_RAW_FILE,
        "w",
        encoding="utf-8"
    ) as handle:

        json.dump(
            recovered,
            handle,
            indent=2,
            ensure_ascii=False
        )

    print(
        "\n===== RECOVERY SUMMARY ====="
    )

    recovered_count = len(
        recovered
    )

    failed_count = (
        len(failed)
        - recovered_count
    )

    print(
        f"Terms requiring recovery: "
        f"{len(failed)}"
    )

    print(
        f"Terms recovered: "
        f"{recovered_count}"
    )

    print(
        f"Terms still unresolved: "
        f"{failed_count}"
    )

    # ---------------------------------------------------------
    # MERGE RECOVERED DETAILS INTO COMPLETE DATASET
    # ---------------------------------------------------------

    if recovered:

        with open(
            INPUT_FILE,
            newline="",
            encoding="utf-8"
        ) as handle:

            reader = csv.DictReader(
                handle
            )

            rows = list(reader)

        for row in rows:

            go_id = row["GO_ID"]

            if go_id not in recovered:
                continue

            term = recovered[
                go_id
            ]

            row["GO_Name"] = (
                term["GO_Name"]
            )

            row["GO_Definition"] = (
                term["GO_Definition"]
            )

        fieldnames = list(
            rows[0].keys()
        )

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
            writer.writerows(rows)

    # ---------------------------------------------------------
    # FINAL QC
    # ---------------------------------------------------------

    print(
        "\n===== RECOVERY QC ====="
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
                "GO_ID",
                "Status",
                "Source",
                "Details"
            ]
        )

        writer.writeheader()
        writer.writerows(
            recovery_status
        )

    for item in recovery_status:

        print(
            f"{item['GO_ID']}: "
            f"{item['Status']}"
        )

    print(
        "\nComplete dataset:"
    )

    print(
        OUTPUT_FILE
    )

    print(
        "\nRecovery QC:"
    )

    print(
        QC_FILE
    )

    print("\n" + "=" * 60)
    print(
        "GO TERM RECOVERY FINISHED"
    )
    print("=" * 60)


if __name__ == "__main__":
    main()
