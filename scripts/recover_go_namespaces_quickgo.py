#!/usr/bin/env python3

import json
import time
from pathlib import Path
from urllib.request import Request, urlopen

GO_DIR = Path("12_candidate_gene_characterization/go_characterization")
RAW_DIR = GO_DIR / "raw"

OUTPUT = RAW_DIR / "quickgo_recovered_namespaces.json"

GO_IDS = [
    "GO:0001228",
    "GO:0001541",
    "GO:0050821",
    "GO:0051117",
    "GO:0051123",
    "GO:1902430",
    "GO:1902894",
    "GO:1904075",
    "GO:2001237",
]

VALID = {
    "biological_process",
    "molecular_function",
    "cellular_component",
}

ids = ",".join(GO_IDS)

url = (
    "https://www.ebi.ac.uk/QuickGO/services/ontology/go/terms/"
    + ids
)

request = Request(
    url,
    headers={
        "Accept": "application/json",
        "User-Agent": "MSc-Bioinformatics-GO-QC/1.0",
    },
)

print("=" * 60)
print("QUICKGO NAMESPACE RECOVERY")
print("=" * 60)
print(f"GO terms requested: {len(GO_IDS)}")

for attempt in range(1, 4):

    try:

        with urlopen(request, timeout=60) as response:
            data = json.load(response)

        break

    except Exception as e:

        print(f"Attempt {attempt} failed: {e}")

        if attempt == 3:
            raise

        time.sleep(2)

terms = data.get("results", [])

print(f"Terms returned: {len(terms)}")

if len(terms) != len(GO_IDS):
    raise SystemExit(
        f"ERROR: Expected {len(GO_IDS)} terms, "
        f"but QuickGO returned {len(terms)}."
    )

result = {}

for term in terms:

    go_id = term.get("id")
    name = term.get("name")
    namespace = term.get("aspect")

    print(
        f"{go_id}: {name} | "
        f"namespace={namespace}"
    )

    if go_id not in GO_IDS:
        raise SystemExit(
            f"ERROR: QuickGO returned unexpected GO ID: {go_id}"
        )

    if namespace not in VALID:
        raise SystemExit(
            f"ERROR: Invalid namespace for {go_id}: {namespace}"
        )

    result[go_id] = {
        "GO_ID": go_id,
        "GO_Name": name,
        "GO_Namespace": namespace,
        "Source": "EMBL-EBI QuickGO",
    }

if set(result) != set(GO_IDS):
    raise SystemExit(
        "ERROR: Returned GO ID set does not exactly match requested set."
    )

with open(OUTPUT, "w", encoding="utf-8") as f:
    json.dump(result, f, indent=2, sort_keys=True)

print()
print("=" * 60)
print("QUICKGO RECOVERY: PASS")
print("=" * 60)
print(f"Saved: {OUTPUT}")
