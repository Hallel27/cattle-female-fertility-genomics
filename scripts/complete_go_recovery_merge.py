import csv
import json

BASE = "12_candidate_gene_characterization/go_characterization"

XREF_FILE = BASE + "/raw/ensembl_release116_gene_go_xrefs.json"
ORIGINAL_FILE = BASE + "/candidate_gene_go_annotations.csv"
RECOVERY_FILE = BASE + "/raw/ols_recovered_missing_go_terms.json"
OUTPUT_FILE = BASE + "/candidate_gene_go_annotations_complete.csv"

EXPECTED = {
    "GDF9": "ENSBTAG00000009478",
    "BMP15": "ENSBTAG00000045782",
    "FSHR": "ENSBTAG00000032424",
    "LHCGR": "ENSBTAG00000016573",
    "AMH": "ENSBTAG00000073397",
    "ESR1": "ENSBTAG00000007159",
    "IGF1": "ENSBTAG00000011082"
}

with open(XREF_FILE, encoding="utf-8") as f:
    xrefs = json.load(f)

with open(ORIGINAL_FILE, newline="", encoding="utf-8") as f:
    original = list(csv.DictReader(f))

with open(RECOVERY_FILE, encoding="utf-8") as f:
    recovered = json.load(f)

gene_go = {}

for gene, data in xrefs.items():
    gene_go[gene] = {
        "id": data["Ensembl_Gene_ID"],
        "go": set()
    }

    for item in data.get("response", []):
        if not isinstance(item, dict):
            continue

        dbname = str(item.get("dbname", "")).upper()
        go_id = item.get("primary_id") or item.get("display_id") or ""

        if dbname == "GO" and str(go_id).startswith("GO:"):
            gene_go[gene]["go"].add(str(go_id))

existing = {
    (row["Candidate_Gene"], row["GO_ID"])
    for row in original
}

final_rows = list(original)
added = []

for go_id, term in recovered.items():

    for gene, data in gene_go.items():

        if go_id not in data["go"]:
            continue

        pair = (gene, go_id)

        if pair in existing:
            continue

        final_rows.append({
            "Candidate_Gene": gene,
            "Ensembl_Gene_ID": data["id"],
            "GO_ID": go_id,
            "GO_Name": term.get("GO_Name", ""),
            "GO_Namespace": "",
            "GO_Definition": term.get("GO_Definition", ""),
            "Ensembl_Release": "116",
            "Reference_Genome": "ARS-UCD2.0",
            "Species": "bos_taurus"
        })

        existing.add(pair)
        added.append(pair)

fields = [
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

with open(OUTPUT_FILE, "w", newline="", encoding="utf-8") as f:
    writer = csv.DictWriter(f, fieldnames=fields)
    writer.writeheader()
    writer.writerows(final_rows)

ensembl_go = set()

for data in xrefs.values():
    for item in data.get("response", []):
        if not isinstance(item, dict):
            continue

        dbname = str(item.get("dbname", "")).upper()
        go_id = item.get("primary_id") or item.get("display_id") or ""

        if dbname == "GO" and str(go_id).startswith("GO:"):
            ensembl_go.add(str(go_id))

final_go = {
    row["GO_ID"]
    for row in final_rows
}

final_genes = {
    row["Candidate_Gene"]: row["Ensembl_Gene_ID"]
    for row in final_rows
}

pairs = [
    (row["Candidate_Gene"], row["GO_ID"])
    for row in final_rows
]

missing = ensembl_go - final_go
unexpected = final_go - ensembl_go
duplicates = len(pairs) != len(set(pairs))

print("=" * 60)
print("CORRECTED GO DATASET MERGE AND QC")
print("=" * 60)

print("Original records:", len(original))
print("Recovered associations added:", len(added))
print("Final records:", len(final_rows))

print()
print("Ensembl unique GO IDs:", len(ensembl_go))
print("Final unique GO IDs:", len(final_go))

print(
    "GO ID set integrity:",
    "PASS" if not missing and not unexpected else "FAIL"
)

if missing:
    print("Missing:", sorted(missing))

if unexpected:
    print("Unexpected:", sorted(unexpected))

print(
    "Release 116 gene ID integrity:",
    "PASS" if final_genes == EXPECTED else "FAIL"
)

print(
    "Duplicate gene-GO associations:",
    "FAIL" if duplicates else "PASS"
)

print()
print("Recovered associations added:")

for gene, go_id in added:
    print(gene, go_id)

print()
print("=" * 60)
