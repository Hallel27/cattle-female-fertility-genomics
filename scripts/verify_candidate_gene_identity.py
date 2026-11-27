import csv
import json
import time
import urllib.parse
import urllib.request
import xml.etree.ElementTree as ET
from pathlib import Path

PROJECT_DIR = Path("/home/hallel27/Msc_Bioinformatics/notebooks/thesis")
PHASE4_DIR = PROJECT_DIR / "Phase4_Bioinformatics"

INPUT_FILE = PHASE4_DIR / "01_gene_identity" / "apriori_candidate_genes.csv"
OUTPUT_FILE = PHASE4_DIR / "01_gene_identity" / "verified_candidate_gene_identity.csv"
RAW_DIR = PHASE4_DIR / "01_gene_identity" / "raw"

RAW_DIR.mkdir(parents=True, exist_ok=True)


def get_response(url):
    request = urllib.request.Request(
        url,
        headers={
            "User-Agent": "MSc-Bioinformatics-Research/1.0"
        }
    )

    with urllib.request.urlopen(request, timeout=30) as response:
        return response.read()


def get_json(url):
    return json.loads(get_response(url).decode("utf-8"))


def get_text(url):
    return get_response(url).decode("utf-8")


# Read the existing a priori candidate genes
with open(INPUT_FILE, newline="", encoding="utf-8") as f:
    genes = list(csv.DictReader(f))


results = []

for row in genes:

    gene = row["Candidate_Gene"]

    print(f"Processing {gene}...")

    # ---------------------------------------------------------
    # 1. NCBI Gene identity
    # ---------------------------------------------------------

    search_url = (
        "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esearch.fcgi?"
        + urllib.parse.urlencode({
            "db": "gene",
            "term": f"{gene}[Gene Name] AND Bos taurus[Organism]",
            "retmode": "json"
        })
    )

    search_data = get_json(search_url)
    gene_ids = search_data["esearchresult"]["idlist"]

    if not gene_ids:
        print(f"  WARNING: No NCBI Gene record found for {gene}")

        ncbi_gene_id = ""
        official_symbol = ""
        official_full_name = ""
        species = ""
        ensembl_gene_id = ""

    else:
        ncbi_gene_id = gene_ids[0]

        # -----------------------------------------------------
        # 2. NCBI Gene summary
        # -----------------------------------------------------

        summary_url = (
            "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esummary.fcgi?"
            + urllib.parse.urlencode({
                "db": "gene",
                "id": ncbi_gene_id,
                "retmode": "json"
            })
        )

        summary_data = get_json(summary_url)
        record = summary_data["result"][str(ncbi_gene_id)]

        official_symbol = record.get("name", "")
        official_full_name = record.get("description", "")
        species = record.get("organism", {}).get("scientificname", "")

        # -----------------------------------------------------
        # 3. Retrieve complete NCBI Gene XML
        # -----------------------------------------------------

        xml_url = (
            "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?"
            + urllib.parse.urlencode({
                "db": "gene",
                "id": ncbi_gene_id,
                "retmode": "xml"
            })
        )

        xml_text = get_text(xml_url)

        # Save raw NCBI XML for provenance
        raw_file = RAW_DIR / f"{gene}_NCBI_Gene_{ncbi_gene_id}.xml"

        with open(raw_file, "w", encoding="utf-8") as f:
            f.write(xml_text)

        # -----------------------------------------------------
        # 4. Extract Ensembl GENE ID from NCBI XML
        # -----------------------------------------------------

        ensembl_gene_id = ""

        root = ET.fromstring(xml_text)

        for dbtag in root.iter("Dbtag"):

            db_name = dbtag.findtext("Dbtag_db", default="")

            if db_name != "Ensembl":
                continue

            for object_id_str in dbtag.iter("Object-id_str"):

                identifier = object_id_str.text or ""

                # ENSBTAG = Bos taurus Ensembl GENE identifier
                if identifier.startswith("ENSBTAG"):
                    ensembl_gene_id = identifier.split(".")[0]
                    break

            if ensembl_gene_id:
                break

        if not ensembl_gene_id:
            print(f"  WARNING: Ensembl gene ID not found for {gene}")

    # ---------------------------------------------------------
    # 5. Combine verified information
    # ---------------------------------------------------------

    results.append({
        "Candidate_Gene": gene,
        "Official_Symbol": official_symbol,
        "Official_Full_Name": official_full_name,
        "Species": species,
        "NCBI_Gene_ID": ncbi_gene_id,
        "Ensembl_Gene_ID": ensembl_gene_id,
    })

    # Small pause between NCBI requests
    time.sleep(0.5)


# -------------------------------------------------------------
# 6. Save final verified identity dataset
# ------------------------------------------------------

fieldnames = [
    "Candidate_Gene",
    "Official_Symbol",
    "Official_Full_Name",
    "Species",
    "NCBI_Gene_ID",
    "Ensembl_Gene_ID",
]

with open(OUTPUT_FILE, "w", newline="", encoding="utf-8") as f:
    writer = csv.DictWriter(f, fieldnames=fieldnames)
    writer.writeheader()
    writer.writerows(results)


print()
print("Verified gene identity dataset saved to:")
print(OUTPUT_FILE)
print(f"Genes processed: {len(results)}")
print("Raw NCBI records saved to:")
print(RAW_DIR)
