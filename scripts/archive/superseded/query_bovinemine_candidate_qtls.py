import requests
from pathlib import Path
from datetime import date

BASE = Path("..")
OUT = BASE / "08_public_datasets"
RAW = OUT / "bovinemine_candidate_qtl_raw.tsv"
FINAL = OUT / "bovinemine_candidate_qtl.csv"

URL = "https://bovinemine.rnet.missouri.edu/bovinemine/service/query/results"

GENES = ["GDF9", "BMP15", "FSHR", "LHCGR", "AMH", "ESR1", "IGF1"]

all_rows = []

for gene in GENES:
    query = f'''<query name="qtl_by_gene" model="genomic"
    view="QTL.id QTL.trait"
    longDescription=""
    constraintLogic="A">
    <constraint path="QTL.organism.name" op="=" value="Bos taurus"/>
    <constraint path="QTL.genes.symbol" op="=" value="{gene}"/>
    </query>'''

    r = requests.get(
        URL,
        params={"query": query, "format": "tab"},
        timeout=60
    )
    r.raise_for_status()

    for line in r.text.strip().splitlines():
        if line.strip():
            parts = line.split("\t")
            if len(parts) >= 2:
                all_rows.append(
                    [gene, parts[0], parts[1]]
                )

# Save raw extracted records
with open(RAW, "w", encoding="utf-8") as f:
    f.write("Candidate_Gene\tQTL_ID\tQTL_Trait\n")
    for row in all_rows:
        f.write("\t".join(row) + "\n")

# Save clean CSV
with open(FINAL, "w", encoding="utf-8") as f:
    f.write("Candidate_Gene,QTL_ID,QTL_Trait\n")
    for gene, qtl_id, trait in all_rows:
        trait = trait.replace('"', '""')
        f.write(f'{gene},{qtl_id},"{trait}"\n')

print("Date accessed:", date.today())
print("Genes queried:", len(GENES))
print("QTL records:", len(all_rows))
print("Raw output:", RAW)
print("Processed output:", FINAL)
print("\nRecords by candidate gene:")

for gene in GENES:
    n = sum(row[0] == gene for row in all_rows)
    print(f"{gene}: {n}")
