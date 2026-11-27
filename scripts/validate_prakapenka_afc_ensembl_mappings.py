#!/usr/bin/env python3

import time
import requests
import pandas as pd
from pathlib import Path

BASE = Path(__file__).resolve().parents[1]

INPUT = BASE / "08_public_datasets/AFC_GWAS/us_holstein_AFC_TableS2_raw.csv"

OUTDIR = BASE / "12_candidate_gene_characterization/gwas_alternative_sources/afc_ensembl_mapping_validation"
OUTDIR.mkdir(parents=True, exist_ok=True)

OUTPUT = OUTDIR / "prakapenka_afc_ensembl_ARS_UCD2_mapping_validation.csv"
SUMMARY = OUTDIR / "mapping_validation_summary.txt"

URL = "https://rest.ensembl.org/variation/bos_taurus/{}?content-type=application/json"

df = pd.read_csv(INPUT)

results = []
session = requests.Session()
session.headers.update({"Content-Type": "application/json"})

print(f"Starting Ensembl validation for {len(df)} SNPs...\n")

for i, row in df.iterrows():
    rsid = str(row["SNP"]).strip()

    record = {
        "SNP": rsid,
        "Original_Chr": str(row["Chr"]).replace(".0", ""),
        "Original_Position": int(row["position"]),
        "Ensembl_ARS_UCD2_Chr": None,
        "Ensembl_ARS_UCD2_Position": None,
        "Assembly": None,
        "Mapping_Count": 0,
        "Mapping_Status": None,
        "Coordinate_Match": None,
        "Source": None,
    }

    try:
        response = session.get(URL.format(rsid), timeout=30)

        if response.status_code == 429:
            time.sleep(5)
            response = session.get(URL.format(rsid), timeout=30)

        if response.status_code != 200:
            record["Mapping_Status"] = f"HTTP_{response.status_code}"
            results.append(record)
            print(f"[{i+1}/{len(df)}] {rsid}: HTTP {response.status_code}")
            time.sleep(0.2)
            continue

        data = response.json()
        record["Source"] = data.get("source")

        mappings = [
            m for m in data.get("mappings", [])
            if m.get("assembly_name") == "ARS-UCD2.0"
        ]

        record["Mapping_Count"] = len(mappings)

        if len(mappings) == 0:
            record["Mapping_Status"] = "NO_ARS_UCD2_MAPPING"

        elif len(mappings) > 1:
            record["Mapping_Status"] = "MULTIPLE_ARS_UCD2_MAPPINGS"

        else:
            mapping = mappings[0]

            target_chr = str(mapping.get("seq_region_name"))
            target_pos = int(mapping.get("start"))

            record["Ensembl_ARS_UCD2_Chr"] = target_chr
            record["Ensembl_ARS_UCD2_Position"] = target_pos
            record["Assembly"] = mapping.get("assembly_name")

            original_chr = str(row["Chr"]).replace(".0", "")
            original_pos = int(row["position"])

            match = (
                target_chr == original_chr
                and target_pos == original_pos
            )

            record["Coordinate_Match"] = match
            record["Mapping_Status"] = (
                "EXACT_COORDINATE_MATCH"
                if match
                else "COORDINATE_DIFFERENCE"
            )

        results.append(record)

        print(
            f"[{i+1}/{len(df)}] {rsid}: "
            f"{record['Mapping_Status']}"
        )

    except Exception as e:
        record["Mapping_Status"] = "REQUEST_ERROR"
        record["Source"] = str(e)
        results.append(record)
        print(f"[{i+1}/{len(df)}] {rsid}: ERROR - {e}")

    time.sleep(0.2)

result_df = pd.DataFrame(results)
result_df.to_csv(OUTPUT, index=False)

total = len(result_df)
exact = int((result_df["Mapping_Status"] == "EXACT_COORDINATE_MATCH").sum())
different = int((result_df["Mapping_Status"] == "COORDINATE_DIFFERENCE").sum())
multiple = int((result_df["Mapping_Status"] == "MULTIPLE_ARS_UCD2_MAPPINGS").sum())
unmapped = int((result_df["Mapping_Status"] == "NO_ARS_UCD2_MAPPING").sum())
errors = int(result_df["Mapping_Status"].astype(str).str.contains(
    "HTTP_|REQUEST_ERROR", regex=True
).sum())

summary = f"""
PRAKAPENKA AFC — ENSEMBL ARS-UCD2.0 MAPPING VALIDATION
===========================================================

Total records: {total}
Exact chromosome + coordinate matches: {exact}
Coordinate differences: {different}
Multiple mappings: {multiple}
No ARS-UCD2.0 mappings: {unmapped}
Request errors: {errors}

Exact match proportion: {exact/total*100:.2f}%

Detailed results:
{OUTPUT}

IMPORTANT:
This validates rsID placement against mappings returned by Ensembl.
It does not, by itself, prove the original study's assembly designation.
Records must be interpreted alongside the source assembly and Ensembl mapping provenance.
"""

SUMMARY.write_text(summary)

print("\n" + summary)
print("Validation CSV:", OUTPUT)
print("Summary:", SUMMARY)
