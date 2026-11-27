#!/usr/bin/env python3

from pathlib import Path
import pandas as pd


BASE = (
    Path.home()
    / "Msc_Bioinformatics"
    / "notebooks"
    / "thesis"
    / "Phase4_Bioinformatics"
)

AFC_DIR = BASE / "08_public_datasets" / "AFC_GWAS"
CI_DIR = BASE / "08_public_datasets" / "CI_GWAS"
CANADIAN_DIR = BASE / "08_public_datasets"

OUT_DIR = BASE / "12_candidate_gene_characterization"
QC_DIR = BASE / "10_quality_control"

OUTPUT = OUT_DIR / "candidate_gene_broader_gwas_regions.csv"
QC_OUTPUT = QC_DIR / "candidate_gene_broader_gwas_regions_qc.csv"


def normalize_chr(value):
    if pd.isna(value):
        return None

    text = str(value).strip()

    if text.endswith(".0"):
        text = text[:-2]

    text = text.replace("chr", "").replace("CHR", "").strip()

    return text


def numeric(value):
    if pd.isna(value):
        return None

    try:
        return float(value)
    except Exception:
        return None


def add_record(
    records,
    study,
    trait,
    evidence_type,
    source_table,
    chromosome,
    start,
    end,
    signal_id=None,
    gene_context=None,
    effect=None,
    p_value=None,
    notes=None,
):
    chromosome = normalize_chr(chromosome)
    start = numeric(start)
    end = numeric(end)

    if chromosome is None or start is None or end is None:
        return

    start = int(round(start))
    end = int(round(end))

    if start > end:
        start, end = end, start

    records.append(
        {
            "Study": study,
            "Trait": trait,
            "Evidence_Type": evidence_type,
            "Source_Table": source_table,
            "Chromosome": chromosome,
            "Start_ARS_UCD2.0": start,
            "End_ARS_UCD2.0": end,
            "Region_Length_bp": end - start + 1,
            "Signal_ID": signal_id,
            "Gene_Context": gene_context,
            "Effect": effect,
            "P_value": p_value,
            "Notes": notes,
        }
    )


records = []


# ============================================================
# 1. PRAKAPENKA 2023 AFC — TABLE S3
# ============================================================

s3_path = AFC_DIR / "Table_S3.xlsx"

if not s3_path.exists():
    raise FileNotFoundError(f"Missing file: {s3_path}")

s3 = pd.read_excel(s3_path)

required = [
    "SNP",
    "Chr",
    "position",
    "Trait",
    "Test",
    "Effect",
]

missing = [x for x in required if x not in s3.columns]

if missing:
    raise ValueError(f"Table S3 missing columns: {missing}")

s3 = s3[s3["SNP"].notna()].copy()

for _, row in s3.iterrows():
    add_record(
        records=records,
        study="Prakapenka et al. 2023",
        trait="AFC",
        evidence_type="GWAS dominance signal",
        source_table="Table S3",
        chromosome=row["Chr"],
        start=row["position"],
        end=row["position"],
        signal_id=row["SNP"],
        gene_context=None,
        effect=row["Effect"],
        p_value=None,
        notes=(
            "Reported dominance AFC GWAS signal. "
            "Single SNP coordinate retained because Table S3 "
            "does not provide a regional interval."
        ),
    )


# ============================================================
# 2. PRAKAPENKA 2023 AFC — TABLE S4
# ============================================================

s4_path = AFC_DIR / "Table_S4.xlsx"

if not s4_path.exists():
    raise FileNotFoundError(f"Missing file: {s4_path}")

s4 = pd.read_excel(s4_path)

required = [
    "rs_num",
    "Chr",
    "position",
    "Gene_1Mb",
    "Trait",
    "Test",
    "Effect",
]

missing = [x for x in required if x not in s4.columns]

if missing:
    raise ValueError(f"Table S4 missing columns: {missing}")

s4 = s4[s4["rs_num"].notna()].copy()

for _, row in s4.iterrows():
    add_record(
        records=records,
        study="Prakapenka et al. 2023",
        trait="AFC",
        evidence_type="GWAS signal with reported Gene_1Mb context",
        source_table="Table S4",
        chromosome=row["Chr"],
        start=row["position"],
        end=row["position"],
        signal_id=row["rs_num"],
        gene_context=row["Gene_1Mb"],
        effect=row["Effect"],
        p_value=None,
        notes=(
            "Reported AFC signal with Gene_1Mb field retained exactly "
            "as supplied by the supplementary table. No artificial "
            "regional interval was created from the Gene_1Mb label."
        ),
    )


# ============================================================
# 3. ATASHI 2020 CI — REPORTED 50 SNP WINDOWS
# ============================================================

atashi_path = (
    CI_DIR
    / "Atashi_2020"
    / "Atashi_CI_50SNP_associated_windows_ARS-UCD2.0.csv"
)

if not atashi_path.exists():
    raise FileNotFoundError(f"Missing file: {atashi_path}")

atashi = pd.read_csv(atashi_path)

required = [
    "ARS-UCD2.0_chromosome",
    "ARS-UCD2.0_start",
    "ARS-UCD2.0_end",
]

missing = [x for x in required if x not in atashi.columns]

if missing:
    raise ValueError(f"Atashi dataset missing columns: {missing}")

for _, row in atashi.iterrows():

    parity = row.get("Parity", None)
    variance = row.get("Variance_explained_percent", None)

    notes = (
        "Reported 50 SNP CI associated window harmonized to ARS-UCD2.0."
    )

    if pd.notna(parity):
        notes += f" Parity: {parity}."

    if pd.notna(variance):
        notes += f" Variance explained: {variance}%."

    add_record(
        records=records,
        study="Atashi et al. 2020",
        trait="CI",
        evidence_type="GWAS associated 50 SNP window",
        source_table=(
            "Atashi_CI_50SNP_associated_windows_ARS-UCD2.0.csv"
        ),
        chromosome=row["ARS-UCD2.0_chromosome"],
        start=row["ARS-UCD2.0_start"],
        end=row["ARS-UCD2.0_end"],
        signal_id=None,
        gene_context=None,
        effect=None,
        p_value=None,
        notes=notes,
    )


# ============================================================
# 4. MINOZZI 2013 CI
# ============================================================

minozzi_path = (
    CI_DIR
    / "Minozzi_2013"
    / "Minozzi_2013_CI_ARS-UCD2.0.csv"
)

if not minozzi_path.exists():
    raise FileNotFoundError(f"Missing file: {minozzi_path}")

minozzi = pd.read_csv(minozzi_path)

required = [
    "SNP_ID",
    "Trait",
    "ARS_UCD2.0_Chromosome",
    "ARS_UCD2.0_Position_bp",
]

missing = [x for x in required if x not in minozzi.columns]

if missing:
    raise ValueError(f"Minozzi dataset missing columns: {missing}")

minozzi = minozzi[minozzi["SNP_ID"].notna()].copy()

for _, row in minozzi.iterrows():
    add_record(
        records=records,
        study="Minozzi et al. 2013",
        trait="CI",
        evidence_type="Reported CI GWAS signal",
        source_table="Table 2",
        chromosome=row["ARS_UCD2.0_Chromosome"],
        start=row["ARS_UCD2.0_Position_bp"],
        end=row["ARS_UCD2.0_Position_bp"],
        signal_id=row["SNP_ID"],
        gene_context=None,
        effect=row.get("Effect", None),
        p_value=row.get("P_value", None),
        notes=(
            "Reported CI associated SNP. Single SNP coordinate retained "
            "because the standardized extracted dataset does not provide "
            "a coordinate resolved regional interval."
        ),
    )


# ============================================================
# 5. NAYERI 2016 CANADIAN HOLSTEIN
# ============================================================

canadian_path = (
    CANADIAN_DIR
    / "canadian_holstein_fertility_S2_raw.csv"
)

if not canadian_path.exists():
    raise FileNotFoundError(f"Missing file: {canadian_path}")

canadian = pd.read_csv(canadian_path)

required = [
    "SNPID",
    "Chromosome",
    "Position",
    "Trait",
]

missing = [x for x in required if x not in canadian.columns]

if missing:
    raise ValueError(
        f"Canadian dataset missing columns: {missing}"
    )

canadian = canadian[canadian["SNPID"].notna()].copy()

for _, row in canadian.iterrows():

    trait_value = str(row["Trait"]).strip()

    if trait_value == "Days_open(DO)":

        trait = "DO"
        evidence_type = "Reported DO GWAS signal"

        notes = (
            "Direct target fertility trait: Days Open (DO). "
            "Reported significant SNP retained at its harmonized coordinate."
        )

    elif trait_value == "Calving_to_first_service(CTFS)":

        trait = "CTFS"
        evidence_type = "Supporting fertility GWAS signal"

        notes = (
            "Supporting fertility trait only. CTFS is not treated as CI "
            "and is not one of the three primary target traits."
        )

    else:

        trait = trait_value
        evidence_type = "Reported fertility GWAS signal"

        notes = (
            "Trait retained exactly as supplied in the source dataset."
        )

    add_record(
        records=records,
        study="Nayeri et al. 2016",
        trait=trait,
        evidence_type=evidence_type,
        source_table="Additional file 8 / Table S2",
        chromosome=row["Chromosome"],
        start=row["Position"],
        end=row["Position"],
        signal_id=row["SNPID"],
        gene_context=None,
        effect=None,
        p_value=row.get("P-value (nominal)", None),
        notes=notes,
    )


# ============================================================
# CREATE SOURCE EVIDENCE DATASET
# ============================================================

if not records:
    raise RuntimeError(
        "No broader GWAS evidence records were extracted."
    )

df = pd.DataFrame(records)

df = df.drop_duplicates(
    subset=[
        "Study",
        "Trait",
        "Source_Table",
        "Chromosome",
        "Start_ARS_UCD2.0",
        "End_ARS_UCD2.0",
        "Signal_ID",
    ],
    keep="first",
).reset_index(drop=True)


# ============================================================
# LOAD CANDIDATE GENE REGIONS
# ============================================================

region_path = (
    OUT_DIR
    / "candidate_gene_genomic_region_characterization.csv"
)

if not region_path.exists():
    raise FileNotFoundError(
        f"Missing candidate gene region file: {region_path}"
    )

genes = pd.read_csv(region_path)

print("\nCandidate gene region columns:")
print(list(genes.columns))


# ------------------------------------------------------------
# Identify actual column names without changing the source file
# ------------------------------------------------------------

gene_col_candidates = [
    "Candidate_Gene",
    "Candidate gene",
    "Gene",
]

chr_candidates = [
    "Chromosome",
    "Chr",
    "ARS-UCD2.0_Chromosome",
]

start_candidates = [
    "Region_Start",
    "Start",
    "Region_start",
]

end_candidates = [
    "Region_End",
    "End",
    "Region_end",
]

ensembl_candidates = [
    "Ensembl_Gene",
    "Ensembl Gene ID",
    "Ensembl_ID",
    "Ensembl_Gene_ID",
]


def find_column(candidates, columns, label):
    for candidate in candidates:
        if candidate in columns:
            return candidate

    raise ValueError(
        f"Could not identify {label} column. "
        f"Available columns: {list(columns)}"
    )


gene_col = find_column(
    gene_col_candidates,
    genes.columns,
    "candidate gene",
)

chr_col = find_column(
    chr_candidates,
    genes.columns,
    "chromosome",
)

start_col = find_column(
    start_candidates,
    genes.columns,
    "region start",
)

end_col = find_column(
    end_candidates,
    genes.columns,
    "region end",
)

ensembl_col = None

for candidate in ensembl_candidates:
    if candidate in genes.columns:
        ensembl_col = candidate
        break


genes[chr_col] = genes[chr_col].map(normalize_chr)

genes[start_col] = pd.to_numeric(
    genes[start_col],
    errors="coerce",
)

genes[end_col] = pd.to_numeric(
    genes[end_col],
    errors="coerce",
)


# ============================================================
# MAP GWAS EVIDENCE TO CANDIDATE GENE REGIONS
# ============================================================

mapped_rows = []

for _, region in df.iterrows():

    region_chr = normalize_chr(region["Chromosome"])

    region_start = int(region["Start_ARS_UCD2.0"])
    region_end = int(region["End_ARS_UCD2.0"])

    overlaps = genes[
        (genes[chr_col] == region_chr)
        & (genes[start_col] <= region_end)
        & (genes[end_col] >= region_start)
    ]

    if overlaps.empty:

        row = region.to_dict()

        row["Candidate_Gene"] = None
        row["Ensembl_Gene_ID"] = None
        row["Candidate_Gene_Overlap"] = False

        mapped_rows.append(row)

    else:

        for _, gene in overlaps.iterrows():

            row = region.to_dict()

            row["Candidate_Gene"] = gene[gene_col]

            if ensembl_col is not None:
                row["Ensembl_Gene_ID"] = gene[ensembl_col]
            else:
                row["Ensembl_Gene_ID"] = None

            row["Candidate_Gene_Overlap"] = True

            mapped_rows.append(row)


mapped = pd.DataFrame(mapped_rows)


# ============================================================
# OVERLAP TYPE
# ============================================================

mapped["Overlap_Type"] = "No_candidate_gene_overlap"

mapped.loc[
    mapped["Candidate_Gene_Overlap"] == True,
    "Overlap_Type",
] = "Candidate_gene_region_overlap"


# ============================================================
# COLUMN ORDER
# ============================================================

column_order = [
    "Study",
    "Trait",
    "Evidence_Type",
    "Source_Table",
    "Chromosome",
    "Start_ARS_UCD2.0",
    "End_ARS_UCD2.0",
    "Region_Length_bp",
    "Signal_ID",
    "Gene_Context",
    "Effect",
    "P_value",
    "Candidate_Gene",
    "Ensembl_Gene_ID",
    "Candidate_Gene_Overlap",
    "Overlap_Type",
    "Notes",
]

mapped = mapped[column_order]


# ============================================================
# QC
# ============================================================

qc = []

qc.append(
    {
        "Metric": "Total extracted GWAS evidence records",
        "Value": len(df),
        "Status": "PASS" if len(df) > 0 else "FAIL",
    }
)

qc.append(
    {
        "Metric": "Final mapping records",
        "Value": len(mapped),
        "Status": "PASS" if len(mapped) > 0 else "FAIL",
    }
)

qc.append(
    {
        "Metric": "Studies represented",
        "Value": mapped["Study"].nunique(),
        "Status": (
            "PASS"
            if mapped["Study"].nunique() == 4
            else "FAIL"
        ),
    }
)

qc.append(
    {
        "Metric": "AFC records",
        "Value": int((mapped["Trait"] == "AFC").sum()),
        "Status": "PASS",
    }
)

qc.append(
    {
        "Metric": "CI records",
        "Value": int((mapped["Trait"] == "CI").sum()),
        "Status": "PASS",
    }
)

qc.append(
    {
        "Metric": "DO records",
        "Value": int((mapped["Trait"] == "DO").sum()),
        "Status": "PASS",
    }
)

qc.append(
    {
        "Metric": "CTFS supporting records",
        "Value": int((mapped["Trait"] == "CTFS").sum()),
        "Status": "PASS",
    }
)

qc.append(
    {
        "Metric": "Candidate gene overlap records",
        "Value": int(
            mapped["Candidate_Gene_Overlap"].sum()
        ),
        "Status": "PASS",
    }
)

qc.append(
    {
        "Metric": "Missing chromosome",
        "Value": int(mapped["Chromosome"].isna().sum()),
        "Status": (
            "PASS"
            if mapped["Chromosome"].isna().sum() == 0
            else "FAIL"
        ),
    }
)


# ============================================================
# SAVE
# ============================================================

OUT_DIR.mkdir(parents=True, exist_ok=True)
QC_DIR.mkdir(parents=True, exist_ok=True)

mapped.to_csv(OUTPUT, index=False)
pd.DataFrame(qc).to_csv(QC_OUTPUT, index=False)


# ============================================================
# REPORT
# ============================================================

print("\n=== 5.2.5.3 BROADER GWAS REGION EVIDENCE ===")

print(f"Extracted records: {len(df)}")
print(f"Final mapping records: {len(mapped)}")

print("\nEvidence by study:")
print(mapped["Study"].value_counts().to_string())

print("\nEvidence by trait:")
print(mapped["Trait"].value_counts().to_string())

print("\nCandidate gene overlaps:")

overlap = mapped[
    mapped["Candidate_Gene_Overlap"] == True
]

if overlap.empty:
    print("None")
else:
    print(
        overlap[
            [
                "Study",
                "Trait",
                "Candidate_Gene",
                "Signal_ID",
                "Start_ARS_UCD2.0",
                "End_ARS_UCD2.0",
            ]
        ].to_string(index=False)
    )

print("\nQC:")
print(pd.DataFrame(qc).to_string(index=False))

print(f"\nOutput: {OUTPUT}")
print(f"QC: {QC_OUTPUT}")

print("\n=== 5.2.5.3 COMPLETE ===")
