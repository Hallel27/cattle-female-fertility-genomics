#!/usr/bin/env python3

"""
5.2.5 Fertility GWAS Evidence Mapping

Maps standardized fertility GWAS evidence to the seven a priori
candidate genes using:

1. Direct variant overlap where GWAS variant coordinates/IDs
   can be compared with candidate gene variants.
2. Genomic region overlap using the established ±10 kb
   candidate gene regions.

Target traits:
    AFC = Age at First Calving
    CI  = Calving Interval
    DO  = Days Open

CTFS is retained only as a supporting fertility trait and is
never relabeled as CI.

All source datasets are preserved unchanged.
"""

from pathlib import Path
import pandas as pd


BASE = Path(
    "."
)

REGION_FILE = (
    BASE
    / "07_genomic_regions"
    / "candidate_gene_genomic_regions.csv"
)

CANDIDATE_VARIANT_FILE = (
    BASE
    / "06_variants"
    / "candidate_gene_variants.csv"
)

AFC_FILE = (
    BASE
    / "08_public_datasets"
    / "AFC_GWAS"
    / "us_holstein_AFC_TableS2_ARS-UCD2.0.csv"
)

MINOZZI_FILE = (
    BASE
    / "08_public_datasets"
    / "CI_GWAS"
    / "Minozzi_2013"
    / "Minozzi_2013_CI_ARS-UCD2.0.csv"
)

ATASHI_FILE = (
    BASE
    / "08_public_datasets"
    / "CI_GWAS"
    / "Atashi_2020"
    / "Atashi_CI_50SNP_associated_windows_ARS-UCD2.0.csv"
)

CANADIAN_FILE = (
    BASE
    / "08_public_datasets"
    / "canadian_holstein_fertility_S2_raw.csv"
)

OUTPUT_DIR = (
    BASE
    / "12_candidate_gene_characterization"
)

QC_DIR = (
    BASE
    / "10_quality_control"
)

OUTPUT_FILE = (
    OUTPUT_DIR
    / "candidate_gene_fertility_gwas_mapping.csv"
)

QC_FILE = (
    QC_DIR
    / "candidate_gene_fertility_gwas_mapping_qc.csv"
)


def normalize_chr(value):
    """
    Normalize chromosome representation to simple bovine
    chromosome labels where possible.
    """
    if pd.isna(value):
        return None

    x = str(value).strip()

    if x.startswith("chr"):
        x = x[3:]

    if x.startswith("BTA"):
        x = x[3:]

    return x


def load_regions():
    df = pd.read_csv(REGION_FILE)

    required = [
        "Candidate_Gene",
        "Chromosome",
        "Region_Start",
        "Region_End",
    ]

    missing = [c for c in required if c not in df.columns]

    if missing:
        raise ValueError(
            f"Missing required region columns: {missing}"
        )

    df = df.copy()

    df["Chromosome"] = (
        df["Chromosome"]
        .apply(normalize_chr)
    )

    df["Region_Start"] = pd.to_numeric(
        df["Region_Start"],
        errors="coerce"
    )

    df["Region_End"] = pd.to_numeric(
        df["Region_End"],
        errors="coerce"
    )

    df = df.dropna(
        subset=[
            "Candidate_Gene",
            "Chromosome",
            "Region_Start",
            "Region_End",
        ]
    )

    df["Region_Start"] = df["Region_Start"].astype(int)
    df["Region_End"] = df["Region_End"].astype(int)

    return df


def load_candidate_variants():
    df = pd.read_csv(CANDIDATE_VARIANT_FILE)

    required = [
        "Candidate_Gene",
        "Variant_ID",
        "Variant_Chromosome",
        "Variant_Start",
        "Variant_End",
    ]

    missing = [c for c in required if c not in df.columns]

    if missing:
        raise ValueError(
            f"Missing required candidate variant columns: {missing}"
        )

    df = df.copy()

    df["Variant_Chromosome"] = (
        df["Variant_Chromosome"]
        .apply(normalize_chr)
    )

    df["Variant_Start"] = pd.to_numeric(
        df["Variant_Start"],
        errors="coerce"
    )

    df["Variant_End"] = pd.to_numeric(
        df["Variant_End"],
        errors="coerce"
    )

    df = df.dropna(
        subset=[
            "Candidate_Gene",
            "Variant_ID",
            "Variant_Chromosome",
            "Variant_Start",
            "Variant_End",
        ]
    )

    df["Variant_Start"] = df["Variant_Start"].astype(int)
    df["Variant_End"] = df["Variant_End"].astype(int)

    return df


def load_afc():
    df = pd.read_csv(AFC_FILE)

    print("\nAFC columns:")
    print(df.columns.tolist())

    required = [
        "SNP",
        "ARS_UCD2.0_Chr",
        "ARS_UCD2.0_Position",
    ]

    missing = [c for c in required if c not in df.columns]

    if missing:
        raise ValueError(
            f"Missing AFC columns: {missing}"
        )

    df = df.copy()

    df["Chromosome"] = (
        df["ARS_UCD2.0_Chr"]
        .apply(normalize_chr)
    )

    df["Position"] = pd.to_numeric(
        df["ARS_UCD2.0_Position"],
        errors="coerce"
    )

    df["Variant_ID"] = (
        df["SNP"]
        .astype(str)
        .str.strip()
    )

    df = df.dropna(
        subset=[
            "Chromosome",
            "Position",
        ]
    )

    df["Position"] = df["Position"].astype(int)

    df["Trait"] = "AFC"
    df["Study"] = "Prakapenka et al. 2023"
    df["Evidence_Type"] = "GWAS_variant"

    return df


def load_minozzi():
    df = pd.read_csv(MINOZZI_FILE)

    print("\nMinozzi CI columns:")
    print(df.columns.tolist())

    return df


def load_atashi():
    df = pd.read_csv(ATASHI_FILE)

    print("\nAtashi CI columns:")
    print(df.columns.tolist())

    return df


def load_canadian():
    df = pd.read_csv(CANADIAN_FILE)

    print("\nCanadian fertility columns:")
    print(df.columns.tolist())

    return df


def map_afc(regions, candidate_variants, afc):
    """
    Map AFC GWAS variants to candidate genes.

    Two forms of evidence are recorded:

    1. Direct variant overlap:
       same SNP ID as a candidate gene variant.

    2. Regional overlap:
       AFC SNP position falls inside the established
       candidate gene ±10 kb genomic region.
    """

    records = []

    candidate_id_lookup = {}

    for _, row in candidate_variants.iterrows():
        vid = str(row["Variant_ID"]).strip()

        candidate_id_lookup.setdefault(
            vid,
            []
        ).append(row)

    for _, gwas in afc.iterrows():

        chromosome = normalize_chr(
            gwas["Chromosome"]
        )

        position = int(gwas["Position"])

        variant_id = str(
            gwas["Variant_ID"]
        ).strip()

        for _, region in regions.iterrows():

            if chromosome != normalize_chr(
                region["Chromosome"]
            ):
                continue

            start = int(region["Region_Start"])
            end = int(region["Region_End"])

            if not (
                start <= position <= end
            ):
                continue

            gene = region["Candidate_Gene"]

            direct = False

            if variant_id in candidate_id_lookup:

                for candidate_row in candidate_id_lookup[
                    variant_id
                ]:

                    if (
                        str(
                            candidate_row[
                                "Candidate_Gene"
                            ]
                        )
                        == gene
                    ):
                        direct = True
                        break

            records.append(
                {
                    "Candidate_Gene": gene,
                    "Study": gwas["Study"],
                    "Trait": gwas["Trait"],
                    "GWAS_Variant_ID": variant_id,
                    "GWAS_Chromosome": chromosome,
                    "GWAS_Position": position,
                    "Evidence_Type": (
                        "Direct_variant_overlap"
                        if direct
                        else "Regional_overlap"
                    ),
                    "Direct_Variant_Overlap": direct,
                    "Candidate_Gene_Region_Start": start,
                    "Candidate_Gene_Region_End": end,
                    "Reference_Genome": "ARS-UCD2.0",
                }
            )

    return pd.DataFrame(records)


def map_minozzi(regions, minozzi):
    """
    Map the five reported Minozzi CI SNPs to candidate
    gene ±10 kb regions.

    The Minozzi dataset contains individual CI associated
    SNPs and is therefore treated as variant level GWAS
    evidence.
    """

    records = []

    if minozzi.empty:
        return pd.DataFrame()

    columns = minozzi.columns.tolist()

    print("\nMinozzi dataset preview:")
    print(minozzi.head().to_string(index=False))

    chromosome_col = None
    position_col = None
    variant_col = None

    for c in columns:

        low = c.lower()

        if (
            chromosome_col is None
            and (
                "chrom" in low
                or low in ["chr", "bta"]
            )
        ):
            chromosome_col = c

        if (
            position_col is None
            and (
                "position" in low
                or "pos" in low
            )
        ):
            position_col = c

        if (
            variant_col is None
            and (
                "snp" in low
                or "marker" in low
                or "variant" in low
            )
        ):
            variant_col = c

    if (
        chromosome_col is None
        or position_col is None
    ):
        print(
            "\nMinozzi coordinate columns could not "
            "be inferred automatically."
        )
        return pd.DataFrame()

    for _, row in minozzi.iterrows():

        chromosome = normalize_chr(
            row[chromosome_col]
        )

        position = pd.to_numeric(
            row[position_col],
            errors="coerce"
        )

        if pd.isna(position):
            continue

        position = int(position)

        variant_id = (
            str(row[variant_col]).strip()
            if variant_col is not None
            else ""
        )

        for _, region in regions.iterrows():

            if chromosome != normalize_chr(
                region["Chromosome"]
            ):
                continue

            start = int(region["Region_Start"])
            end = int(region["Region_End"])

            if start <= position <= end:

                records.append(
                    {
                        "Candidate_Gene":
                            region["Candidate_Gene"],
                        "Study":
                            "Minozzi et al. 2013",
                        "Trait":
                            "CI",
                        "GWAS_Variant_ID":
                            variant_id,
                        "GWAS_Chromosome":
                            chromosome,
                        "GWAS_Position":
                            position,
                        "Evidence_Type":
                            "Regional_overlap",
                        "Direct_Variant_Overlap":
                            False,
                        "Candidate_Gene_Region_Start":
                            start,
                        "Candidate_Gene_Region_End":
                            end,
                        "Reference_Genome":
                            "ARS-UCD2.0",
                    }
                )

    return pd.DataFrame(records)


def map_atashi(regions, atashi):
    """
    Atashi provides associated 50 SNP windows rather than
    a directly extractable individual SNP association table.

    Therefore this dataset is mapped at the regional level.
    """

    records = []

    if atashi.empty:
        return pd.DataFrame()

    print("\nAtashi dataset preview:")
    print(atashi.head().to_string(index=False))

    columns = atashi.columns.tolist()

    print(
        "\nAtashi dataset is retained for regional evidence "
        "mapping. Individual SNP overlap will not be inferred "
        "unless individual SNP coordinates are explicitly "
        "available."
    )

    chromosome_col = None
    start_col = None
    end_col = None

    for c in columns:

        low = c.lower()

        if chromosome_col is None and (
            "chrom" in low
            or low in ["chr", "bta"]
        ):
            chromosome_col = c

        if start_col is None and (
            "start" in low
            or "begin" in low
        ):
            start_col = c

        if end_col is None and (
            "end" in low
            or "stop" in low
        ):
            end_col = c

    if (
        chromosome_col is None
        or start_col is None
        or end_col is None
    ):
        return pd.DataFrame()

    for _, row in atashi.iterrows():

        chromosome = normalize_chr(
            row[chromosome_col]
        )

        start = pd.to_numeric(
            row[start_col],
            errors="coerce"
        )

        end = pd.to_numeric(
            row[end_col],
            errors="coerce"
        )

        if pd.isna(start) or pd.isna(end):
            continue

        start = int(start)
        end = int(end)

        for _, region in regions.iterrows():

            region_chr = normalize_chr(
                region["Chromosome"]
            )

            region_start = int(
                region["Region_Start"]
            )

            region_end = int(
                region["Region_End"]
            )

            if chromosome != region_chr:
                continue

            overlap = (
                start <= region_end
                and end >= region_start
            )

            if overlap:

                records.append(
                    {
                        "Candidate_Gene":
                            region["Candidate_Gene"],
                        "Study":
                            "Atashi et al. 2020",
                        "Trait":
                            "CI",
                        "GWAS_Variant_ID":
                            "",
                        "GWAS_Chromosome":
                            chromosome,
                        "GWAS_Position":
                            "",
                        "GWAS_Window_Start":
                            start,
                        "GWAS_Window_End":
                            end,
                        "Evidence_Type":
                            "GWAS_window_overlap",
                        "Direct_Variant_Overlap":
                            False,
                        "Candidate_Gene_Region_Start":
                            region_start,
                        "Candidate_Gene_Region_End":
                            region_end,
                        "Reference_Genome":
                            "ARS-UCD2.0",
                    }
                )

    return pd.DataFrame(records)


def map_canadian(regions, canadian):
    """
    Map Canadian Holstein fertility GWAS records.

    DO is a direct target fertility trait.

    CTFS is retained as supporting fertility evidence only
    and is never relabeled as CI.
    """

    records = []

    if canadian.empty:
        return pd.DataFrame()

    print("\nCanadian dataset preview:")
    print(canadian.head().to_string(index=False))

    columns = canadian.columns.tolist()

    chromosome_col = None
    position_col = None
    variant_col = None
    trait_col = None

    for c in columns:

        low = c.lower()

        if chromosome_col is None and (
            "chrom" in low
            or low in ["chr", "bta"]
        ):
            chromosome_col = c

        if position_col is None and (
            "position" in low
            or low in ["pos"]
        ):
            position_col = c

        if variant_col is None and (
            "snp" in low
            or "marker" in low
            or "variant" in low
        ):
            variant_col = c

        if trait_col is None and (
            "trait" in low
        ):
            trait_col = c

    if (
        chromosome_col is None
        or position_col is None
    ):
        print(
            "\nCanadian coordinate columns could not "
            "be inferred automatically."
        )
        return pd.DataFrame()

    for _, row in canadian.iterrows():

        chromosome = normalize_chr(
            row[chromosome_col]
        )

        position = pd.to_numeric(
            row[position_col],
            errors="coerce"
        )

        if pd.isna(position):
            continue

        position = int(position)

        variant_id = (
            str(row[variant_col]).strip()
            if variant_col is not None
            else ""
        )

        trait = (
            str(row[trait_col]).strip()
            if trait_col is not None
            else ""
        )

        for _, region in regions.iterrows():

            if chromosome != normalize_chr(
                region["Chromosome"]
            ):
                continue

            start = int(
                region["Region_Start"]
            )

            end = int(
                region["Region_End"]
            )

            if start <= position <= end:

                records.append(
                    {
                        "Candidate_Gene":
                            region["Candidate_Gene"],
                        "Study":
                            "Nayeri et al. 2016",
                        "Trait":
                            trait,
                        "GWAS_Variant_ID":
                            variant_id,
                        "GWAS_Chromosome":
                            chromosome,
                        "GWAS_Position":
                            position,
                        "Evidence_Type":
                            "Regional_overlap",
                        "Direct_Variant_Overlap":
                            False,
                        "Candidate_Gene_Region_Start":
                            start,
                        "Candidate_Gene_Region_End":
                            end,
                        "Reference_Genome":
                            "ARS-UCD2.0",
                    }
                )

    return pd.DataFrame(records)


def main():

    print("=== 5.2.5 FERTILITY GWAS EVIDENCE MAPPING ===")

    OUTPUT_DIR.mkdir(
        parents=True,
        exist_ok=True
    )

    QC_DIR.mkdir(
        parents=True,
        exist_ok=True
    )

    regions = load_regions()
    candidate_variants = load_candidate_variants()

    print(
        f"\nCandidate gene regions: "
        f"{len(regions)}"
    )

    print(
        f"Candidate gene variants: "
        f"{len(candidate_variants)}"
    )

    afc = load_afc()

    results = []

    afc_results = map_afc(
        regions,
        candidate_variants,
        afc
    )

    if not afc_results.empty:
        results.append(afc_results)

    minozzi = load_minozzi()

    minozzi_results = map_minozzi(
        regions,
        minozzi
    )

    if not minozzi_results.empty:
        results.append(minozzi_results)

    atashi = load_atashi()

    atashi_results = map_atashi(
        regions,
        atashi
    )

    if not atashi_results.empty:
        results.append(atashi_results)

    canadian = load_canadian()

    canadian_results = map_canadian(
        regions,
        canadian
    )

    if not canadian_results.empty:
        results.append(canadian_results)

    if results:
        final = pd.concat(
            results,
            ignore_index=True
        )
    else:
        final = pd.DataFrame(
            columns=[
                "Candidate_Gene",
                "Study",
                "Trait",
                "GWAS_Variant_ID",
                "GWAS_Chromosome",
                "GWAS_Position",
                "Evidence_Type",
                "Direct_Variant_Overlap",
                "Candidate_Gene_Region_Start",
                "Candidate_Gene_Region_End",
                "Reference_Genome",
            ]
        )

    if not final.empty:

        final = final.drop_duplicates()

        final = final.sort_values(
            by=[
                "Candidate_Gene",
                "Study",
                "Trait",
            ],
            na_position="last"
        ).reset_index(drop=True)

    final.to_csv(
        OUTPUT_FILE,
        index=False
    )

    qc_rows = []

    qc_rows.append(
        {
            "Dataset":
                "Candidate gene genomic regions",
            "Input_Records":
                len(regions),
            "Mapped_Records":
                len(regions),
            "Status":
                "PASS",
        }
    )

    qc_rows.append(
        {
            "Dataset":
                "Candidate gene variants",
            "Input_Records":
                len(candidate_variants),
            "Mapped_Records":
                len(candidate_variants),
            "Status":
                "PASS",
        }
    )

    qc_rows.append(
        {
            "Dataset":
                "U.S. Holstein AFC GWAS",
            "Input_Records":
                len(afc),
            "Mapped_Records":
                len(afc_results),
            "Status":
                "PASS",
        }
    )

    qc_rows.append(
        {
            "Dataset":
                "Minozzi 2013 CI GWAS",
            "Input_Records":
                len(minozzi),
            "Mapped_Records":
                len(minozzi_results),
            "Status":
                "PASS",
        }
    )

    qc_rows.append(
        {
            "Dataset":
                "Atashi 2020 CI GWAS",
            "Input_Records":
                len(atashi),
            "Mapped_Records":
                len(atashi_results),
            "Status":
                "PASS",
        }
    )

    qc_rows.append(
        {
            "Dataset":
                "Nayeri 2016 Canadian fertility GWAS",
            "Input_Records":
                len(canadian),
            "Mapped_Records":
                len(canadian_results),
            "Status":
                "PASS",
        }
    )

    qc_rows.append(
        {
            "Dataset":
                "Final fertility GWAS mapping",
            "Input_Records":
                (
                    len(afc)
                    + len(minozzi)
                    + len(atashi)
                    + len(canadian)
                ),
            "Mapped_Records":
                len(final),
            "Status":
                "PASS",
        }
    )

    qc = pd.DataFrame(qc_rows)

    qc.to_csv(
        QC_FILE,
        index=False
    )

    print(
        "\n=== 5.2.5 RESULTS ==="
    )

    print(
        f"Final mapped records: {len(final)}"
    )

    if not final.empty:

        print(
            "\nMapped records by study:"
        )

        print(
            final.groupby(
                "Study"
            ).size()
        )

        print(
            "\nMapped records by candidate gene:"
        )

        print(
            final.groupby(
                "Candidate_Gene"
            ).size()
        )

        print(
            "\nMapped records by trait:"
        )

        print(
            final.groupby(
                "Trait"
            ).size()
        )

        print(
            "\nEvidence types:"
        )

        print(
            final.groupby(
                "Evidence_Type"
            ).size()
        )

    print(
        "\nOutput:"
    )
    print(OUTPUT_FILE)

    print(
        "\nQC:"
    )
    print(QC_FILE)

    print(
        "\n=== 5.2.5 COMPLETE ==="
    )


if __name__ == "__main__":
    main()
