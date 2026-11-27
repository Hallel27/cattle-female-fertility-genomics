import pandas as pd
from pathlib import Path
import re

BASE = Path(".")

MISSENSE_FILE = (
    BASE / "12_candidate_gene_characterization"
    / "candidate_gene_missense_functional_evidence.csv"
)

PROTEIN_FILE = (
    BASE / "05_proteins"
    / "candidate_proteins.csv"
)

OUTPUT_FILE = (
    BASE / "12_candidate_gene_characterization"
    / "candidate_gene_missense_transcript_protein_reconciliation.csv"
)

QC_FILE = (
    BASE / "10_quality_control"
    / "candidate_gene_missense_transcript_protein_reconciliation_qc.csv"
)


def clean(value):
    if pd.isna(value):
        return ""
    return str(value).strip()


def parse_amino_acids(value):
    """
    Parse VEP amino acid notation such as:
        A/S
        C/W
        L/M

    Returns reference and alternate amino acids.
    """
    value = clean(value)

    if "/" not in value:
        return "", ""

    parts = value.split("/", 1)

    ref = parts[0].strip()
    alt = parts[1].strip()

    return ref, alt


def main():

    print("Loading missense evidence...")
    missense = pd.read_csv(MISSENSE_FILE, low_memory=False)

    print("Loading candidate protein dataset...")
    proteins = pd.read_csv(PROTEIN_FILE, low_memory=False)

    required_missense = [
        "Candidate_Gene",
        "Original_Variant_ID",
        "VEP_Record_ID",
        "Transcript_ID",
        "Protein_ID",
        "Protein_Position",
        "Amino_Acids",
        "Canonical",
        "Canonical_Status",
        "Consequence",
    ]

    required_protein = [
        "Candidate_Gene",
        "Ensembl_Gene_ID",
        "Transcript_ID",
        "Transcript_Name",
        "Protein_ID",
        "Protein_Version",
        "Canonical",
        "Protein_Length_aa",
        "Protein_Sequence",
        "Reference_Genome",
        "Ensembl_Release",
        "Protein_Source",
    ]

    missing_missense = [
        c for c in required_missense if c not in missense.columns
    ]

    missing_protein = [
        c for c in required_protein if c not in proteins.columns
    ]

    if missing_missense:
        raise ValueError(
            "Missing missense columns: " + ", ".join(missing_missense)
        )

    if missing_protein:
        raise ValueError(
            "Missing protein columns: " + ", ".join(missing_protein)
        )

    print(f"Missense records: {len(missense):,}")
    print(f"Protein records: {len(proteins):,}")

    # ---------------------------------------------------------
    # Restrict protein table to the seven candidate genes
    # ---------------------------------------------------------

    candidate_genes = set(missense["Candidate_Gene"].dropna().unique())

    proteins = proteins[
        proteins["Candidate_Gene"].isin(candidate_genes)
    ].copy()

    # ---------------------------------------------------------
    # Check transcript/protein uniqueness in protein dataset
    # ---------------------------------------------------------

    transcript_duplicate_counts = (
        proteins.groupby("Transcript_ID")
        .size()
        .reset_index(name="Protein_Record_Count")
    )

    transcript_duplicate_counts = transcript_duplicate_counts[
        transcript_duplicate_counts["Protein_Record_Count"] > 1
    ]

    # ---------------------------------------------------------
    # Select relevant protein fields
    # ---------------------------------------------------------

    protein_map = proteins[
        [
            "Candidate_Gene",
            "Ensembl_Gene_ID",
            "Transcript_ID",
            "Transcript_Name",
            "Protein_ID",
            "Protein_Version",
            "Canonical",
            "Protein_Length_aa",
            "Protein_Sequence",
            "Reference_Genome",
            "Ensembl_Release",
            "Protein_Source",
        ]
    ].copy()

    protein_map = protein_map.rename(
        columns={
            "Candidate_Gene": "Protein_Candidate_Gene",
            "Canonical": "Protein_Canonical",
            "Protein_Length_aa": "Protein_Length_aa_From_FASTA",
            "Protein_Sequence": "Protein_Sequence_From_FASTA",
        }
    )

    # ---------------------------------------------------------
    # Merge using transcript ID + protein ID
    # ---------------------------------------------------------

    reconciled = missense.merge(
        protein_map,
        on=["Transcript_ID", "Protein_ID"],
        how="left",
        validate="many_to_one",
    )

    # ---------------------------------------------------------
    # Basic protein presence
    # ---------------------------------------------------------

    reconciled["Protein_Record_Found"] = (
        reconciled["Protein_Sequence_From_FASTA"].notna()
        & (reconciled["Protein_Sequence_From_FASTA"].astype(str).str.len() > 0)
    )

    reconciled["Transcript_Protein_Gene_Match"] = (
        reconciled["Candidate_Gene"]
        == reconciled["Protein_Candidate_Gene"]
    )

    reconciled["Transcript_ID_Match"] = (
        reconciled["Transcript_ID"].notna()
        & reconciled["Protein_ID"].notna()
    )

    # ---------------------------------------------------------
    # Compare canonical status from VEP and protein dataset
    # ---------------------------------------------------------

    reconciled["Canonical_Status_Consistent"] = (
        reconciled["Canonical"].astype(str).str.upper()
        == reconciled["Protein_Canonical"].astype(str).str.upper()
    )

    # ---------------------------------------------------------
    # Protein position validation
    # ---------------------------------------------------------

    reconciled["Protein_Position_Numeric"] = pd.to_numeric(
        reconciled["Protein_Position"],
        errors="coerce"
    )

    reconciled["Protein_Position_Within_Sequence"] = (
        reconciled["Protein_Position_Numeric"].notna()
        & reconciled["Protein_Length_aa_From_FASTA"].notna()
        & (
            reconciled["Protein_Position_Numeric"] >= 1
        )
        & (
            reconciled["Protein_Position_Numeric"]
            <= reconciled["Protein_Length_aa_From_FASTA"]
        )
    )

    # ---------------------------------------------------------
    # Check VEP reference amino acid against FASTA sequence
    # ---------------------------------------------------------

    def sequence_reference_check(row):

        sequence = clean(row["Protein_Sequence_From_FASTA"])
        position = row["Protein_Position_Numeric"]
        amino_acids = clean(row["Amino_Acids"])

        if not sequence:
            return "No_protein_sequence"

        if pd.isna(position):
            return "No_valid_protein_position"

        if position < 1 or position > len(sequence):
            return "Position_outside_sequence"

        ref_aa, alt_aa = parse_amino_acids(amino_acids)

        if not ref_aa:
            return "Amino_acid_format_unresolved"

        sequence_aa = sequence[int(position) - 1]

        if sequence_aa == ref_aa:
            return "Reference_AA_matches_FASTA"

        return (
            "Reference_AA_mismatch:"
            + sequence_aa
            + "_vs_VEP_"
            + ref_aa
        )

    reconciled["Protein_Sequence_Reference_AA_Check"] = reconciled.apply(
        sequence_reference_check,
        axis=1
    )

    # ---------------------------------------------------------
    # Determine downstream protein-analysis suitability
    # ---------------------------------------------------------

    reconciled["Protein_Analysis_Suitability"] = "Not_suitable"

    suitable = (
        reconciled["Protein_Record_Found"]
        & reconciled["Transcript_Protein_Gene_Match"]
        & reconciled["Protein_Position_Within_Sequence"]
        & (
            reconciled["Protein_Sequence_Reference_AA_Check"]
            == "Reference_AA_matches_FASTA"
        )
    )

    reconciled.loc[
        suitable,
        "Protein_Analysis_Suitability"
    ] = "Suitable"

    # ---------------------------------------------------------
    # Define reason for exclusion/qualification
    # ---------------------------------------------------------

    def determine_status(row):

        if not row["Protein_Record_Found"]:
            return "Protein_not_found"

        if not row["Transcript_Protein_Gene_Match"]:
            return "Gene_mismatch"

        if not row["Protein_Position_Within_Sequence"]:
            return "Protein_position_invalid"

        check = row["Protein_Sequence_Reference_AA_Check"]

        if check != "Reference_AA_matches_FASTA":
            return "Reference_AA_mismatch"

        if str(row["Canonical_Status"]) == "Non_canonical":
            return "Valid_noncanonical_transcript_specific_evidence"

        return "Valid_canonical_transcript_specific_evidence"

    reconciled["Reconciliation_Status"] = reconciled.apply(
        determine_status,
        axis=1
    )

    # ---------------------------------------------------------
    # Protein sequence identity check
    # ---------------------------------------------------------

    reconciled["Protein_Sequence_Length_Check"] = (
        reconciled["Protein_Sequence_From_FASTA"].astype(str).str.len()
        == pd.to_numeric(
            reconciled["Protein_Length_aa_From_FASTA"],
            errors="coerce"
        )
    )

    # ---------------------------------------------------------
    # Order columns for scientific readability
    # ---------------------------------------------------------

    preferred_columns = [
        "Candidate_Gene",
        "Original_Variant_ID",
        "VEP_Record_ID",
        "Transcript_ID",
        "Transcript_Name",
        "Protein_ID",
        "Protein_Version",
        "Canonical",
        "Canonical_Status",
        "Protein_Canonical",
        "Canonical_Status_Consistent",
        "Protein_Length_aa_From_FASTA",
        "Protein_Position",
        "Amino_Acids",
        "Codons",
        "SIFT_Prediction",
        "SIFT_Score",
        "Consequence",
        "IMPACT",
        "Protein_Record_Found",
        "Transcript_Protein_Gene_Match",
        "Protein_Position_Within_Sequence",
        "Protein_Sequence_Reference_AA_Check",
        "Protein_Sequence_Length_Check",
        "Protein_Analysis_Suitability",
        "Reconciliation_Status",
        "Protein_Sequence_From_FASTA",
        "Ensembl_Gene_ID",
        "Reference_Genome",
        "Ensembl_Release",
        "Protein_Source",
        "Representation",
        "Multiallelic_Status",
    ]

    existing_columns = [
        c for c in preferred_columns if c in reconciled.columns
    ]

    remaining_columns = [
        c for c in reconciled.columns if c not in existing_columns
    ]

    reconciled = reconciled[
        existing_columns + remaining_columns
    ]

    # ---------------------------------------------------------
    # Save output
    # ---------------------------------------------------------

    reconciled.to_csv(
        OUTPUT_FILE,
        index=False
    )

    # ---------------------------------------------------------
    # QC
    # ---------------------------------------------------------

    qc_rows = []

    def add_qc(test, value, status):
        qc_rows.append(
            {
                "QC_Test": test,
                "Value": value,
                "Status": status,
            }
        )

    add_qc(
        "Missense input records",
        len(missense),
        "PASS" if len(missense) == 630 else "FAIL"
    )

    add_qc(
        "Unique VEP records",
        reconciled["VEP_Record_ID"].nunique(),
        "PASS"
        if reconciled["VEP_Record_ID"].nunique() == 630
        else "FAIL"
    )

    add_qc(
        "Unique original variants",
        reconciled["Original_Variant_ID"].nunique(),
        "PASS"
        if reconciled["Original_Variant_ID"].nunique() == 603
        else "FAIL"
    )

    add_qc(
        "Candidate genes",
        reconciled["Candidate_Gene"].nunique(),
        "PASS"
        if reconciled["Candidate_Gene"].nunique() == 7
        else "FAIL"
    )

    add_qc(
        "Protein records found",
        int(reconciled["Protein_Record_Found"].sum()),
        "PASS"
        if reconciled["Protein_Record_Found"].all()
        else "FAIL"
    )

    add_qc(
        "Gene/transcript/protein matches",
        int(reconciled["Transcript_Protein_Gene_Match"].sum()),
        "PASS"
        if reconciled["Transcript_Protein_Gene_Match"].all()
        else "FAIL"
    )

    add_qc(
        "Valid protein positions",
        int(reconciled["Protein_Position_Within_Sequence"].sum()),
        "PASS"
        if reconciled["Protein_Position_Within_Sequence"].all()
        else "FAIL"
    )

    add_qc(
        "Reference amino acid matches",
        int(
            (
                reconciled["Protein_Sequence_Reference_AA_Check"]
                == "Reference_AA_matches_FASTA"
            ).sum()
        ),
        "PASS"
        if (
            reconciled["Protein_Sequence_Reference_AA_Check"]
            == "Reference_AA_matches_FASTA"
        ).all()
        else "FAIL"
    )

    add_qc(
        "Protein sequence length checks",
        int(reconciled["Protein_Sequence_Length_Check"].sum()),
        "PASS"
        if reconciled["Protein_Sequence_Length_Check"].all()
        else "FAIL"
    )

    add_qc(
        "Suitable for protein analysis",
        int(
            (
                reconciled["Protein_Analysis_Suitability"]
                == "Suitable"
            ).sum()
        ),
        "INFO"
    )

    add_qc(
        "Canonical transcript records",
        int(
            (
                reconciled["Canonical_Status"]
                == "Canonical"
            ).sum()
        ),
        "INFO"
    )

    add_qc(
        "Noncanonical transcript records",
        int(
            (
                reconciled["Canonical_Status"]
                == "Non_canonical"
            ).sum()
        ),
        "INFO"
    )

    add_qc(
        "Duplicate VEP record IDs",
        int(reconciled["VEP_Record_ID"].duplicated().sum()),
        "PASS"
        if not reconciled["VEP_Record_ID"].duplicated().any()
        else "FAIL"
    )

    overall = (
        all(row["Status"] in ["PASS", "INFO"] for row in qc_rows)
    )

    qc_rows.append(
        {
            "QC_Test": "OVERALL_STATUS",
            "Value": "",
            "Status": "PASS" if overall else "FAIL",
        }
    )

    qc = pd.DataFrame(qc_rows)

    qc.to_csv(
        QC_FILE,
        index=False
    )

    # ---------------------------------------------------------
    # Console summary
    # ---------------------------------------------------------

    print()
    print("=" * 70)
    print("TRANSCRIPT → PROTEIN RECONCILIATION")
    print("=" * 70)

    print(f"Input missense records: {len(missense):,}")
    print(
        "Protein records found:",
        int(reconciled["Protein_Record_Found"].sum())
    )

    print(
        "Suitable for protein analysis:",
        int(
            (
                reconciled["Protein_Analysis_Suitability"]
                == "Suitable"
            ).sum()
        )
    )

    print()
    print("RECONCILIATION STATUS")
    print(
        reconciled["Reconciliation_Status"]
        .value_counts()
        .to_string()
    )

    print()
    print("BY GENE")
    print(
        reconciled.groupby(
            ["Candidate_Gene", "Canonical_Status"]
        )
        .size()
        .to_string()
    )

    print()
    print("PROTEINS REPRESENTED")
    print(
        reconciled[
            [
                "Candidate_Gene",
                "Transcript_ID",
                "Protein_ID",
                "Canonical_Status",
            ]
        ]
        .drop_duplicates()
        .sort_values(
            ["Candidate_Gene", "Canonical_Status"]
        )
        .to_string(index=False)
    )

    print()
    print(f"Output: {OUTPUT_FILE}")
    print(f"QC:     {QC_FILE}")
    print("=" * 70)


if __name__ == "__main__":
    main()
