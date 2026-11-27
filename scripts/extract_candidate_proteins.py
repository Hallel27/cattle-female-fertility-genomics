import csv
import gzip
from pathlib import Path


# ---------------------------------------------------------
# 1. Define project locations
# ---------------------------------------------------------

BASE_DIR = Path(
    "."
)

EXON_CDS_FILE = (
    BASE_DIR
    / "04_gene_structure"
    / "candidate_exons_cds.csv"
)

PROTEIN_FASTA = (
    BASE_DIR
    / "05_proteins"
    / "Bos_taurus.ARS-UCD2.0.pep.all.fa.gz"
)

OUTPUT_FILE = (
    BASE_DIR
    / "05_proteins"
    / "candidate_proteins.csv"
)


# ---------------------------------------------------------
# 2. Collect unique protein IDs from the existing dataset
# ---------------------------------------------------------

protein_records = {}

with open(
    EXON_CDS_FILE,
    "r",
    newline="",
    encoding="utf-8"
) as handle:

    reader = csv.DictReader(handle)

    for row in reader:

        protein_id = row["Protein_ID"]

        if not protein_id:
            continue

        key = (
            row["Candidate_Gene"],
            row["Transcript_ID"],
            protein_id
        )

        protein_records[key] = {
            "Candidate_Gene": row["Candidate_Gene"],
            "Ensembl_Gene_ID": row["Ensembl_Gene_ID"],
            "Transcript_ID": row["Transcript_ID"],
            "Transcript_Name": row["Transcript_Name"],
            "Protein_ID": protein_id,
            "Protein_Version": row["Protein_Version"],
            "Canonical": row["Canonical"],
        }


# ---------------------------------------------------------
# 3. Read the Ensembl protein FASTA
# ---------------------------------------------------------

sequences = {}

current_id = None
current_sequence = []

with gzip.open(
    PROTEIN_FASTA,
    "rt",
    encoding="utf-8"
) as handle:

    for line in handle:

        line = line.rstrip("\n")

        if line.startswith(">"):

            # Save the previous sequence
            if current_id is not None:
                sequences[current_id] = "".join(
                    current_sequence
                )

            header = line[1:]

            # The first field is the versioned protein ID
            versioned_id = header.split()[0]

            # Remove the version suffix
            current_id = versioned_id.split(".")[0]

            current_sequence = []

        else:

            current_sequence.append(line.strip())


# Save the final sequence
if current_id is not None:
    sequences[current_id] = "".join(
        current_sequence
    )


# ---------------------------------------------------------
# 4. Match candidate proteins to FASTA sequences
# ---------------------------------------------------------

results = []

missing_proteins = []

for record in protein_records.values():

    protein_id = record["Protein_ID"]

    if protein_id not in sequences:

        missing_proteins.append(
            protein_id
        )

        continue

    sequence = sequences[protein_id]

    results.append({

        "Candidate_Gene": record[
            "Candidate_Gene"
        ],

        "Ensembl_Gene_ID": record[
            "Ensembl_Gene_ID"
        ],

        "Transcript_ID": record[
            "Transcript_ID"
        ],

        "Transcript_Name": record[
            "Transcript_Name"
        ],

        "Protein_ID": protein_id,

        "Protein_Version": record[
            "Protein_Version"
        ],

        "Canonical": record[
            "Canonical"
        ],

        "Protein_Length_aa": len(sequence),

        "Protein_Sequence": sequence,

        "Reference_Genome": "ARS-UCD2.0",

        "Ensembl_Release": "116",

        "Protein_Source": (
            "Ensembl Release 116 "
            "Bos taurus protein FASTA"
        )
    })


# ---------------------------------------------------------
# 5. Quality control
# ---------------------------------------------------------

if missing_proteins:

    raise ValueError(
        "Protein IDs missing from FASTA: "
        + ", ".join(sorted(missing_proteins))
    )


if len(results) != len(protein_records):

    raise ValueError(
        "Not all candidate protein records "
        "were successfully extracted."
    )


# ---------------------------------------------------------
# 6. Save protein dataset
# ---------------------------------------------------------

fieldnames = list(
    results[0].keys()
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
    writer.writerows(results)


# ---------------------------------------------------------
# 7. Report results
# ---------------------------------------------------------

print(
    f"Unique candidate protein records: "
    f"{len(protein_records)}"
)

print(
    f"Protein sequences extracted: "
    f"{len(results)}"
)

print(
    f"Output written to: {OUTPUT_FILE}"
)
