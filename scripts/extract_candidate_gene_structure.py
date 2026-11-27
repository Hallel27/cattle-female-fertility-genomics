import csv
import gzip
import re
from pathlib import Path


# ---------------------------------------------------------
# 1. Define project locations
# ---------------------------------------------------------

BASE_DIR = Path(
    "."
)

GTF_FILE = (
    BASE_DIR
    / "02_gene_annotations"
    / "Bos_taurus.ARS-UCD2.0.116.gtf.gz"
)

ANNOTATION_FILE = (
    BASE_DIR
    / "02_gene_annotations"
    / "candidate_gene_annotations.csv"
)

OUTPUT_DIR = BASE_DIR / "04_gene_structure"
OUTPUT_DIR.mkdir(parents=True, exist_ok=True)

TRANSCRIPT_OUTPUT = (
    OUTPUT_DIR / "candidate_transcripts.csv"
)

EXON_CDS_OUTPUT = (
    OUTPUT_DIR / "candidate_exons_cds.csv"
)


# ---------------------------------------------------------
# 2. Read the seven candidate genes
# ---------------------------------------------------------

with open(
    ANNOTATION_FILE,
    "r",
    newline="",
    encoding="utf-8"
) as handle:

    reader = csv.DictReader(handle)

    candidate_genes = {
        row["Candidate_Gene"]: row["Ensembl_Gene_ID"]
        for row in reader
    }


# ---------------------------------------------------------
# 3. Function to parse GTF attributes
# ---------------------------------------------------------

def parse_attributes(attribute_text):

    attributes = {}

    for key, value in re.findall(
        r'(\S+)\s+"([^"]*)"',
        attribute_text
    ):
        attributes[key] = value

    return attributes


# ---------------------------------------------------------
# 4. Containers for extracted information
# ---------------------------------------------------------

transcripts = []
exons_cds = []


# ---------------------------------------------------------
# 5. Read the compressed Ensembl GTF
# ---------------------------------------------------------

with gzip.open(
    GTF_FILE,
    "rt",
    encoding="utf-8"
) as handle:

    for line in handle:

        # Skip comments and metadata lines
        if line.startswith("#"):
            continue

        fields = line.rstrip("\n").split("\t")

        if len(fields) != 9:
            continue

        chromosome = fields[0]
        source = fields[1]
        feature = fields[2]
        start = int(fields[3])
        end = int(fields[4])
        score = fields[5]
        strand = fields[6]
        frame = fields[7]
        attribute_text = fields[8]

        attributes = parse_attributes(
            attribute_text
        )

        gene_name = attributes.get(
            "gene_name"
        )

        # Keep only our seven candidate genes
        if gene_name not in candidate_genes:
            continue

        gene_id = attributes.get(
            "gene_id"
        )

        # -------------------------------------------------
        # 6. Extract transcript records
        # -------------------------------------------------

        if feature == "transcript":

            transcript_id = attributes.get(
                "transcript_id"
            )

            transcripts.append({

                "Candidate_Gene": gene_name,

                "Ensembl_Gene_ID": gene_id,

                "Gene_Version": attributes.get(
                    "gene_version"
                ),

                "Transcript_ID": transcript_id,

                "Transcript_Version": attributes.get(
                    "transcript_version"
                ),

                "Transcript_Name": attributes.get(
                    "transcript_name"
                ),

                "Transcript_Biotype": attributes.get(
                    "transcript_biotype"
                ),

                "Chromosome": chromosome,

                "Start": start,

                "End": end,

                "Strand": strand,

                "Transcript_Source": attributes.get(
                    "transcript_source"
                ),

                "Canonical": (
                    "Yes"
                    if "Ensembl_canonical" in attribute_text
                    else "No"
                ),

                "Reference_Genome": "ARS-UCD2.0",

                "Ensembl_Release": "116"
            })


        # -------------------------------------------------
        # 7. Extract exon and CDS records
        # -------------------------------------------------

        elif feature in ("exon", "CDS"):

            exons_cds.append({

                "Candidate_Gene": gene_name,

                "Ensembl_Gene_ID": gene_id,

                "Gene_Version": attributes.get(
                    "gene_version"
                ),

                "Transcript_ID": attributes.get(
                    "transcript_id"
                ),

                "Transcript_Version": attributes.get(
                    "transcript_version"
                ),

                "Transcript_Name": attributes.get(
                    "transcript_name"
                ),

                "Feature_Type": feature,

                "Chromosome": chromosome,

                "Start": start,

                "End": end,

                "Strand": strand,

                "Exon_Number": attributes.get(
                    "exon_number"
                ),

                "Exon_ID": attributes.get(
                    "exon_id"
                ),

                "Exon_Version": attributes.get(
                    "exon_version"
                ),

                "Protein_ID": attributes.get(
                    "protein_id"
                ),

                "Protein_Version": attributes.get(
                    "protein_version"
                ),

                "CDS_Phase": frame,

                "Canonical": (
                    "Yes"
                    if "Ensembl_canonical" in attribute_text
                    else "No"
                ),

                "Reference_Genome": "ARS-UCD2.0",

                "Ensembl_Release": "116"
            })


# ---------------------------------------------------------
# 8. Verify all seven genes were represented
# ---------------------------------------------------------

transcript_genes = {
    row["Candidate_Gene"]
    for row in transcripts
}

feature_genes = {
    row["Candidate_Gene"]
    for row in exons_cds
}

missing_transcript_genes = (
    set(candidate_genes) - transcript_genes
)

missing_feature_genes = (
    set(candidate_genes) - feature_genes
)

if missing_transcript_genes:
    raise ValueError(
        "Candidate genes missing transcript records: "
        + ", ".join(sorted(missing_transcript_genes))
    )

if missing_feature_genes:
    raise ValueError(
        "Candidate genes missing exon/CDS records: "
        + ", ".join(sorted(missing_feature_genes))
    )


# ---------------------------------------------------------
# 9. Save transcript dataset
# ---------------------------------------------------------

transcript_fields = list(
    transcripts[0].keys()
)

with open(
    TRANSCRIPT_OUTPUT,
    "w",
    newline="",
    encoding="utf-8"
) as handle:

    writer = csv.DictWriter(
        handle,
        fieldnames=transcript_fields
    )

    writer.writeheader()
    writer.writerows(transcripts)


# ---------------------------------------------------------
# 10. Save exon/CDS dataset
# ---------------------------------------------------------

exon_cds_fields = list(
    exons_cds[0].keys()
)

with open(
    EXON_CDS_OUTPUT,
    "w",
    newline="",
    encoding="utf-8"
) as handle:

    writer = csv.DictWriter(
        handle,
        fieldnames=exon_cds_fields
    )

    writer.writeheader()
    writer.writerows(exons_cds)


# ---------------------------------------------------------
# 11. Report results
# ---------------------------------------------------------

print(
    f"Candidate genes: {len(candidate_genes)}"
)

print(
    f"Transcript records extracted: {len(transcripts)}"
)

print(
    f"Exon/CDS records extracted: {len(exons_cds)}"
)

print(
    f"Transcript dataset written to: "
    f"{TRANSCRIPT_OUTPUT}"
)

print(
    f"Exon/CDS dataset written to: "
    f"{EXON_CDS_OUTPUT}"
)
