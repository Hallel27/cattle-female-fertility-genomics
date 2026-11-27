import csv
import re
import xml.etree.ElementTree as ET
from pathlib import Path


BASE_DIR = Path(
    "."
)

IDENTITY_FILE = (
    BASE_DIR / "01_gene_identity"
    / "verified_candidate_gene_identity.csv"
)

ANNOTATION_FILE = (
    BASE_DIR / "02_gene_annotations" / "candidate_gene_annotations.csv"
)

RAW_XML_DIR = BASE_DIR / "01_gene_identity" / "raw"

OUTPUT_DIR = BASE_DIR / "03_coordinates"
OUTPUT_DIR.mkdir(parents=True, exist_ok=True)

OUTPUT_FILE = OUTPUT_DIR / "candidate_gene_coordinate_validation.csv"


def get_text(element, tag):
    child = element.find(tag)
    if child is not None and child.text:
        return child.text.strip()
    return None


def get_attr_value(element):
    """
    Extract the value from an NCBI XML attribute such as:

    <Na-strand value="minus"/>

    or

    <Gene-commentary_type value="genomic"/>
    """
    if element is None:
        return None
    return element.attrib.get("value")


def find_genomic_commentary(root):
    """
    Find the direct genomic Gene-commentary corresponding to:

    Reference ARS-UCD2.0 Primary Assembly
    """

    for locus in root.findall(".//Entrezgene_locus"):

        for commentary in locus.findall("Gene-commentary"):

            heading = get_text(
                commentary,
                "Gene-commentary_heading"
            )

            commentary_type = commentary.find(
                "Gene-commentary_type"
            )

            type_value = get_attr_value(commentary_type)

            if (
                heading == "Reference ARS-UCD2.0 Primary Assembly"
                and type_value == "genomic"
            ):
                return commentary

    raise ValueError(
        "Could not find the Reference ARS-UCD2.0 Primary Assembly "
        "genomic commentary."
    )


def extract_ncbi_coordinates(xml_file):
    tree = ET.parse(xml_file)
    root = tree.getroot()

    commentary = find_genomic_commentary(root)

    accession = get_text(
        commentary,
        "Gene-commentary_accession"
    )

    accession_version = get_text(
        commentary,
        "Gene-commentary_version"
    )

    label = get_text(
        commentary,
        "Gene-commentary_label"
    )

    if label is None:
        raise ValueError(
            "Chromosome label was not found."
        )

    chromosome_match = re.search(
        r"Chromosome\s+([0-9]+|X|Y|MT)\b",
        label
    )

    if chromosome_match:
        chromosome = chromosome_match.group(1)
    else:
        chromosome = None

    seqs = commentary.find("Gene-commentary_seqs")

    if seqs is None:
        raise ValueError(
            "Gene-commentary_seqs was not found."
        )

    interval = seqs.find(
        "./Seq-loc/Seq-loc_int/Seq-interval"
    )

    if interval is None:
        raise ValueError(
            "Seq-interval was not found."
        )

    from_value = get_text(
        interval,
        "Seq-interval_from"
    )

    to_value = get_text(
        interval,
        "Seq-interval_to"
    )

    strand_element = interval.find(
        "Seq-interval_strand/Na-strand"
    )

    strand_value = get_attr_value(strand_element)

    if from_value is None or to_value is None:
        raise ValueError(
            "NCBI genomic coordinates were not found."
        )

    # NCBI Seq-interval coordinates in this XML representation
    # are zero-based and inclusive.
    #
    # Convert to one-based inclusive coordinates:
    # one_based = zero_based + 1

    ncbi_start = int(from_value) + 1
    ncbi_end = int(to_value) + 1

    if strand_value == "plus":
        ncbi_strand = "+"
    elif strand_value == "minus":
        ncbi_strand = "-"
    else:
        ncbi_strand = strand_value

    return {
        "NCBI_Chromosome": chromosome,
        "NCBI_Chromosome_Accession": (
            f"{accession}.{accession_version}"
            if accession_version
            else accession
        ),
        "NCBI_Start": ncbi_start,
        "NCBI_End": ncbi_end,
        "NCBI_Strand": ncbi_strand,
    }


def main():

    # Read the existing Ensembl annotation table.
    with open(
        ANNOTATION_FILE,
        "r",
        newline="",
        encoding="utf-8"
    ) as handle:

        reader = csv.DictReader(handle)
        annotations = list(reader)

    with open(
        IDENTITY_FILE,
        "r",
        newline="",
        encoding="utf-8"
    ) as handle:

        reader = csv.DictReader(handle)
        identity_records = list(reader)

    identity_by_gene = {
        row["Candidate_Gene"]: row
        for row in identity_records
    }

    results = []

    for row in annotations:

        gene = row["Candidate_Gene"]

        if gene not in identity_by_gene:
           raise ValueError(
               f"{gene} was not found in the verified gene identity table."
           )
 
        ncbi_gene_id = identity_by_gene[gene]["NCBI_Gene_ID"]

        xml_file = (
    RAW_XML_DIR
    / f"{gene}_NCBI_Gene_{ncbi_gene_id}.xml"
    )

        if not xml_file.exists():
            raise FileNotFoundError(
                f"Missing NCBI XML file: {xml_file}"
            )

        ncbi = extract_ncbi_coordinates(xml_file)

        ens_start = int(row["Start"])
        ens_end = int(row["End"])

        ncbi_start = ncbi["NCBI_Start"]
        ncbi_end = ncbi["NCBI_End"]

        overlap_start = max(
            ens_start,
            ncbi_start
        )

        overlap_end = min(
            ens_end,
            ncbi_end
        )

        if overlap_start <= overlap_end:
            overlap_bp = (
                overlap_end - overlap_start + 1
            )
        else:
            overlap_bp = 0

        ensembl_length = ens_end - ens_start + 1
        ncbi_length = ncbi_end - ncbi_start + 1

        if ensembl_length > 0:
            overlap_fraction = (
                overlap_bp / ensembl_length
            )
        else:
            overlap_fraction = 0

        if (
            row["Chromosome"] == ncbi["NCBI_Chromosome"]
        ):
            chromosome_match = "Yes"
        else:
            chromosome_match = "No"

        if (
            row["Strand"] == ncbi["NCBI_Strand"]
        ):
            strand_match = "Yes"
        else:
            strand_match = "No"

        if (
            ens_start == ncbi_start
            and ens_end == ncbi_end
        ):
            coordinate_status = "Exact boundary match"
        else:
            coordinate_status = "Boundary difference"

        results.append({
            "Candidate_Gene": gene,

            "Ensembl_Gene_ID": row[
                "Ensembl_Gene_ID"
            ],

            "Ensembl_Chromosome": row[
                "Chromosome"
            ],

            "Ensembl_Start": ens_start,

            "Ensembl_End": ens_end,

            "Ensembl_Strand": row[
                "Strand"
            ],

            "Ensembl_Release": row[
                "Ensembl_Release"
            ],

            "NCBI_Chromosome": ncbi[
                "NCBI_Chromosome"
            ],

            "NCBI_Chromosome_Accession": ncbi[
                "NCBI_Chromosome_Accession"
            ],

            "NCBI_Start": ncbi_start,

            "NCBI_End": ncbi_end,

            "NCBI_Strand": ncbi[
                "NCBI_Strand"
            ],

            "Start_Difference_NCBI_minus_Ensembl": (
                ncbi_start - ens_start
            ),

            "End_Difference_NCBI_minus_Ensembl": (
                ncbi_end - ens_end
            ),

            "Ensembl_Length_bp": ensembl_length,

            "NCBI_Length_bp": ncbi_length,

            "Overlap_bp": overlap_bp,

            "Overlap_Fraction_of_Ensembl": round(
                overlap_fraction,
                6
            ),

            "Chromosome_Match": chromosome_match,

            "Strand_Match": strand_match,

            "Coordinate_Status": coordinate_status,
        })

    fieldnames = list(results[0].keys())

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

    print(f"Genes validated: {len(results)}")
    print(f"Output written to: {OUTPUT_FILE}")


if __name__ == "__main__":
    main()
