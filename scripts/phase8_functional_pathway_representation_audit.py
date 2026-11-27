#!/usr/bin/env python3

from pathlib import Path
import pandas as pd


BASE = Path(
    "."
)

INPUT_DIR = BASE / "12_candidate_gene_characterization/functional_convergence"
OUTPUT_DIR = BASE / "12_candidate_gene_characterization/phase8_functional_pathway_domain"

OUTPUT_DIR.mkdir(parents=True, exist_ok=True)

EXPECTED_GENES = [
    "GDF9",
    "BMP15",
    "FSHR",
    "LHCGR",
    "AMH",
    "ESR1",
    "IGF1",
]


def load_shared(filename, gene_column="Candidate_Genes"):
    path = INPUT_DIR / filename

    if not path.exists():
        raise FileNotFoundError(f"Missing required input: {path}")

    df = pd.read_csv(path)

    if gene_column not in df.columns:
        raise ValueError(
            f"{filename}: missing required column '{gene_column}'"
        )

    return df


def extract_gene_participation(df):
    counts = {gene: 0 for gene in EXPECTED_GENES}

    for value in df["Candidate_Genes"].dropna():
        genes = [x.strip() for x in str(value).split(";")]

        for gene in genes:
            if gene in counts:
                counts[gene] += 1

    return counts


def main():

    go = load_shared("go_shared_terms.csv")
    kegg = load_shared("kegg_shared_pathways.csv")
    reactome = load_shared("reactome_shared_pathways.csv")

    datasets = {
        "GO": go,
        "KEGG": kegg,
        "Reactome": reactome,
    }

    rows = []

    for gene in EXPECTED_GENES:

        go_count = extract_gene_participation(go).get(gene, 0)
        kegg_count = extract_gene_participation(kegg).get(gene, 0)
        reactome_count = extract_gene_participation(reactome).get(gene, 0)

        rows.append(
            {
                "Candidate_Gene": gene,
                "GO_Shared_Term_Participation": go_count,
                "KEGG_Shared_Pathway_Participation": kegg_count,
                "Reactome_Shared_Pathway_Participation": reactome_count,
                "Total_Shared_Functional_Records": (
                    go_count + kegg_count + reactome_count
                ),
                "Databases_With_Shared_Representation": sum(
                    x > 0 for x in [go_count, kegg_count, reactome_count]
                ),
            }
        )

    summary = pd.DataFrame(rows)

    # Overall convergence audit
    qc_rows = [
        {
            "QC_Check": "Expected candidate genes",
            "Expected": 7,
            "Observed": len(summary),
            "Status": "PASS" if len(summary) == 7 else "FAIL",
        },
        {
            "QC_Check": "GO shared records",
            "Expected": 22,
            "Observed": len(go),
            "Status": "PASS" if len(go) == 22 else "FAIL",
        },
        {
            "QC_Check": "KEGG shared records",
            "Expected": 10,
            "Observed": len(kegg),
            "Status": "PASS" if len(kegg) == 10 else "FAIL",
        },
        {
            "QC_Check": "Reactome shared records",
            "Expected": 11,
            "Observed": len(reactome),
            "Status": "PASS" if len(reactome) == 11 else "FAIL",
        },
    ]

    # Confirm all expected genes occur in the candidate-level summary.
    represented = set(summary["Candidate_Gene"])
    missing_genes = sorted(set(EXPECTED_GENES) - represented)

    qc_rows.append(
        {
            "QC_Check": "No missing candidate genes",
            "Expected": 0,
            "Observed": len(missing_genes),
            "Status": "PASS" if not missing_genes else "FAIL",
        }
    )

    qc = pd.DataFrame(qc_rows)

    summary_path = OUTPUT_DIR / (
        "phase8_functional_pathway_convergence_summary.csv"
    )

    qc_path = OUTPUT_DIR / (
        "phase8_functional_pathway_convergence_qc.csv"
    )

    summary.to_csv(summary_path, index=False)
    qc.to_csv(qc_path, index=False)

    print("\n=== PHASE 8 FUNCTIONAL/PATHWAY REPRESENTATION AUDIT ===\n")

    print("Candidate-level convergence summary:")
    print(summary.to_string(index=False))

    print("\nQC:")
    print(qc.to_string(index=False))

    print("\nInterpretation boundaries:")
    print("- Shared-term/pathway participation is descriptive.")
    print("- GO, KEGG and Reactome are not treated as independent biological domains.")
    print("- Raw shared-record counts are not converted into prioritisation scores.")
    print("- Cross-database convergence is not interpreted as statistical enrichment.")
    print("- GDF9 Reactome absence remains a database-coverage limitation.")

    print("\nSaved:")
    print(summary_path)
    print(qc_path)

    overall = "PASS" if (qc["Status"] == "PASS").all() else "FAIL"

    print(f"\nOverall QC: {overall}")


if __name__ == "__main__":
    main()
