#!/usr/bin/env python3

"""
Phase 7.6B
Extraction of first-order physical interactors from STRING v12.0.

Primary network:
    STRING v12.0 Bos taurus physical network

Primary threshold:
    combined_score >= 400

Definition:
    A first-order interactor is a non-candidate protein directly
    connected to one of the seven predefined candidate proteins.

Candidate-candidate interactions are excluded because they were
already characterised in Phase 7.5.
"""

from pathlib import Path

import pandas as pd


# ---------------------------------------------------------------------
# Methodological parameters
# ---------------------------------------------------------------------

PRIMARY_SCORE_THRESHOLD = 400
NETWORK_TYPE = "physical"
SPECIES_TAXON_ID = "9913"

BASE = Path("13_network_analysis")
STRING = BASE / "STRING_v12"
OUTPUT_DIR = BASE / "first_order_interactors"

NETWORK_FILE = (
    STRING / "9913.protein.physical.links.detailed.v12.0.txt.gz"
)

# Seven fixed candidate proteins.
# ESR1 uses the verified STRING representation established in Phase 7.4.
CANDIDATE_MAP = {
    "AMH": "9913.ENSBTAP00000019912",
    "BMP15": "9913.ENSBTAP00000056137",
    "ESR1": "9913.ENSBTAP00000074449",
    "FSHR": "9913.ENSBTAP00000048971",
    "GDF9": "9913.ENSBTAP00000012476",
    "IGF1": "9913.ENSBTAP00000055243",
    "LHCGR": "9913.ENSBTAP00000022047",
}


def main():
    OUTPUT_DIR.mkdir(parents=True, exist_ok=True)

    candidate_ids = set(CANDIDATE_MAP.values())
    id_to_gene = {value: key for key, value in CANDIDATE_MAP.items()}

    print("=== PHASE 7.6B: FIRST-ORDER INTERACTOR EXTRACTION ===")
    print(f"Network type: {NETWORK_TYPE}")
    print(f"STRING species taxon: {SPECIES_TAXON_ID}")
    print(f"Primary combined-score threshold: >= {PRIMARY_SCORE_THRESHOLD}")
    print(f"Candidate proteins: {len(candidate_ids)}")

    # -------------------------------------------------------------
    # Load STRING physical network
    # -------------------------------------------------------------

    if not NETWORK_FILE.exists():
        raise FileNotFoundError(
            f"Required STRING network file not found: {NETWORK_FILE}"
        )

    print("\nLoading STRING physical network...")

    network = pd.read_csv(
        NETWORK_FILE,
        sep=" ",
        compression="gzip",
    )

    required_columns = {
        "protein1",
        "protein2",
        "experimental",
        "database",
        "textmining",
        "combined_score",
    }

    missing_columns = required_columns - set(network.columns)

    if missing_columns:
        raise ValueError(
            "Required STRING columns are missing: "
            + ", ".join(sorted(missing_columns))
        )

    print(f"Total STRING physical rows loaded: {len(network):,}")

    # -------------------------------------------------------------
    # Apply locked primary threshold
    # -------------------------------------------------------------

    network = network[
        network["combined_score"] >= PRIMARY_SCORE_THRESHOLD
    ].copy()

    print(
        "Rows at primary threshold "
        f"(combined_score >= {PRIMARY_SCORE_THRESHOLD}): "
        f"{len(network):,}"
    )

    # -------------------------------------------------------------
    # Identify candidate-to-external-protein edges
    # -------------------------------------------------------------

    candidate_endpoint_1 = network["protein1"].isin(candidate_ids)
    candidate_endpoint_2 = network["protein2"].isin(candidate_ids)

    # XOR ensures exactly one endpoint is a candidate.
    # Candidate-candidate edges were handled in Phase 7.5.
    first_order = network[
        candidate_endpoint_1 ^ candidate_endpoint_2
    ].copy()

    if first_order.empty:
        raise RuntimeError(
            "No first-order external interactions were found "
            f"at combined_score >= {PRIMARY_SCORE_THRESHOLD}."
        )

    rows_before_deduplication = len(first_order)

    # -------------------------------------------------------------
    # Standardise candidate and external-interactor columns
    # -------------------------------------------------------------

    first_order["Candidate_STRING_ID"] = first_order.apply(
  lambda row: (
            row["protein1"]
            if row["protein1"] in candidate_ids
            else row["protein2"]
        ),
        axis=1,
    )

    first_order["Interactor_STRING_ID"] = first_order.apply(
        lambda row: (
            row["protein2"]
            if row["protein1"] in candidate_ids
            else row["protein1"]
        ),
        axis=1,
    )

    first_order["Candidate_Gene"] = (
        first_order["Candidate_STRING_ID"].map(id_to_gene)
    )

    # -------------------------------------------------------------
    # Collapse possible A-B / B-A duplicates
    # -------------------------------------------------------------

    first_order["Edge_Key"] = first_order.apply(
        lambda row: "||".join(
            sorted(
                [
                    row["Candidate_STRING_ID"],
                    row["Interactor_STRING_ID"],
                ]
            )
        ),
        axis=1,
    )

    first_order = first_order.drop_duplicates(
        subset=["Edge_Key"]
    ).copy()

    rows_after_deduplication = len(first_order)

    # -------------------------------------------------------------
    # Quality-control checks
    # -------------------------------------------------------------

    if first_order["Candidate_Gene"].isna().any():
        raise RuntimeError(
            "QC failure: retained interaction cannot be mapped "
            "to a candidate gene."
        )

    if first_order["Interactor_STRING_ID"].isin(candidate_ids).any():
        raise RuntimeError(
            "QC failure: a candidate protein was retained as "
            "an external first-order interactor."
        )

    if first_order["combined_score"].lt(
        PRIMARY_SCORE_THRESHOLD
    ).any():
        raise RuntimeError(
            "QC failure: retained interaction is below "
            "the primary score threshold."
        )

    if first_order["Edge_Key"].duplicated().any():
        raise RuntimeError(
            "QC failure: duplicate undirected edges remain."
        )

    if (
        first_order["Candidate_STRING_ID"]
 == first_order["Interactor_STRING_ID"]
    ).any():
        raise RuntimeError(
            "QC failure: self-interaction detected."
        )

    # -------------------------------------------------------------
    # Reproducible ordering
    # -------------------------------------------------------------

    first_order = first_order.sort_values(
        [
            "Candidate_Gene",
            "combined_score",
            "Interactor_STRING_ID",
        ],
        ascending=[True, False, True],
    )

    # -------------------------------------------------------------
    # Save primary interaction table
    # -------------------------------------------------------------

    interaction_columns = [
        "Candidate_Gene",
        "Candidate_STRING_ID",
        "Interactor_STRING_ID",
        "experimental",
        "database",
        "textmining",
        "combined_score",
    ]

    interaction_output = (
        OUTPUT_DIR
        / "first_order_physical_interactions_score400.csv"
    )

    first_order[interaction_columns].to_csv(
        interaction_output,
        index=False,
    )

    # -------------------------------------------------------------
    # Candidate-level summary
    # -------------------------------------------------------------

    summary = (
        first_order.groupby("Candidate_Gene")
        .agg(
            Unique_First_Order_Interactors=(
         "Interactor_STRING_ID",
                "nunique",
            ),
            Retained_Interactions=(
                "Interactor_STRING_ID",
                "size",
            ),
        )
        .reindex(sorted(CANDIDATE_MAP))
        .fillna(0)
        .astype(int)
        .reset_index()
    )

    summary_output = (
        OUTPUT_DIR
        / "first_order_interactor_candidate_summary_score400.csv"
    )

    summary.to_csv(
        summary_output,
        index=False,
    )

    # -------------------------------------------------------------
    # QC output
    # -------------------------------------------------------------

    qc = pd.DataFrame(
        [
            {
                "Check": "STRING physical rows loaded",
                "Value": len(network),
                "Status": "PASS",
            },
            {
                "Check": "First-order rows before deduplication",
                "Value": rows_before_deduplication,
                "Status": "PASS",
            },
            {
                "Check": "First-order unique interactions",
                "Value": rows_after_deduplication,
                "Status": "PASS",
            },
            {
                "Check": "Duplicate undirected edges after deduplication",
                "Value": int(
                    first_order["Edge_Key"].duplicated().sum()
          ),
                "Status": "PASS",
            },
            {
                "Check": "Self-interactions",
                "Value": int(
                    (
                        first_order["Candidate_STRING_ID"]
                        == first_order["Interactor_STRING_ID"]
                    ).sum()
                ),
                "Status": "PASS",
            },
            {
                "Check": "Interactions below score threshold",
                "Value": int(
                    first_order["combined_score"].lt(
                        PRIMARY_SCORE_THRESHOLD
                    ).sum()
                ),
                "Status": "PASS",
            },
            {
                "Check": "candidate genes represented",
                "Value": first_order["Candidate_Gene"].nunique(),
                "Status": "PASS",
            },
        ]
    )

    qc_output = (
        OUTPUT_DIR
        / "first_order_interactors_qc_score400.csv"
    )

    qc.to_csv(qc_output, index=False)

    # -------------------------------------------------------------
    # Final terminal summary
    # ------------------------------------------------------

    print("\n=== 7.6B EXTRACTION COMPLETE ===")
    print(
        "Rows before deduplication: "
        f"{rows_before_deduplication:,}"
    )
    print(
        "Unique first-order interactions: "
        f"{rows_after_deduplication:,}"
    )
    print(
        "Candidate genes represented: "
        f"{first_order['Candidate_Gene'].nunique()}/7"
    )

    print("\nCandidate-level counts:")
    print(summary.to_string(index=False))

    print("\nOutputs:")
    print(interaction_output)
    print(summary_output)
    print(qc_output)


if __name__ == "__main__":
    main()
