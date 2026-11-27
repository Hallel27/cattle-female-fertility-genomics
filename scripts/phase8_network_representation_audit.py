#!/usr/bin/env python3

from pathlib import Path
import pandas as pd


# ============================================================
# Phase 8.9.7.9 — Network Evidence Representation Audit
# ============================================================

BASE = Path(
    "."
)

TOPOLOGY = (
    BASE
    / "13_network_analysis"
    / "topology"
    / "network_topology_node_metrics_score400.csv"
)

COMPONENTS = (
    BASE
    / "13_network_analysis"
    / "topology"
    / "network_component_summary_score400.csv"
)

TOPOLOGY_QC = (
    BASE
    / "13_network_analysis"
    / "topology"
    / "network_topology_qc_score400.csv"
)

CANDIDATE_EDGES = (
    BASE
    / "13_network_analysis"
    / "evidence_classification"
    / "candidate_only_evidence_classification_score400.csv"
)

FIRST_ORDER_EDGES = (
    BASE
    / "13_network_analysis"
    / "evidence_classification"
    / "first_order_evidence_classification_score400.csv"
)

FIRST_ORDER_SUMMARY = (
    BASE
    / "13_network_analysis"
    / "first_order_interactors"
    / "first_order_interactor_candidate_summary_score400.csv"
)

OUTDIR = (
    BASE
    / "12_candidate_gene_characterization"
    / "phase8_network_domain"
)

OUTDIR.mkdir(parents=True, exist_ok=True)

SUMMARY_OUT = OUTDIR / "phase8_network_representation_summary.csv"
VARIABLE_OUT = OUTDIR / "phase8_network_representation_variable_audit.csv"
QC_OUT = OUTDIR / "phase8_network_representation_qc.csv"


EXPECTED_GENES = [
    "GDF9",
    "BMP15",
    "FSHR",
    "LHCGR",
    "AMH",
    "ESR1",
    "IGF1",
]


# ------------------------------------------------------------
# Read authoritative Phase 7 outputs
# ------------------------------------------------------------

required_files = [
    TOPOLOGY,
    COMPONENTS,
    TOPOLOGY_QC,
    CANDIDATE_EDGES,
    FIRST_ORDER_EDGES,
    FIRST_ORDER_SUMMARY,
]

for path in required_files:
    if not path.exists():
        raise FileNotFoundError(f"Required Phase 7 output not found: {path}")

topology = pd.read_csv(TOPOLOGY)
components = pd.read_csv(COMPONENTS)
topology_qc = pd.read_csv(TOPOLOGY_QC)
candidate_edges = pd.read_csv(CANDIDATE_EDGES)
first_order_edges = pd.read_csv(FIRST_ORDER_EDGES)
first_order_summary = pd.read_csv(FIRST_ORDER_SUMMARY)


# ------------------------------------------------------------
# Candidate topology extraction
# ------------------------------------------------------------

candidate_topology = topology[
    topology["Node_Type"].eq("Candidate")
].copy()

candidate_topology = candidate_topology[
    [
        "Candidate_Gene",
        "Degree",
        "Betweenness",
        "Component_ID",
        "Component_Size",
    ]
].copy()


# ------------------------------------------------------------
# First-order interaction counts
# ------------------------------------------------------------

first_order_counts = first_order_summary.rename(
    columns={
        "Unique_First_Order_Interactors":
            "Unique_First_Order_Interactors",
        "Retained_Interactions":
            "Retained_Interactions",
    }
).copy()

first_order_counts = first_order_counts[
    [
        "Candidate_Gene",
        "Unique_First_Order_Interactors",
        "Retained_Interactions",
    ]
]


# ------------------------------------------------------------
# Candidate-candidate edge counts
# ------------------------------------------------------------

candidate_edge_counts = (
    pd.concat(
        [
            candidate_edges["Gene_1"],
            candidate_edges["Gene_2"],
        ],
        ignore_index=True,
    )
    .value_counts()
    .rename_axis("Candidate_Gene")
    .reset_index(name="Candidate_Candidate_Edge_Count")
)


# ------------------------------------------------------------
# First-order evidence-channel counts by candidate
#
# Evidence channels are not mutually exclusive. Therefore,
# these counts are retained as provenance/context and are not
# summed into an evidence score.
# ------------------------------------------------------------

channel_rows = []

for gene in EXPECTED_GENES:

    subset = first_order_edges[
        first_order_edges["Candidate_Gene"].eq(gene)
    ]

    channel_rows.append(
        {
            "Candidate_Gene": gene,
            "First_Order_Experimental_Edges":
                int((subset["experimental"] > 0).sum()),
            "First_Order_Database_Edges":
                int((subset["database"] > 0).sum()),
            "First_Order_Text_Mining_Edges":
                int((subset["textmining"] > 0).sum()),
            "First_Order_Any_Evidence_Edges":
                len(subset),
        }
    )

channel_counts = pd.DataFrame(channel_rows)


# ------------------------------------------------------------
# Combine candidate-level network representation
# ------------------------------------------------------------

summary = (
    candidate_topology
    .merge(
        first_order_counts,
        on="Candidate_Gene",
        how="left",
    )
    .merge(
        candidate_edge_counts,
        on="Candidate_Gene",
        how="left",
    )
    .merge(
        channel_counts,
        on="Candidate_Gene",
        how="left",
    )
)

summary["Candidate_Candidate_Edge_Count"] = (
    summary["Candidate_Candidate_Edge_Count"]
    .fillna(0)
    .astype(int)
)

summary["Unique_First_Order_Interactors"] = (
    summary["Unique_First_Order_Interactors"]
    .fillna(0)
    .astype(int)
)

summary["Retained_Interactions"] = (
    summary["Retained_Interactions"]
    .fillna(0)
    .astype(int)
)

summary = summary.sort_values(
    "Candidate_Gene"
).reset_index(drop=True)


# ------------------------------------------------------------
# Network variable representation audit
# ------------------------------------------------------------

variable_records = [

    {
        "Variable": "Degree",
        "Native_Information":
            "Number of network connections for each candidate",
        "Representation_Role":
            "Quantitative topology input",
        "Transformation_Decision":
            "Retain native value; no automatic ranking or score",
        "Rationale":
            "Measures connectivity but is strongly influenced by network topology and database connectivity",
    },

    {
        "Variable": "Betweenness",
        "Native_Information":
            "Candidate position on shortest paths through the network",
        "Representation_Role":
            "Quantitative topology/context input",
        "Transformation_Decision":
            "Retain native value; no automatic ranking or score",
        "Rationale":
            "Provides complementary topology information but may be highly skewed by network structure",
    },

    {
        "Variable": "Component_ID",
        "Native_Information":
            "Connected-component membership",
        "Representation_Role":
            "Context/stratification",
        "Transformation_Decision":
            "Retain categorically",
        "Rationale":
            "Component membership describes network context rather than biological evidence strength",
    },

    {
        "Variable": "Component_Size",
        "Native_Information":
            "Size of the candidate's connected component",
        "Representation_Role":
            "Context/stratification",
        "Transformation_Decision":
            "Retain as contextual information",
        "Rationale":
            "Provides network-context information and is not an independent evidence measurement",
    },

    {
        "Variable": "Unique_First_Order_Interactors",
        "Native_Information":
            "Number of unique retained first-order interactors",
        "Representation_Role":
            "Descriptive/contextual network measure",
        "Transformation_Decision":
            "Retain descriptively; no automatic score",
        "Rationale":
            "Raw interactor counts are affected by network density and database coverage",
    },

    {
        "Variable": "Retained_Interactions",
        "Native_Information":
            "Number of retained first-order interactions",
        "Representation_Role":
            "Descriptive/contextual network measure",
        "Transformation_Decision":
            "Retain descriptively; no automatic score",
        "Rationale":
            "Raw interaction counts do not establish fertility relevance or evidence strength",
    },

    {
        "Variable": "Candidate-candidate edges",
        "Native_Information":
            "Direct network connections among predefined candidate genes",
        "Representation_Role":
            "Network-context and provenance variable",
        "Transformation_Decision":
            "Retain with evidence-channel provenance",
        "Rationale":
            "All four observed candidate-candidate edges were text-mining only",
    },

    {
        "Variable": "Experimental evidence channel",
        "Native_Information":
            "Retained network edges with experimental support",
        "Representation_Role":
            "Evidence-provenance/context variable",
        "Transformation_Decision":
            "Retain separately; not converted directly to a score",
        "Rationale":
            "Evidence provenance is informative but channel counts are not independent measurements",
    },

    {
        "Variable": "Database evidence channel",
        "Native_Information":
            "Retained network edges with database support",
        "Representation_Role":
            "Evidence-provenance/context variable",
        "Transformation_Decision":
            "Retain separately; not converted directly to a score",
        "Rationale":
            "Database support provides provenance but is not equivalent to experimental evidence",
    },

    {
        "Variable": "Text-mining evidence channel",
        "Native_Information":
            "Retained network edges with text-mining support",
        "Representation_Role":
            "Evidence-provenance/context variable",
        "Transformation_Decision":
            "Retain separately; not converted directly to a score",
        "Rationale":
            "Text-mining support should not be treated as equivalent to direct experimental evidence",
    },

    {
        "Variable": "STRING combined score",
        "Native_Information":
            "STRING integrated confidence score for an interaction",
        "Representation_Role":
            "Interaction-level provenance/context",
        "Transformation_Decision":
            "Retain at interaction level where required; no candidate-level summed score",
        "Rationale":
            "Interaction-level confidence values should not be summed across unequal network sizes",
    },
]

variable_audit = pd.DataFrame(variable_records)


# ------------------------------------------------------------
# Structural and methodological QC
# ------------------------------------------------------------

missing_genes = sorted(
    set(EXPECTED_GENES)
    - set(candidate_topology["Candidate_Gene"])
)

unexpected_genes = sorted(
    set(candidate_topology["Candidate_Gene"])
    - set(EXPECTED_GENES)
)

duplicate_candidate_topology = (
    candidate_topology["Candidate_Gene"]
    .duplicated()
    .sum()
)

candidate_edge_count = len(candidate_edges)
first_order_edge_count = len(first_order_edges)

# All candidate-candidate edges should be text-mining only
candidate_edges_experimental = int(
    (candidate_edges["experimental"] > 0).sum()
)

candidate_edges_database = int(
    (candidate_edges["database"] > 0).sum()
)

candidate_edges_textmining = int(
    (candidate_edges["textmining"] > 0).sum()
)

qc_records = [

    {
        "QC_Check": "Candidate topology file loaded",
        "Result": "PASS",
        "Value": len(candidate_topology),
    },

    {
        "QC_Check": "Expected candidate genes represented",
        "Result":
            "PASS"
            if set(candidate_topology["Candidate_Gene"])
            == set(EXPECTED_GENES)
            else "FAIL",
        "Value":
            f"{len(set(candidate_topology['Candidate_Gene']))}/7",
    },

    {
        "QC_Check": "Missing candidate genes",
        "Result":
            "PASS" if not missing_genes else "FAIL",
        "Value":
            ";".join(missing_genes),
    },

    {
        "QC_Check": "Unexpected candidate genes",
        "Result":
            "PASS" if not unexpected_genes else "FAIL",
        "Value":
            ";".join(unexpected_genes),
    },

    {
        "QC_Check": "Duplicate candidate topology rows",
        "Result":
            "PASS"
            if duplicate_candidate_topology == 0
            else "FAIL",
        "Value":
            duplicate_candidate_topology,
    },

    {
        "QC_Check": "First-order edges",
        "Result":
            "PASS"
            if first_order_edge_count == 237
            else "FAIL",
        "Value":
            first_order_edge_count,
    },

    {
        "QC_Check": "Candidate-candidate edges",
        "Result":
            "PASS"
            if candidate_edge_count == 4
            else "FAIL",
        "Value":
            candidate_edge_count,
    },

    {
        "QC_Check": "Candidate-candidate experimental support",
        "Result":
            "PASS"
            if candidate_edges_experimental == 0
            else "CHECK",
        "Value":
            candidate_edges_experimental,
    },

    {
        "QC_Check": "Candidate-candidate database support",
        "Result":
            "PASS"
            if candidate_edges_database == 0
            else "CHECK",
        "Value":
            candidate_edges_database,
    },

    {
        "QC_Check": "Candidate-candidate text-mining support",
        "Result":
            "PASS"
            if candidate_edges_textmining == 4
            else "CHECK",
        "Value":
            candidate_edges_textmining,
    },

    {
        "QC_Check": "No network rerun",
        "Result": "PASS",
        "Value": "Representation audit only",
    },

    {
        "QC_Check": "No manual topology values entered",
        "Result": "PASS",
        "Value":
            "Values read directly from Phase 7 outputs",
    },

    {
        "QC_Check": "Raw topology counts not converted to ranking",
        "Result": "PASS",
        "Value":
            "Descriptive/contextual representation only",
    },

]


qc = pd.DataFrame(qc_records)


# ------------------------------------------------------------
# Save outputs
# ------------------------------------------------------------

summary.to_csv(SUMMARY_OUT, index=False)
variable_audit.to_csv(VARIABLE_OUT, index=False)
qc.to_csv(QC_OUT, index=False)


# ------------------------------------------------------------
# Console report
# ------------------------------------------------------------

print("\n=== PHASE 8.9.7.9 NETWORK REPRESENTATION AUDIT ===\n")

print("Authoritative Phase 7 topology input:")
print(TOPOLOGY)

print("\nCandidate-level network representation:")
print(summary.to_string(index=False))

print("\nVariable representation audit:")
print(variable_audit.to_string(index=False))

print("\nQC:")
print(qc.to_string(index=False))

overall_pass = (
    not missing_genes
    and not unexpected_genes
    and duplicate_candidate_topology == 0
    and first_order_edge_count == 237
    and candidate_edge_count == 4
    and candidate_edges_experimental == 0
    and candidate_edges_database == 0
    and candidate_edges_textmining == 4
)

print(
    f"\nOverall QC: {'PASS' if overall_pass else 'FAIL'}"
)

print("\nSaved:")
print(SUMMARY_OUT)
print(VARIABLE_OUT)
print(QC_OUT)
