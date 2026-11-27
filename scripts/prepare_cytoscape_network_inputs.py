#!/usr/bin/env python3

"""
Phase 7.11 — Prepare Cytoscape Network Inputs

Purpose:
Prepare validated node and edge attribute tables for Cytoscape
visualisation using completed Phase 7.5–7.10 outputs.

No network analysis is recalculated here.

Primary network:
STRING v12.0, Bos taurus, physical network, combined_score >=400.

Network:
7 candidate genes
228 external first-order interactors
235 total nodes
241 total edges
"""

from pathlib import Path
import pandas as pd


# ============================================================
# Fixed study parameters
# ============================================================

PRIMARY_SCORE_THRESHOLD = 400

CANDIDATE_GENES = [
    "GDF9",
    "BMP15",
    "FSHR",
    "LHCGR",
    "AMH",
    "ESR1",
    "IGF1",
]


# ============================================================
# Paths
# ============================================================

BASE = Path("13_network_analysis")

TOPOLOGY_FILE = (
    BASE / "topology" /
    "network_topology_node_metrics_score400.csv"
)

COMMUNITY_FILE = (
    BASE / "community_analysis" /
    "component2_louvain_community_assignments_score400.csv"
)

CANDIDATE_EDGE_FILE = (
    BASE / "evidence_classification" /
    "candidate_only_evidence_classification_score400.csv"
)

FIRST_ORDER_EDGE_FILE = (
    BASE / "evidence_classification" /
    "first_order_evidence_classification_score400.csv"
)

OUTPUT_DIR = BASE / "cytoscape_visualisation"
OUTPUT_DIR.mkdir(parents=True, exist_ok=True)


# ============================================================
# Helper validation
# ============================================================

def require_columns(df, required, label):
    missing = [c for c in required if c not in df.columns]
    if missing:
        raise ValueError(
            f"{label} is missing required columns: {missing}"
        )


def require_file(path):
    if not path.exists():
        raise FileNotFoundError(f"Missing input file: {path}")


# ============================================================
# Validate input files
# ============================================================

for path in [
    TOPOLOGY_FILE,
    COMMUNITY_FILE,
    CANDIDATE_EDGE_FILE,
    FIRST_ORDER_EDGE_FILE,
]:
    require_file(path)


# ============================================================
# Read inputs
# ============================================================

topology = pd.read_csv(TOPOLOGY_FILE)
community = pd.read_csv(COMMUNITY_FILE)
candidate_edges = pd.read_csv(CANDIDATE_EDGE_FILE)
first_order_edges = pd.read_csv(FIRST_ORDER_EDGE_FILE)


# ============================================================
# Validate schemas
# ============================================================

require_columns(
    topology,
    [
        "STRING_ID",
        "Node_Type",
        "Candidate_Gene",
        "Degree",
        "Betweenness",
        "Component_ID",
        "Component_Size",
    ],
    "Topology input",
)

require_columns(
    community,
    [
        "STRING_ID",
        "Community_ID",
        "Node_Type",
        "Candidate_Gene",
        "Degree",
        "Betweenness",
    ],
    "Community input",
)

require_columns(
    candidate_edges,
    [
        "Gene_1",
        "Gene_2",
        "protein1",
        "protein2",
        "experimental",
        "database",
        "textmining",
        "combined_score",
        "Network_Type",
        "Evidence_Channel_Count",
        "Evidence_Pattern",
        "Score_Band",
    ],
    "Candidate edge input",
)

require_columns(
    first_order_edges,
    [
        "Candidate_Gene",
        "Candidate_STRING_ID",
        "Interactor_STRING_ID",
        "experimental",
        "database",
        "textmining",
        "combined_score",
        "Network_Type",
        "Evidence_Channel_Count",
        "Evidence_Pattern",
        "Score_Band",
    ],
    "First-order edge input",
)


# ============================================================
# Validate network sizes
# ============================================================

if len(topology) != 235:
    raise ValueError(
        f"Expected 235 topology nodes, observed {len(topology)}."
    )

if len(candidate_edges) != 4:
    raise ValueError(
        f"Expected 4 candidate-only edges, observed {len(candidate_edges)}."
    )

if len(first_order_edges) != 237:
    raise ValueError(
        f"Expected 237 first-order edges, observed {len(first_order_edges)}."
    )


# ============================================================
# Validate candidate representation
# ============================================================

observed_candidates = sorted(
    set(topology.loc[
        topology["Node_Type"] == "Candidate",
        "Candidate_Gene"
    ].dropna())
)

if set(observed_candidates) != set(CANDIDATE_GENES):
    raise ValueError(
        "Topology candidate set does not match the fixed seven candidates."
    )


# ============================================================
# Build node table
# ============================================================

nodes = topology.copy()

nodes["Community_ID"] = pd.NA
nodes["Community_Status"] = "Outside Component 2 community analysis"

community_lookup = community[
    ["STRING_ID", "Community_ID"]
].drop_duplicates("STRING_ID")

nodes = nodes.drop(columns=["Community_ID"]).merge(
    community_lookup,
    on="STRING_ID",
    how="left",
)

nodes["Community_Status"] = nodes["Community_ID"].apply(
    lambda x:
        "Component 2 community assignment"
        if pd.notna(x)
        else "Outside Component 2 community analysis"
)

nodes["Candidate_Status"] = nodes["Node_Type"].map({
    "Candidate": "Candidate gene",
    "External": "External first-order interactor",
})


# ============================================================
# Build edge table
# ============================================================

candidate_edge_output = pd.DataFrame({
    "Source": candidate_edges["protein1"],
    "Target": candidate_edges["protein2"],
    "Source_Gene": candidate_edges["Gene_1"],
    "Target_Gene": candidate_edges["Gene_2"],
    "Network_Type": candidate_edges["Network_Type"],
    "experimental": candidate_edges["experimental"],
    "database": candidate_edges["database"],
    "textmining": candidate_edges["textmining"],
    "combined_score": candidate_edges["combined_score"],
    "Evidence_Channel_Count": candidate_edges[
        "Evidence_Channel_Count"
    ],
    "Evidence_Pattern": candidate_edges[
        "Evidence_Pattern"
    ],
    "Score_Band": candidate_edges["Score_Band"],
})

first_order_edge_output = pd.DataFrame({
    "Source": first_order_edges["Candidate_STRING_ID"],
    "Target": first_order_edges["Interactor_STRING_ID"],
    "Source_Gene": first_order_edges["Candidate_Gene"],
    "Target_Gene": pd.NA,
    "Network_Type": first_order_edges["Network_Type"],
    "experimental": first_order_edges["experimental"],
    "database": first_order_edges["database"],
    "textmining": first_order_edges["textmining"],
    "combined_score": first_order_edges["combined_score"],
    "Evidence_Channel_Count": first_order_edges[
        "Evidence_Channel_Count"
    ],
    "Evidence_Pattern": first_order_edges[
        "Evidence_Pattern"
    ],
    "Score_Band": first_order_edges["Score_Band"],
})

edges = pd.concat(
    [
        candidate_edge_output,
        first_order_edge_output,
    ],
    ignore_index=True,
)


# ============================================================
# Edge validation
# ============================================================

if len(edges) != 241:
    raise ValueError(
        f"Expected 241 edges, observed {len(edges)}."
    )

if (edges["combined_score"] < PRIMARY_SCORE_THRESHOLD).any():
    raise ValueError(
        "At least one Cytoscape edge is below the primary threshold."
    )

if edges[["Source", "Target"]].duplicated().any():
    raise ValueError(
        "Duplicate directed Source/Target edge records detected."
    )

if (edges["Source"] == edges["Target"]).any():
    raise ValueError(
        "Self-interaction detected in Cytoscape edge table."
    )

network_nodes = set(nodes["STRING_ID"])

if not set(edges["Source"]).issubset(network_nodes):
    raise ValueError(
        "Some edge Source nodes are absent from the node table."
    )

if not set(edges["Target"]).issubset(network_nodes):
    raise ValueError(
        "Some edge Target nodes are absent from the node table."
    )


# ============================================================
# Node validation
# ============================================================

if nodes["STRING_ID"].duplicated().any():
    raise ValueError(
        "Duplicate STRING_ID values detected in node table."
    )

if nodes["Candidate_Status"].isna().any():
    raise ValueError(
        "Candidate status missing for one or more nodes."
    )

if len(nodes[nodes["Node_Type"] == "Candidate"]) != 7:
    raise ValueError(
        "Expected 7 candidate nodes."
    )

if len(nodes[nodes["Node_Type"] == "External"]) != 228:
    raise ValueError(
        "Expected 228 external nodes."
    )


# ============================================================
# Save Cytoscape inputs
# ============================================================

node_columns = [
    "STRING_ID",
    "Node_Type",
    "Candidate_Gene",
    "Candidate_Status",
    "Degree",
    "Betweenness",
    "Component_ID",
    "Component_Size",
    "Community_ID",
    "Community_Status",
]

edge_columns = [
    "Source",
    "Target",
    "Source_Gene",
    "Target_Gene",
    "Network_Type",
    "experimental",
    "database",
    "textmining",
    "combined_score",
    "Evidence_Channel_Count",
    "Evidence_Pattern",
    "Score_Band",
]

nodes[node_columns].to_csv(
    OUTPUT_DIR / "cytoscape_network_nodes_score400.csv",
    index=False,
)

edges[edge_columns].to_csv(
    OUTPUT_DIR / "cytoscape_network_edges_score400.csv",
    index=False,
)


# ============================================================
# QC
# ============================================================

qc = pd.DataFrame([
    {
        "Check": "Total network nodes",
        "Observed": len(nodes),
        "Expected": 235,
        "Status": "PASS" if len(nodes) == 235 else "FAIL",
    },
    {
        "Check": "Candidate nodes",
        "Observed": len(nodes[nodes["Node_Type"] == "Candidate"]),
        "Expected": 7,
        "Status": "PASS"
        if len(nodes[nodes["Node_Type"] == "Candidate"]) == 7
        else "FAIL",
    },
    {
        "Check": "External nodes",
        "Observed": len(nodes[nodes["Node_Type"] == "External"]),
        "Expected": 228,
        "Status": "PASS"
        if len(nodes[nodes["Node_Type"] == "External"]) == 228
        else "FAIL",
    },
    {
        "Check": "Total network edges",
        "Observed": len(edges),
        "Expected": 241,
        "Status": "PASS" if len(edges) == 241 else "FAIL",
    },
    {
        "Check": "Candidate-candidate edges",
        "Observed": len(candidate_edge_output),
        "Expected": 4,
        "Status": "PASS"
        if len(candidate_edge_output) == 4
        else "FAIL",
    },
    {
        "Check": "First-order edges",
        "Observed": len(first_order_edge_output),
        "Expected": 237,
        "Status": "PASS"
        if len(first_order_edge_output) == 237
        else "FAIL",
    },
    {
        "Check": "Edges >=400",
        "Observed": int(
            (edges["combined_score"] >= PRIMARY_SCORE_THRESHOLD).sum()
        ),
        "Expected": 241,
        "Status": "PASS"
        if (
            edges["combined_score"] >= PRIMARY_SCORE_THRESHOLD
        ).all()
        else "FAIL",
    },
    {
        "Check": "Duplicate node IDs",
        "Observed": int(nodes["STRING_ID"].duplicated().sum()),
        "Expected": 0,
        "Status": "PASS"
        if not nodes["STRING_ID"].duplicated().any()
        else "FAIL",
    },
    {
        "Check": "Duplicate Source/Target edges",
        "Observed": int(
            edges[["Source", "Target"]].duplicated().sum()
        ),
        "Expected": 0,
        "Status": "PASS"
        if not edges[["Source", "Target"]].duplicated().any()
        else "FAIL",
    },
    {
        "Check": "Self-interactions",
        "Observed": int(
            (edges["Source"] == edges["Target"]).sum()
        ),
        "Expected": 0,
        "Status": "PASS"
        if not (edges["Source"] == edges["Target"]).any()
        else "FAIL",
    },
])

qc.to_csv(
    OUTPUT_DIR / "cytoscape_network_input_qc_score400.csv",
    index=False,
)

overall_status = "PASS" if (qc["Status"] == "PASS").all() else "FAIL"

print("\n=== PHASE 7.11 CYTOSCAPE INPUT PREPARATION ===\n")
print(f"Nodes: {len(nodes)}")
print(f"Candidate nodes: {len(nodes[nodes['Node_Type'] == 'Candidate'])}")
print(f"External nodes: {len(nodes[nodes['Node_Type'] == 'External'])}")
print(f"Edges: {len(edges)}")
print(f"Candidate-candidate edges: {len(candidate_edge_output)}")
print(f"First-order edges: {len(first_order_edge_output)}")

print("\n=== QC ===")
print(qc.to_string(index=False))

print(f"\nOVERALL STATUS: {overall_status}")

if overall_status != "PASS":
    raise SystemExit("Phase 7.11 Cytoscape input QC FAILED.")

print("\nCytoscape input preparation completed successfully.")
