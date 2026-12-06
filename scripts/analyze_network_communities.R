#!/usr/bin/env Rscript

# Phase 7.8 — Network Community Analysis
# Primary network: Bos taurus STRING v12.0 physical network
# Primary confidence threshold: combined_score >= 400
#
# Community detection is performed only on the largest connected
# component identified in Phase 7.7.
#
# Community detection:
#   Louvain algorithm
#
# The network is analysed as UNWEIGHTED.
# STRING combined_score is retained as edge metadata and is not
# interpreted as interaction strength.

suppressPackageStartupMessages({
  library(igraph)
})

# ------------------------------------------------------------------
# Paths
# ------------------------------------------------------------------

project_dir <- path.expand(Sys.getenv("CATTLE_FERTILITY_PROJECT_DIR"))
if (!nzchar(Sys.getenv("CATTLE_FERTILITY_PROJECT_DIR"))) {
  stop("CATTLE_FERTILITY_PROJECT_DIR is not set.")
}
if (!dir.exists(project_dir)) {
  stop("CATTLE_FERTILITY_PROJECT_DIR does not identify an existing directory: ", project_dir)
}
project_dir <- normalizePath(project_dir, mustWork = TRUE)
topology_node_file <- file.path(
  project_dir,
  "13_network_analysis/topology/network_topology_node_metrics_score400.csv"
)

topology_edge_file <- file.path(
  project_dir,
  "13_network_analysis/topology/network_topology_edges_score400.csv"
)

output_dir <- file.path(
  project_dir,
  "13_network_analysis/community_analysis"
)

dir.create(
  output_dir,
  recursive = TRUE,
  showWarnings = FALSE
)

# ------------------------------------------------------------------
# Fixed parameters
# ------------------------------------------------------------------

PRIMARY_SCORE_THRESHOLD <- 400
TARGET_COMPONENT_SIZE <- 226
TARGET_COMPONENT_ID <- 2

candidate_genes <- c(
  "GDF9",
  "BMP15",
  "FSHR",
  "LHCGR",
  "AMH",
  "ESR1",
  "IGF1"
)

# ------------------------------------------------------------------
# Input validation
# ------------------------------------------------------------------

if (!file.exists(topology_node_file)) {
  stop("Topology node file not found.")
}

if (!file.exists(topology_edge_file)) {
  stop("Topology edge file not found.")
}

nodes <- read.csv(
  topology_node_file,
  stringsAsFactors = FALSE,
  check.names = FALSE
)

edges <- read.csv(
  topology_edge_file,
  stringsAsFactors = FALSE,
  check.names = FALSE
)

required_node_columns <- c(
  "STRING_ID",
  "Node_Type",
  "Candidate_Gene",
  "Degree",
  "Betweenness",
  "Component_ID",
  "Component_Size"
)

required_edge_columns <- c(
  "node1",
  "node2",
  "combined_score",
  "edge_type"
)

if (!all(required_node_columns %in% names(nodes))) {
  stop("Topology node schema does not match expected columns.")
}

if (!all(required_edge_columns %in% names(edges))) {
  stop("Topology edge schema does not match expected columns.")
}

# ------------------------------------------------------------------
# Validate Phase 7.7 network
# ------------------------------------------------------------------

if (nrow(nodes) != 235) {
  stop(paste("Unexpected total node count:", nrow(nodes)))
}

if (nrow(edges) != 241) {
  stop(paste("Unexpected total edge count:", nrow(edges)))
}

if (length(unique(nodes$Candidate_Gene[
  nodes$Node_Type == "Candidate"
])) != 7) {
  stop("Not all seven candidate genes are represented.")
}

if (any(edges$combined_score < PRIMARY_SCORE_THRESHOLD)) {
  stop("Topology edge table contains an edge below score 400.")
}

# ------------------------------------------------------------------
# Identify the target component
# ------------------------------------------------------------------

component_sizes <- unique(
  nodes[, c("Component_ID", "Component_Size")]
)

target_components <- component_sizes[
  component_sizes$Component_Size == TARGET_COMPONENT_SIZE,
]

if (nrow(target_components) != 1) {
  stop(
    "Expected exactly one connected component of size 226."
  )
}

target_component_id <- target_components$Component_ID[1]

if (target_component_id != TARGET_COMPONENT_ID) {
  stop(
    paste(
      "Expected component ID",
      TARGET_COMPONENT_ID,
      "but detected",
      target_component_id
    )
  )
}

# ------------------------------------------------------------------
# Select Component 2
# ------------------------------------------------------------------

component_nodes <- nodes[
  nodes$Component_ID == target_component_id,
]

component_node_ids <- component_nodes$STRING_ID

component_edges <- edges[
  edges$node1 %in% component_node_ids &
    edges$node2 %in% component_node_ids,
]

# ------------------------------------------------------------------
# Component validation
# ------------------------------------------------------------------

if (nrow(component_nodes) != TARGET_COMPONENT_SIZE) {
  stop(
    paste(
      "Unexpected target component node count:",
      nrow(component_nodes)
    )
  )
}

if (nrow(component_edges) == 0) {
  stop("Target component contains no edges.")
}

if (any(component_edges$node1 == component_edges$node2)) {
  stop("Self-interaction detected in target component.")
}

# Check duplicate undirected edges
component_edge_keys <- paste(
  pmin(component_edges$node1, component_edges$node2),
  pmax(component_edges$node1, component_edges$node2),
  sep = "__"
)

if (any(duplicated(component_edge_keys))) {
  stop("Duplicate undirected edges detected in target component.")
}

# ------------------------------------------------------------------
# Build unweighted graph
# ------------------------------------------------------------------

community_graph <- graph_from_data_frame(
  d = component_edges[, c(
    "node1",
    "node2",
    "combined_score",
    "edge_type"
  )],
  directed = FALSE,
  vertices = component_nodes
)

# Ignore STRING combined_score for community detection.
# Every retained physical edge receives equal weight.
E(community_graph)$weight <- 1

# ------------------------------------------------------------------
# Confirm connectedness
# ------------------------------------------------------------------

if (components(community_graph)$no != 1) {
  stop("Target component is not connected.")
}

# ------------------------------------------------------------------
# Louvain community detection
# ------------------------------------------------------------------
# Fixed seed for reproducible community detection.
# The seed is a reproducibility parameter only and has no biological meaning.
set.seed(20260924)

community_result <- cluster_louvain(
  community_graph,
  weights = E(community_graph)$weight
)

membership_vector <- membership(community_result)

# ------------------------------------------------------------------
# Community assignments
# ------------------------------------------------------------------

community_assignments <- data.frame(
  STRING_ID = names(membership_vector),
  Community_ID = as.integer(membership_vector),
  stringsAsFactors = FALSE
)

community_assignments$Node_Type <- component_nodes$Node_Type[
  match(
    community_assignments$STRING_ID,
    component_nodes$STRING_ID
  )
]

community_assignments$Candidate_Gene <- component_nodes$Candidate_Gene[
  match(
    community_assignments$STRING_ID,
    component_nodes$STRING_ID
  )
]

community_assignments$Degree <- component_nodes$Degree[
  match(
    community_assignments$STRING_ID,
    component_nodes$STRING_ID
  )
]

community_assignments$Betweenness <- component_nodes$Betweenness[
  match(
    community_assignments$STRING_ID,
    component_nodes$STRING_ID
  )
]

community_assignments <- community_assignments[
  order(
    community_assignments$Community_ID,
    community_assignments$Node_Type != "Candidate",
    community_assignments$Candidate_Gene,
    community_assignments$STRING_ID
  ),
]

rownames(community_assignments) <- NULL

# ------------------------------------------------------------------
# Community summary
# ------------------------------------------------------------------

community_ids <- sort(
  unique(community_assignments$Community_ID)
)

community_summary <- data.frame(
  Community_ID = community_ids,
  stringsAsFactors = FALSE
)

community_summary$Community_Size <- sapply(
  community_ids,
  function(x) {
    sum(community_assignments$Community_ID == x)
  }
)

community_summary$Candidate_Count <- sapply(
  community_ids,
  function(x) {
    sum(
      community_assignments$Community_ID == x &
        community_assignments$Node_Type == "Candidate"
    )
  }
)

community_summary$External_Count <- (
  community_summary$Community_Size -
    community_summary$Candidate_Count
)

community_summary$Candidate_Genes <- sapply(
  community_ids,
  function(x) {
    genes <- unique(
      community_assignments$Candidate_Gene[
        community_assignments$Community_ID == x &
          community_assignments$Node_Type == "Candidate"
      ]
    )

    genes <- genes[!is.na(genes) & genes != ""]

    if (length(genes) == 0) {
      ""
    } else {
      paste(genes, collapse = ";")
    }
  }
)

# ------------------------------------------------------------------
# Modularity
# ------------------------------------------------------------------

modularity_value <- modularity(
  community_result
)

# ------------------------------------------------------------------
# Candidate community membership summary
# ------------------------------------------------------------------

candidate_community_summary <- community_assignments[
  community_assignments$Node_Type == "Candidate",
  c(
    "Candidate_Gene",
    "STRING_ID",
    "Degree",
    "Betweenness",
    "Community_ID"
  )
]

candidate_community_summary <- candidate_community_summary[
  order(candidate_community_summary$Community_ID,
        candidate_community_summary$Candidate_Gene),
]

rownames(candidate_community_summary) <- NULL

# ------------------------------------------------------------------
# QC
# ------------------------------------------------------------------

qc <- data.frame(
  Check = c(
    "Input topology nodes",
    "Input topology edges",
    "Target component size",
    "Target component edges",
    "Target component connected",
    "Candidate genes in target component",
    "Self-interactions",
    "Duplicate undirected edges",
    "Community assignments complete",
    "Community count greater than zero",
    "Modularity calculated"
  ),
  Observed = c(
    nrow(nodes),
    nrow(edges),
    nrow(component_nodes),
    nrow(component_edges),
    components(community_graph)$no,
    length(unique(
      component_nodes$Candidate_Gene[
        component_nodes$Node_Type == "Candidate"
      ]
    )),
    sum(
      component_edges$node1 == component_edges$node2
    ),
    sum(duplicated(component_edge_keys)),
    sum(is.na(
      community_assignments$Community_ID
    )),
    length(community_ids),
    !is.na(modularity_value)
  ),
  Expected = c(
    235,
    241,
    226,
    nrow(component_edges),
    1,
    4,
    0,
    0,
    0,
    ">0",
    TRUE
  ),
  stringsAsFactors = FALSE
)

qc$Status <- c(
  ifelse(qc$Observed[1] == 235, "PASS", "FAIL"),
  ifelse(qc$Observed[2] == 241, "PASS", "FAIL"),
  ifelse(qc$Observed[3] == 226, "PASS", "FAIL"),
  ifelse(qc$Observed[4] > 0, "PASS", "FAIL"),
  ifelse(qc$Observed[5] == 1, "PASS", "FAIL"),
  ifelse(qc$Observed[6] == 4, "PASS", "FAIL"),
  ifelse(qc$Observed[7] == 0, "PASS", "FAIL"),
  ifelse(qc$Observed[8] == 0, "PASS", "FAIL"),
  ifelse(qc$Observed[9] == 0, "PASS", "FAIL"),
  ifelse(qc$Observed[10] > 0, "PASS", "FAIL"),
  ifelse(qc$Observed[11], "PASS", "FAIL")
)

# ------------------------------------------------------------------
# Save outputs
# ------------------------------------------------------------------

write.csv(
  community_assignments,
  file.path(
    output_dir,
    "component2_louvain_community_assignments_score400.csv"
  ),
  row.names = FALSE
)

write.csv(
  community_summary,
  file.path(
    output_dir,
    "component2_louvain_community_summary_score400.csv"
  ),
  row.names = FALSE
)

write.csv(
  candidate_community_summary,
  file.path(
    output_dir,
    "candidate_community_membership_score400.csv"
  ),
  row.names = FALSE
)

write.csv(
  qc,
  file.path(
    output_dir,
    "community_analysis_qc_score400.csv"
  ),
  row.names = FALSE
)

write.csv(
  data.frame(
    Metric = "Louvain_modularity",
    Value = modularity_value
  ),
  file.path(
    output_dir,
    "community_modularity_score400.csv"
  ),
  row.names = FALSE
)

# ------------------------------------------------------------------
# Console summary
# ------------------------------------------------------------------

cat("\n=== PHASE 7.8 COMMUNITY ANALYSIS ===\n")
cat("Primary threshold:", PRIMARY_SCORE_THRESHOLD, "\n")
cat("Network type: physical\n")
cat("Community algorithm: Louvain\n")
cat("Network weighting: unweighted\n")
cat("Target component ID:", target_component_id, "\n")
cat("Target component nodes:", vcount(community_graph), "\n")
cat("Target component edges:", ecount(community_graph), "\n")
cat("Communities detected:", length(community_ids), "\n")
cat("Modularity:", modularity_value, "\n")

cat("\n=== COMMUNITY SUMMARY ===\n")
print(community_summary)

cat("\n=== CANDIDATE COMMUNITY MEMBERSHIP ===\n")
print(candidate_community_summary)

cat("\n=== QC ===\n")
print(qc)

if (any(qc$Status == "FAIL")) {
  stop("Community analysis QC contains FAIL status.")
}

cat("\nSTATUS: PASS\n")
cat("Community analysis completed successfully.\n")
