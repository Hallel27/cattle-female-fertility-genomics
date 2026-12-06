#!/usr/bin/env Rscript

# Phase 7.7 — Network Topology Analysis
# Primary network: Bos taurus STRING v12.0 physical network
# Primary confidence threshold: combined_score >= 400
#
# Topology measures:
#   1. Degree
#   2. Betweenness centrality
#   3. Connected components
#
# STRING combined_score is retained as edge metadata and is NOT
# used as an interaction-strength weight for topology calculations.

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
first_order_file <- file.path(
  project_dir,
  "13_network_analysis/first_order_interactors/first_order_physical_interactions_score400.csv"
)

candidate_only_file <- file.path(
  project_dir,
  "13_network_analysis/candidate_only/candidate_only_physical_network_score400.csv"
)

output_dir <- file.path(
  project_dir,
  "13_network_analysis/topology"
)

dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

# ------------------------------------------------------------------
# Fixed study parameters
# ------------------------------------------------------------------

PRIMARY_SCORE_THRESHOLD <- 400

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
# Input checks
# ------------------------------------------------------------------

if (!file.exists(first_order_file)) {
  stop("First-order interaction file not found.")
}

if (!file.exists(candidate_only_file)) {
  stop("Candidate-only network file not found.")
}

first_order <- read.csv(
  first_order_file,
  stringsAsFactors = FALSE,
  check.names = FALSE
)

candidate_only <- read.csv(
  candidate_only_file,
  stringsAsFactors = FALSE,
  check.names = FALSE
)

required_first_order <- c(
  "Candidate_Gene",
  "Candidate_STRING_ID",
  "Interactor_STRING_ID",
  "experimental",
  "database",
  "textmining",
  "combined_score"
)

required_candidate_only <- c(
  "Gene_1",
  "Gene_2",
  "protein1",
  "protein2",
  "experimental",
  "database",
  "textmining",
  "combined_score"
)

if (!all(required_first_order %in% names(first_order))) {
  stop("First-order interaction schema does not match expected columns.")
}

if (!all(required_candidate_only %in% names(candidate_only))) {
  stop("Candidate-only network schema does not match expected columns.")
}

# ------------------------------------------------------------------
# Validate input counts and thresholds
# ------------------------------------------------------------------

if (nrow(first_order) != 237) {
  stop(paste("Unexpected first-order edge count:", nrow(first_order)))
}

if (nrow(candidate_only) != 4) {
  stop(paste("Unexpected candidate-only edge count:", nrow(candidate_only)))
}

if (length(unique(first_order$Candidate_Gene)) != 7) {
  stop("First-order network does not contain all seven candidate genes.")
}

if (any(first_order$combined_score < PRIMARY_SCORE_THRESHOLD)) {
  stop("First-order network contains an edge below the primary threshold.")
}

if (any(candidate_only$combined_score < PRIMARY_SCORE_THRESHOLD)) {
  stop("Candidate-only network contains an edge below the primary threshold.")
}

# ------------------------------------------------------------------
# Construct first-order edges
# ------------------------------------------------------------------

first_order_edges <- data.frame(
  node1 = first_order$Candidate_STRING_ID,
  node2 = first_order$Interactor_STRING_ID,
  combined_score = first_order$combined_score,
  edge_type = "candidate_interactor",
  stringsAsFactors = FALSE
)

# ------------------------------------------------------------------
# Construct candidate-only edges
# ------------------------------------------------------------------

candidate_only_edges <- data.frame(
  node1 = candidate_only$protein1,
  node2 = candidate_only$protein2,
  combined_score = candidate_only$combined_score,
  edge_type = "candidate_candidate",
  stringsAsFactors = FALSE
)

# ------------------------------------------------------------------
# Combine network edges
# ------------------------------------------------------------------

network_edges <- rbind(
  first_order_edges,
  candidate_only_edges
)

# Remove accidental self-interactions
if (any(network_edges$node1 == network_edges$node2)) {
  stop("Self-interaction detected in combined network.")
}

# Create canonical undirected edge keys
network_edges$edge_key <- paste(
  pmin(network_edges$node1, network_edges$node2),
  pmax(network_edges$node1, network_edges$node2),
  sep = "__"
)

# Check for duplicate undirected edges
duplicate_keys <- duplicated(network_edges$edge_key)

if (any(duplicate_keys)) {
  stop(
    paste(
      "Duplicate undirected edges detected:",
      sum(duplicate_keys)
    )
  )
}

network_edges$edge_key <- NULL

# ------------------------------------------------------------------
# Define candidate STRING IDs
# ------------------------------------------------------------------

candidate_string_ids <- unique(c(
  first_order$Candidate_STRING_ID,
  candidate_only$protein1,
  candidate_only$protein2
))

# Candidate gene mapping from first-order data
candidate_map <- unique(
  first_order[, c("Candidate_STRING_ID", "Candidate_Gene")]
)

# Ensure every candidate-only protein node is represented in candidate map
if (!all(candidate_only$protein1 %in% candidate_map$Candidate_STRING_ID)) {
  stop("Candidate-only protein1 contains an unmapped candidate STRING ID.")
}

if (!all(candidate_only$protein2 %in% candidate_map$Candidate_STRING_ID)) {
  stop("Candidate-only protein2 contains an unmapped candidate STRING ID.")
}

# ------------------------------------------------------------------
# Build node table
# ------------------------------------------------------------------

all_nodes <- sort(unique(c(
  network_edges$node1,
  network_edges$node2
)))

node_table <- data.frame(
  STRING_ID = all_nodes,
  stringsAsFactors = FALSE
)

node_table$Node_Type <- ifelse(
  node_table$STRING_ID %in% candidate_string_ids,
  "Candidate",
  "External"
)

node_table$Candidate_Gene <- NA_character_

candidate_index <- match(
  node_table$STRING_ID,
  candidate_map$Candidate_STRING_ID
)

node_table$Candidate_Gene <- candidate_map$Candidate_Gene[candidate_index]

# ------------------------------------------------------------------
# Build graph
# ------------------------------------------------------------------

graph <- graph_from_data_frame(
  d = network_edges[, c("node1", "node2", "combined_score", "edge_type")],
  directed = FALSE,
  vertices = node_table
)

# ------------------------------------------------------------------
# Calculate topology
# ------------------------------------------------------------------

node_table$Degree <- degree(
  graph,
  mode = "all"
)

node_table$Betweenness <- betweenness(
  graph,
  directed = FALSE,
  normalized = TRUE
)

components_result <- components(graph)

node_table$Component_ID <- components_result$membership[
  match(node_table$STRING_ID, names(components_result$membership))
]

component_sizes <- components_result$csize

node_table$Component_Size <- component_sizes[
  node_table$Component_ID
]

# ------------------------------------------------------------------
# Order output
# ------------------------------------------------------------------

node_table <- node_table[
  order(
    node_table$Node_Type != "Candidate",
    node_table$Candidate_Gene,
    -node_table$Degree,
    node_table$STRING_ID
  ),
]

rownames(node_table) <- NULL

# ------------------------------------------------------------------
# Network-level summary
# ------------------------------------------------------------------

component_summary <- data.frame(
  Component_ID = seq_along(component_sizes),
  Component_Size = as.integer(component_sizes),
  stringsAsFactors = FALSE
)

component_summary$Candidate_Node_Count <- sapply(
  component_summary$Component_ID,
  function(x) {
    sum(
      node_table$Component_ID == x &
        node_table$Node_Type == "Candidate"
    )
  }
)

component_summary$External_Node_Count <- component_summary$Component_Size -
  component_summary$Candidate_Node_Count

# ------------------------------------------------------------------
# QC
# ------------------------------------------------------------------

qc <- data.frame(
  Check = c(
    "First-order edges",
    "Candidate-only edges",
    "Combined network edges",
    "Total network nodes",
    "External nodes",
    "Candidate nodes",
    "Candidate genes represented",
    "Self-interactions",
    "Duplicate undirected edges",
    "Minimum combined score",
    "Component assignments complete",
    "Degree values complete",
    "Betweenness values complete"
  ),
  Observed = c(
    nrow(first_order),
    nrow(candidate_only),
    ecount(graph),
    vcount(graph),
    sum(node_table$Node_Type == "External"),
    sum(node_table$Node_Type == "Candidate"),
    length(unique(na.omit(node_table$Candidate_Gene))),
    sum(network_edges$node1 == network_edges$node2),
    sum(duplicate_keys),
    min(network_edges$combined_score),
    sum(is.na(node_table$Component_ID)),
    sum(is.na(node_table$Degree)),
    sum(is.na(node_table$Betweenness))
  ),
  Expected = c(
    237,
    4,
    241,
    235,
    228,
    7,
    7,
    0,
    0,
    400,
    0,
    0,
    0
  ),
  stringsAsFactors = FALSE
)

qc$Status <- ifelse(
  qc$Observed == qc$Expected,
  "PASS",
  "FAIL"
)

# ------------------------------------------------------------------
# Save outputs
# ------------------------------------------------------------------

write.csv(
  node_table,
  file.path(output_dir, "network_topology_node_metrics_score400.csv"),
  row.names = FALSE
)

write.csv(
  network_edges,
  file.path(output_dir, "network_topology_edges_score400.csv"),
  row.names = FALSE
)

write.csv(
  component_summary,
  file.path(output_dir, "network_component_summary_score400.csv"),
  row.names = FALSE
)

write.csv(
  qc,
  file.path(output_dir, "network_topology_qc_score400.csv"),
  row.names = FALSE
)

# ------------------------------------------------------------------
# Console summary
# ------------------------------------------------------------------

cat("\n=== PHASE 7.7 NETWORK TOPOLOGY ===\n")
cat("Primary threshold:", PRIMARY_SCORE_THRESHOLD, "\n")
cat("Network type: physical\n")
cat("Nodes:", vcount(graph), "\n")
cat("Edges:", ecount(graph), "\n")
cat("Candidate nodes:", sum(node_table$Node_Type == "Candidate"), "\n")
cat("External nodes:", sum(node_table$Node_Type == "External"), "\n")
cat("Connected components:", components_result$no, "\n")

cat("\n=== QC ===\n")
print(qc)

if (any(qc$Status == "FAIL")) {
  stop("Topology QC contains FAIL status.")
}

cat("\nSTATUS: PASS\n")
cat("Topology analysis completed successfully.\n")
