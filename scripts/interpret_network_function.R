#!/usr/bin/env Rscript

# ============================================================
# PHASE 7.9 — REPRODUCIBLE NETWORK FUNCTIONAL INTERPRETATION
# ============================================================
#
# Purpose:
# Objectively characterise the candidate-centred network using
# completed Phase 7 outputs and previously completed functional
# convergence results.
#
# Primary network:
#   STRING v12.0 Bos taurus physical network
#   combined_score >= 400
#
# This analysis is descriptive/integrative.
#
# It does NOT:
#   - perform GO, KEGG or Reactome enrichment
#   - calculate new pathway enrichment
#   - rank candidate genes
#   - use STRING score as biological importance
#   - change the primary network threshold
#   - introduce second-order interactors
#   - manually select external proteins
#
# ============================================================

options(stringsAsFactors = FALSE)

cat("\n=== PHASE 7.9 FUNCTIONAL INTERPRETATION ===\n")

PRIMARY_SCORE_THRESHOLD <- 400
NETWORK_TYPE <- "physical"

CANDIDATE_GENES <- c(
  "GDF9",
  "BMP15",
  "FSHR",
  "LHCGR",
  "AMH",
  "ESR1",
  "IGF1"
)

BASE_DIR <- "13_network_analysis"

COMMUNITY_DIR <- file.path(BASE_DIR, "community_analysis")
TOPOLOGY_DIR <- file.path(BASE_DIR, "topology")
INTERACTOR_DIR <- file.path(BASE_DIR, "first_order_interactors")
STRING_DIR <- file.path(BASE_DIR, "STRING_v12")

FUNCTIONAL_DIR <- "12_candidate_gene_characterization/functional_convergence"
OUTPUT_DIR <- file.path(BASE_DIR, "functional_interpretation")

dir.create(
  OUTPUT_DIR,
  recursive = TRUE,
  showWarnings = FALSE
)

# ------------------------------------------------------------
# 1. Input files
# ------------------------------------------------------------

community_assignments_file <- file.path(
  COMMUNITY_DIR,
  "component2_louvain_community_assignments_score400.csv"
)

community_summary_file <- file.path(
  COMMUNITY_DIR,
  "component2_louvain_community_summary_score400.csv"
)

topology_file <- file.path(
  TOPOLOGY_DIR,
  "network_topology_node_metrics_score400.csv"
)

first_order_file <- file.path(
  INTERACTOR_DIR,
  "first_order_physical_interactions_score400.csv"
)

string_info_file <- file.path(
  STRING_DIR,
  "9913.protein.info.v12.0.txt.gz"
)

shared_terms_file <- file.path(
  FUNCTIONAL_DIR,
  "cross_database_shared_terms.csv"
)

functional_participation_file <- file.path(
  FUNCTIONAL_DIR,
  "candidate_gene_functional_participation_summary.csv"
)

input_files <- c(
  community_assignments_file,
  community_summary_file,
  topology_file,
  first_order_file,
  string_info_file,
  shared_terms_file,
  functional_participation_file
)

missing_files <- input_files[!file.exists(input_files)]

if (length(missing_files) > 0) {
  cat("\nERROR: Missing required input files:\n")
  print(missing_files)
  quit(status = 1)
}

# ------------------------------------------------------------
# 2. Read inputs
# ------------------------------------------------------------

community_assignments <- read.csv(
  community_assignments_file,
  check.names = FALSE
)

community_summary <- read.csv(
  community_summary_file,
  check.names = FALSE
)

topology <- read.csv(
  topology_file,
  check.names = FALSE
)

first_order <- read.csv(
  first_order_file,
  check.names = FALSE
)

shared_terms <- read.csv(
  shared_terms_file,
  check.names = FALSE
)

functional_participation <- read.csv(
  functional_participation_file,
  check.names = FALSE
)

string_info <- read.table(
  gzfile(string_info_file),
  header = TRUE,
  sep = "\t",
  quote = "",
  comment.char = "",
  check.names = FALSE
)

# ------------------------------------------------------------
# 3. Validate schemas
# ------------------------------------------------------------

check_columns <- function(data, required, label) {

  missing <- setdiff(required, names(data))

  if (length(missing) > 0) {
    cat("\nERROR: Missing columns in ", label, ":\n", sep = "")
    print(missing)
    quit(status = 1)
  }
}

check_columns(
  community_assignments,
  c(
    "STRING_ID",
    "Community_ID",
    "Node_Type",
    "Candidate_Gene",
    "Degree",
    "Betweenness"
  ),
  "community assignments"
)

check_columns(
  community_summary,
  c(
    "Community_ID",
    "Community_Size",
    "Candidate_Count",
    "External_Count",
    "Candidate_Genes"
  ),
  "community summary"
)

check_columns(
  topology,
  c(
    "STRING_ID",
    "Node_Type",
    "Candidate_Gene",
    "Degree",
    "Betweenness",
    "Component_ID",
    "Component_Size"
  ),
  "topology"
)

check_columns(
  first_order,
  c(
    "Candidate_Gene",
    "Candidate_STRING_ID",
    "Interactor_STRING_ID",
    "experimental",
    "database",
    "textmining",
    "combined_score"
  ),
  "first-order interactions"
)

check_columns(
  string_info,
  c(
    "#string_protein_id",
    "preferred_name",
    "protein_size",
    "annotation"
  ),
  "STRING protein information"
)

check_columns(
  shared_terms,
  c(
    "Database",
    "Term_ID",
    "Term_Name",
    "Term_Class",
    "Candidate_Gene_Count",
    "Candidate_Genes"
  ),
  "functional convergence"
)

check_columns(
  functional_participation,
  c(
    "Candidate_Gene",
    "GO_Association_Count",
    "KEGG_Pathway_Association_Count",
    "Reactome_Pathway_Association_Count"
  ),
  "functional participation"
)

# ------------------------------------------------------------
# 4. Validate fixed candidate set
# ------------------------------------------------------------

observed_candidates <- sort(
  unique(
    topology$Candidate_Gene[
      topology$Node_Type == "Candidate"
    ]
  )
)

if (!setequal(observed_candidates, CANDIDATE_GENES)) {

  cat("\nERROR: Candidate gene set does not match fixed study set.\n")
  cat("Expected:\n")
  print(sort(CANDIDATE_GENES))
  cat("Observed:\n")
  print(observed_candidates)

  quit(status = 1)
}

# ------------------------------------------------------------
# 5. Validate primary threshold
# ------------------------------------------------------------

if (any(first_order$combined_score < PRIMARY_SCORE_THRESHOLD)) {

  cat(
    "\nERROR: First-order interaction input contains scores below ",
    PRIMARY_SCORE_THRESHOLD,
    ".\n",
    sep = ""
  )

  quit(status = 1)
}

# ------------------------------------------------------------
# 6. Prepare STRING protein information
# ------------------------------------------------------------

names(string_info)[
  names(string_info) == "#string_protein_id"
] <- "STRING_ID"

string_info_small <- string_info[
  ,
  c(
    "STRING_ID",
    "preferred_name",
    "protein_size",
    "annotation"
  )
]

string_info_small <- string_info_small[
  !duplicated(string_info_small$STRING_ID),
]

# ------------------------------------------------------------
# 7. Complete seven-candidate network context
# ------------------------------------------------------------
#
# This uses the complete 7.7 topology output.
# It therefore retains AMH, FSHR and LHCGR even though
# they were not part of the Component 2 Louvain analysis.

candidate_context <- topology[
  topology$Node_Type == "Candidate",
  c(
    "Candidate_Gene",
    "STRING_ID",
    "Degree",
    "Betweenness",
    "Component_ID",
    "Component_Size"
  )
]

candidate_context <- candidate_context[
  match(CANDIDATE_GENES, candidate_context$Candidate_Gene),
]

rownames(candidate_context) <- NULL

# ------------------------------------------------------------
# 8. Add community context where available
# ------------------------------------------------------------

candidate_context$Community_ID <- NA_integer_
candidate_context$Community_Type <- "Outside Component 2 community analysis"
candidate_context$Community_Size <- NA_integer_
candidate_context$Community_Candidate_Count <- NA_integer_
candidate_context$Community_External_Count <- NA_integer_

for (i in seq_len(nrow(candidate_context))) {

  gene <- candidate_context$Candidate_Gene[i]

  community_row <- community_assignments[
    community_assignments$Node_Type == "Candidate" &
      community_assignments$Candidate_Gene == gene,
    ,
    drop = FALSE
  ]

  if (nrow(community_row) == 1) {

    community_id <- community_row$Community_ID

    candidate_context$Community_ID[i] <- community_id

    summary_row <- community_summary[
      community_summary$Community_ID == community_id,
      ,
      drop = FALSE
    ]

    if (nrow(summary_row) == 1) {

      candidate_context$Community_Size[i] <-
        summary_row$Community_Size

      candidate_context$Community_Candidate_Count[i] <-
        summary_row$Candidate_Count

      candidate_context$Community_External_Count[i] <-
        summary_row$External_Count

      if (summary_row$Candidate_Count >= 2) {

        candidate_context$Community_Type[i] <-
          "Multi-candidate community"

      } else {

        candidate_context$Community_Type[i] <-
          "Single-candidate community"
      }
    }
  }
}

# ------------------------------------------------------------
# 9. Add existing functional evidence context
# ------------------------------------------------------------

candidate_context <- merge(
  candidate_context,
  functional_participation,
  by = "Candidate_Gene",
  all.x = TRUE,
  sort = FALSE
)

candidate_context <- candidate_context[
  match(CANDIDATE_GENES, candidate_context$Candidate_Gene),
]

rownames(candidate_context) <- NULL

candidate_context$Cross_Database_Shared_Term_Count <- 0
candidate_context$Cross_Database_Shared_Terms <- "None recorded"

for (i in seq_len(nrow(candidate_context))) {

  gene <- candidate_context$Candidate_Gene[i]

  gene_terms <- shared_terms[
    sapply(
      shared_terms$Candidate_Genes,
      function(x) {

        genes <- trimws(
          unlist(strsplit(x, ";"))
        )

        gene %in% genes
      }
    ),
    ,
    drop = FALSE
  ]

  candidate_context$Cross_Database_Shared_Term_Count[i] <-
    nrow(gene_terms)

  if (nrow(gene_terms) > 0) {

    candidate_context$Cross_Database_Shared_Terms[i] <-
      paste(
        paste(
          gene_terms$Database,
          gene_terms$Term_Name,
          sep = ": "
        ),
        collapse = " | "
      )
  }
}

# ------------------------------------------------------------
# 10. Community-level context for Component 2
# ------------------------------------------------------------

community_context <- community_summary

community_context$Network_Context <- NA_character_
community_context$Functional_Context <- NA_character_

for (i in seq_len(nrow(community_context))) {

  candidate_string <- community_context$Candidate_Genes[i]

  candidates <- trimws(
    unlist(strsplit(candidate_string, ";"))
  )

  if (length(candidates) >= 2) {

    community_context$Network_Context[i] <-
      "Multi-candidate community"

    shared_records <- shared_terms[
      sapply(
        shared_terms$Candidate_Genes,
        function(x) {

          genes <- trimws(
            unlist(strsplit(x, ";"))
          )

          all(candidates %in% genes)
        }
      ),
      ,
      drop = FALSE
    ]

  } else {

    community_context$Network_Context[i] <-
      "Single-candidate community"

    candidate <- candidates[1]

    shared_records <- shared_terms[
      sapply(
        shared_terms$Candidate_Genes,
        function(x) {

          genes <- trimws(
            unlist(strsplit(x, ";"))
          )

          candidate %in% genes
        }
      ),
      ,
      drop = FALSE
    ]
  }

  if (nrow(shared_records) > 0) {

    community_context$Functional_Context[i] <-
      paste(
        paste(
          shared_records$Database,
          shared_records$Term_Name,
          sep = ": "
        ),
        collapse = " | "
      )

  } else {

    community_context$Functional_Context[i] <-
      "No corresponding shared functional-convergence record."
  }
}

# ------------------------------------------------------------
# 11. External proteins in Component 2
# ------------------------------------------------------------

external_assignments <- community_assignments[
  community_assignments$Node_Type == "External",
  c(
    "STRING_ID",
    "Community_ID",
    "Degree",
    "Betweenness"
  )
]

external_annotations <- merge(
  external_assignments,
  string_info_small,
  by = "STRING_ID",
  all.x = TRUE,
  sort = FALSE
)

external_annotations <- external_annotations[
  order(
    external_annotations$Community_ID,
    -external_annotations$Degree,
    external_annotations$STRING_ID
  ),
]

# ------------------------------------------------------------
# 12. Identify shared external interactors
# ------------------------------------------------------------

interaction_counts <- aggregate(
  Candidate_Gene ~ Interactor_STRING_ID,
  data = first_order,
  FUN = function(x) {
    length(unique(x))
  }
)

names(interaction_counts)[2] <- "Candidate_Count"

interaction_genes <- aggregate(
  Candidate_Gene ~ Interactor_STRING_ID,
  data = first_order,
  FUN = function(x) {
    paste(
      sort(unique(x)),
      collapse = ";"
    )
  }
)

names(interaction_genes)[2] <- "Candidate_Genes"

shared_interactors <- interaction_counts[
  interaction_counts$Candidate_Count >= 2,
  ,
  drop = FALSE
]

shared_interactors <- merge(
  shared_interactors,
  interaction_genes,
  by = "Interactor_STRING_ID",
  all.x = TRUE
)

shared_interactors <- merge(
  shared_interactors,
  string_info_small,
  by.x = "Interactor_STRING_ID",
  by.y = "STRING_ID",
  all.x = TRUE,
  sort = FALSE
)

shared_interactors$Community_ID <- NA_integer_

for (i in seq_len(nrow(shared_interactors))) {

  string_id <- shared_interactors$Interactor_STRING_ID[i]

  community_row <- external_assignments[
    external_assignments$STRING_ID == string_id,
    ,
    drop = FALSE
  ]

  if (nrow(community_row) == 1) {

    shared_interactors$Community_ID[i] <-
      community_row$Community_ID
  }
}

shared_interactors <- shared_interactors[
  order(
    -shared_interactors$Candidate_Count,
    shared_interactors$Candidate_Genes,
    shared_interactors$Interactor_STRING_ID
  ),
]

# ------------------------------------------------------------
# 13. QC
# ------------------------------------------------------------

qc <- data.frame(
  Check = character(),
  Observed = character(),
  Expected = character(),
  Status = character(),
  stringsAsFactors = FALSE
)

add_qc <- function(
  check,
  observed,
  expected,
  status
) {

  qc <<- rbind(
    qc,
    data.frame(
      Check = check,
      Observed = as.character(observed),
      Expected = as.character(expected),
      Status = status,
      stringsAsFactors = FALSE
    )
  )
}

add_qc(
  "Fixed candidate genes represented",
  length(
    intersect(
      observed_candidates,
      CANDIDATE_GENES
    )
  ),
  7,
  ifelse(
    length(
      intersect(
        observed_candidates,
        CANDIDATE_GENES
      )
    ) == 7,
    "PASS",
    "FAIL"
  )
)

add_qc(
  "Candidate context records",
  nrow(candidate_context),
  7,
  ifelse(
    nrow(candidate_context) == 7,
    "PASS",
    "FAIL"
  )
)

add_qc(
  "Component 2 community assignments",
  nrow(community_assignments),
  226,
  ifelse(
    nrow(community_assignments) == 226,
    "PASS",
    "FAIL"
  )
)

add_qc(
  "Component 2 communities",
  nrow(community_summary),
  3,
  ifelse(
    nrow(community_summary) == 3,
    "PASS",
    "FAIL"
  )
)

add_qc(
  "Topology candidate records",
  sum(topology$Node_Type == "Candidate"),
  7,
  ifelse(
    sum(topology$Node_Type == "Candidate") == 7,
    "PASS",
    "FAIL"
  )
)

add_qc(
  "First-order interactions at primary threshold",
  sum(
    first_order$combined_score >=
      PRIMARY_SCORE_THRESHOLD
  ),
  nrow(first_order),
  ifelse(
    all(
      first_order$combined_score >=
        PRIMARY_SCORE_THRESHOLD
    ),
    "PASS",
    "FAIL"
  )
)

add_qc(
  "STRING external annotations mapped",
  sum(
    external_annotations$STRING_ID %in%
      string_info_small$STRING_ID
  ),
  nrow(external_annotations),
  ifelse(
    all(
      external_annotations$STRING_ID %in%
        string_info_small$STRING_ID
    ),
    "PASS",
    "FAIL"
  )
)

add_qc(
  "Candidate functional participation records",
  nrow(functional_participation),
  7,
  ifelse(
    nrow(functional_participation) == 7,
    "PASS",
    "FAIL"
  )
)

add_qc(
  "Shared external interactors",
  nrow(shared_interactors),
  9,
  ifelse(
    nrow(shared_interactors) == 9,
    "PASS",
    "FAIL"
  )
)

# ------------------------------------------------------------
# 14. Write outputs
# ------------------------------------------------------------

write.csv(
  candidate_context,
  file.path(
    OUTPUT_DIR,
    "candidate_network_functional_context_score400.csv"
  ),
  row.names = FALSE
)

write.csv(
  community_context,
  file.path(
    OUTPUT_DIR,
    "community_functional_context_score400.csv"
  ),
  row.names = FALSE
)

write.csv(
  external_annotations,
  file.path(
    OUTPUT_DIR,
    "community_external_protein_annotations_score400.csv"
  ),
  row.names = FALSE
)

write.csv(
  shared_interactors,
  file.path(
    OUTPUT_DIR,
    "shared_interactor_context_score400.csv"
  ),
  row.names = FALSE
)

write.csv(
  qc,
  file.path(
    OUTPUT_DIR,
    "functional_interpretation_qc_score400.csv"
  ),
  row.names = FALSE
)

# ------------------------------------------------------------
# 15. Console summary
# ------------------------------------------------------------

cat("\n=== FUNCTIONAL INTERPRETATION SUMMARY ===\n")
cat(
  "Primary threshold:",
  PRIMARY_SCORE_THRESHOLD,
  "\n"
)
cat(
  "Network type:",
  NETWORK_TYPE,
  "\n"
)
cat(
  "Fixed candidates:",
  length(CANDIDATE_GENES),
  "\n"
)
cat(
  "Candidate context records:",
  nrow(candidate_context),
  "\n"
)
cat(
  "Component 2 nodes:",
  nrow(community_assignments),
  "\n"
)
cat(
  "Component 2 communities:",
  nrow(community_summary),
  "\n"
)
cat(
  "External proteins annotated:",
  nrow(external_annotations),
  "\n"
)
cat(
  "Shared external interactors:",
  nrow(shared_interactors),
  "\n"
)
cat(
  "Existing functional convergence records:",
  nrow(shared_terms),
  "\n"
)

cat("\n=== COMMUNITY SUMMARY ===\n")
print(
  community_summary[
    ,
    c(
      "Community_ID",
      "Community_Size",
      "Candidate_Count",
      "External_Count",
      "Candidate_Genes"
    )
  ]
)

cat("\n=== QC ===\n")
print(qc)

if (all(qc$Status == "PASS")) {

  cat("\nSTATUS: PASS\n")
  cat(
    "Phase 7.9 functional interpretation completed successfully.\n"
  )

} else {

  cat("\nSTATUS: FAIL\n")
  cat(
    "Phase 7.9 requires correction before completion.\n"
  )

  quit(status = 1)
}
