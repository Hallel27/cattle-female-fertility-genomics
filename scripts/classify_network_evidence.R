# ============================================================
# Phase 7.10 — Network Evidence Classification
# ============================================================
#
# Purpose:
# Classify the evidence provenance of retained STRING physical
# network associations for the seven predefined candidate genes.
#
# Primary network threshold: combined_score >= 400
# High-confidence reference: combined_score >= 700
#
# This analysis is descriptive and does not rank genes, proteins,
# or interactions by biological importance.
# ============================================================

options(stringsAsFactors = FALSE)

# -----------------------------
# Fixed study parameters
# -----------------------------

PRIMARY_SCORE_THRESHOLD <- 400
HIGH_CONFIDENCE_THRESHOLD <- 700

CANDIDATE_GENES <- c(
  "GDF9",
  "BMP15",
  "FSHR",
  "LHCGR",
  "AMH",
  "ESR1",
  "IGF1"
)

# -----------------------------
# Input files
# -----------------------------

candidate_file <- file.path(
  "13_network_analysis",
  "candidate_only",
  "candidate_only_physical_network_score400.csv"
)

first_order_file <- file.path(
  "13_network_analysis",
  "first_order_interactors",
  "first_order_physical_interactions_score400.csv"
)

# -----------------------------
# Output directory
# -----------------------------

output_dir <- file.path(
  "13_network_analysis",
  "evidence_classification"
)

dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

# -----------------------------
# Required evidence columns
# -----------------------------

evidence_columns <- c(
  "experimental",
  "database",
  "textmining",
  "combined_score"
)

# -----------------------------
# Helper functions
# -----------------------------

stop_if_missing <- function(condition, message_text) {
  if (!condition) {
    stop(message_text)
  }
}

classify_channel <- function(x) {
  ifelse(x > 0, "Present", "Absent")
}

classify_evidence_pattern <- function(experimental,
                                      database,
                                      textmining) {

  exp_present <- experimental > 0
  db_present <- database > 0
  text_present <- textmining > 0

  pattern <- rep(NA_character_, length(experimental))

  pattern[ exp_present & !db_present & !text_present] <-
    "Experimental only"

  pattern[!exp_present &  db_present & !text_present] <-
    "Database only"

  pattern[!exp_present & !db_present &  text_present] <-
    "Text-mining only"

  pattern[ exp_present &  db_present & !text_present] <-
    "Experimental + database"

  pattern[ exp_present & !db_present &  text_present] <-
    "Experimental + text-mining"

  pattern[!exp_present &  db_present &  text_present] <-
    "Database + text-mining"

  pattern[ exp_present &  db_present &  text_present] <-
    "Experimental + database + text-mining"

  pattern
}

classify_score_band <- function(score) {
  ifelse(
    score >= HIGH_CONFIDENCE_THRESHOLD,
    "700-999",
    "400-699"
  )
}

# -----------------------------
# Read inputs
# -----------------------------

stop_if_missing(
  file.exists(candidate_file),
  paste("Missing candidate-only input:", candidate_file)
)

stop_if_missing(
  file.exists(first_order_file),
  paste("Missing first-order input:", first_order_file)
)

candidate <- read.csv(candidate_file, check.names = FALSE)
first_order <- read.csv(first_order_file, check.names = FALSE)

# -----------------------------
# Validate schemas
# -----------------------------

required_candidate_columns <- c(
  "Gene_1",
  "Gene_2",
  "protein1",
  "protein2",
  evidence_columns
)

required_first_order_columns <- c(
  "Candidate_Gene",
  "Candidate_STRING_ID",
  "Interactor_STRING_ID",
  evidence_columns
)

stop_if_missing(
  all(required_candidate_columns %in% names(candidate)),
  "Candidate-only input is missing one or more required columns."
)

stop_if_missing(
  all(required_first_order_columns %in% names(first_order)),
  "First-order input is missing one or more required columns."
)

# -----------------------------
# Validate candidate genes
# -----------------------------

candidate_genes_observed <- sort(unique(c(
  candidate$Gene_1,
  candidate$Gene_2,
  first_order$Candidate_Gene
)))

stop_if_missing(
  setequal(candidate_genes_observed, CANDIDATE_GENES),
  paste(
    "Candidate gene mismatch. Observed:",
    paste(candidate_genes_observed, collapse = ", ")
  )
)

# -----------------------------
# Validate score threshold
# -----------------------------

stop_if_missing(
  all(candidate$combined_score >= PRIMARY_SCORE_THRESHOLD),
  "Candidate-only input contains a score below the primary threshold."
)

stop_if_missing(
  all(first_order$combined_score >= PRIMARY_SCORE_THRESHOLD),
  "First-order input contains a score below the primary threshold."
)

# -----------------------------
# Candidate-only classification
# -----------------------------

candidate$Network_Type <- "Candidate-candidate"

candidate$Experimental_Support <-
  classify_channel(candidate$experimental)

candidate$Database_Support <-
  classify_channel(candidate$database)

candidate$Text_Mining_Support <-
  classify_channel(candidate$textmining)

candidate$Evidence_Channel_Count <-
  (candidate$experimental > 0) +
  (candidate$database > 0) +
  (candidate$textmining > 0)

candidate$Evidence_Pattern <-
  classify_evidence_pattern(
    candidate$experimental,
    candidate$database,
    candidate$textmining
  )

candidate$Score_Band <-
  classify_score_band(candidate$combined_score)

candidate_only_output <- candidate[, c(
  "Gene_1",
  "Gene_2",
  "protein1",
  "protein2",
  "experimental",
  "database",
  "textmining",
  "combined_score",
  "Network_Type",
  "Experimental_Support",
  "Database_Support",
  "Text_Mining_Support",
  "Evidence_Channel_Count",
  "Evidence_Pattern",
  "Score_Band"
)]

# -----------------------------
# First-order classification
# -----------------------------

first_order$Network_Type <- "Candidate-first-order-interactor"

first_order$Experimental_Support <-
  classify_channel(first_order$experimental)

first_order$Database_Support <-
  classify_channel(first_order$database)

first_order$Text_Mining_Support <-
  classify_channel(first_order$textmining)

first_order$Evidence_Channel_Count <-
  (first_order$experimental > 0) +
  (first_order$database > 0) +
  (first_order$textmining > 0)

first_order$Evidence_Pattern <-
  classify_evidence_pattern(
    first_order$experimental,
    first_order$database,
    first_order$textmining
  )

first_order$Score_Band <-
  classify_score_band(first_order$combined_score)

first_order_output <- first_order[, c(
  "Candidate_Gene",
  "Candidate_STRING_ID",
  "Interactor_STRING_ID",
  "experimental",
  "database",
  "textmining",
  "combined_score",
  "Network_Type",
  "Experimental_Support",
  "Database_Support",
  "Text_Mining_Support",
  "Evidence_Channel_Count",
  "Evidence_Pattern",
  "Score_Band"
)]

# -----------------------------
# Combined edge-level dataset
# -----------------------------

candidate_summary <- data.frame(
  Network_Type = "Candidate-candidate",
  Edge_Count = nrow(candidate_only_output),
  Experimental_Supported = sum(candidate_only_output$experimental > 0),
  Database_Supported = sum(candidate_only_output$database > 0),
  Text_Mining_Supported = sum(candidate_only_output$textmining > 0),
  Score_400_699 = sum(candidate_only_output$Score_Band == "400-699"),
  Score_700_999 = sum(candidate_only_output$Score_Band == "700-999")
)

first_order_summary <- data.frame(
  Network_Type = "Candidate-first-order-interactor",
  Edge_Count = nrow(first_order_output),
  Experimental_Supported = sum(first_order_output$experimental > 0),
  Database_Supported = sum(first_order_output$database > 0),
  Text_Mining_Supported = sum(first_order_output$textmining > 0),
  Score_400_699 = sum(first_order_output$Score_Band == "400-699"),
  Score_700_999 = sum(first_order_output$Score_Band == "700-999")
)

combined_summary <- data.frame(
  Network_Type = "Combined Phase 7 physical network",
  Edge_Count = nrow(candidate_only_output) + nrow(first_order_output),
  Experimental_Supported =
    sum(candidate_only_output$experimental > 0) +
    sum(first_order_output$experimental > 0),
  Database_Supported =
    sum(candidate_only_output$database > 0) +
    sum(first_order_output$database > 0),
  Text_Mining_Supported =
    sum(candidate_only_output$textmining > 0) +
    sum(first_order_output$textmining > 0),
  Score_400_699 =
    sum(candidate_only_output$Score_Band == "400-699") +
    sum(first_order_output$Score_Band == "400-699"),
  Score_700_999 =
    sum(candidate_only_output$Score_Band == "700-999") +
    sum(first_order_output$Score_Band == "700-999")
)

network_evidence_summary <- rbind(
  candidate_summary,
  first_order_summary,
  combined_summary
)

# -----------------------------
# Evidence-channel summary
# -----------------------------

channel_summary <- data.frame(
  Network_Type = c(
    "Candidate-candidate",
    "Candidate-candidate",
    "Candidate-candidate",
    "Candidate-first-order-interactor",
    "Candidate-first-order-interactor",
    "Candidate-first-order-interactor",
    "Combined Phase 7 physical network",
    "Combined Phase 7 physical network",
    "Combined Phase 7 physical network"
  ),
  Evidence_Channel = c(
    "Experimental",
    "Database",
    "Text-mining",
    "Experimental",
    "Database",
    "Text-mining",
    "Experimental",
    "Database",
    "Text-mining"
  ),
  Supported_Edges = c(
    sum(candidate_only_output$experimental > 0),
    sum(candidate_only_output$database > 0),
    sum(candidate_only_output$textmining > 0),
    sum(first_order_output$experimental > 0),
    sum(first_order_output$database > 0),
    sum(first_order_output$textmining > 0),
    sum(candidate_only_output$experimental > 0) +
      sum(first_order_output$experimental > 0),
    sum(candidate_only_output$database > 0) +
      sum(first_order_output$database > 0),
    sum(candidate_only_output$textmining > 0) +
      sum(first_order_output$textmining > 0)
  )
)

# -----------------------------
# QC
# -----------------------------

qc <- data.frame(
  Check = c(
    "Candidate-only input edges",
    "First-order input edges",
    "Combined classified edges",
    "Candidate-only scores >= 400",
    "First-order scores >= 400",
    "Candidate-only evidence patterns classified",
    "First-order evidence patterns classified",
    "Candidate-only score bands classified",
    "First-order score bands classified"
  ),
  Observed = c(
    nrow(candidate),
    nrow(first_order),
    nrow(candidate_only_output) + nrow(first_order_output),
    sum(candidate$combined_score >= PRIMARY_SCORE_THRESHOLD),
    sum(first_order$combined_score >= PRIMARY_SCORE_THRESHOLD),
    sum(!is.na(candidate_only_output$Evidence_Pattern)),
    sum(!is.na(first_order_output$Evidence_Pattern)),
    sum(!is.na(candidate_only_output$Score_Band)),
    sum(!is.na(first_order_output$Score_Band))
  ),
  Expected = c(
    nrow(candidate),
    nrow(first_order),
    nrow(candidate) + nrow(first_order),
    nrow(candidate),
    nrow(first_order),
    nrow(candidate),
    nrow(first_order),
    nrow(candidate),
    nrow(first_order)
  ),
  Status = NA_character_
)

qc$Status <- ifelse(
  qc$Observed == qc$Expected,
  "PASS",
  "FAIL"
)

overall_status <- ifelse(
  all(qc$Status == "PASS"),
  "PASS",
  "FAIL"
)

# -----------------------------
# Write outputs
# -----------------------------

write.csv(
  candidate_only_output,
  file.path(
    output_dir,
    "candidate_only_evidence_classification_score400.csv"
  ),
  row.names = FALSE
)

write.csv(
  first_order_output,
  file.path(
    output_dir,
    "first_order_evidence_classification_score400.csv"
  ),
  row.names = FALSE
)

write.csv(
  network_evidence_summary,
  file.path(
    output_dir,
    "network_evidence_summary_score400.csv"
  ),
  row.names = FALSE
)

write.csv(
  channel_summary,
  file.path(
    output_dir,
    "network_evidence_channel_summary_score400.csv"
  ),
  row.names = FALSE
)

write.csv(
  qc,
  file.path(
    output_dir,
    "network_evidence_classification_qc_score400.csv"
  ),
  row.names = FALSE
)

# -----------------------------
# Console report
# -----------------------------

cat("\n=== PHASE 7.10 NETWORK EVIDENCE CLASSIFICATION ===\n\n")

cat("Primary threshold:", PRIMARY_SCORE_THRESHOLD, "\n")
cat("High-confidence reference:", HIGH_CONFIDENCE_THRESHOLD, "\n")
cat("Candidate-only edges:", nrow(candidate_only_output), "\n")
cat("First-order edges:", nrow(first_order_output), "\n")
cat(
  "Combined classified edges:",
  nrow(candidate_only_output) + nrow(first_order_output),
  "\n\n"
)

cat("=== EVIDENCE SUMMARY ===\n")
print(network_evidence_summary)

cat("\n=== EVIDENCE PATTERNS ===\n")

cat("\nCandidate-candidate:\n")
print(table(candidate_only_output$Evidence_Pattern))

cat("\nCandidate-first-order-interactor:\n")
print(table(first_order_output$Evidence_Pattern))

cat("\n=== SCORE BANDS ===\n")

cat("\nCandidate-candidate:\n")
print(table(candidate_only_output$Score_Band))

cat("\nCandidate-first-order-interactor:\n")
print(table(first_order_output$Score_Band))

cat("\n=== QC ===\n")
print(qc)

cat("\nOVERALL STATUS:", overall_status, "\n")

if (overall_status != "PASS") {
  stop("Phase 7.10 QC FAILED.")
}

cat("\nPhase 7.10 network evidence classification completed successfully.\n")
