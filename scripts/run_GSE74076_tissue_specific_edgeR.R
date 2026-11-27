options(stringsAsFactors = FALSE)

suppressPackageStartupMessages({
  library(edgeR)
})

# ============================================================
# GSE74076: TISSUE-SPECIFIC FERTILITY EXPRESSION ANALYSIS
# Separate edgeR quasi-likelihood analyses:
#   1. Endometrium: Fert+ vs Fert-
#   2. Corpus luteum: Fert+ vs Fert-
#
# Existing analyses are preserved.
# ============================================================

base_dir <- normalizePath(
  "~/Msc_Bioinformatics/notebooks/thesis/Phase4_Bioinformatics"
)

count_file <- file.path(
  base_dir,
  "12_candidate_gene_characterization",
  "GSE74076_full_count_matrix.csv"
)

metadata_file <- file.path(
  base_dir,
  "12_candidate_gene_characterization",
  "GSE74076_full_count_metadata.csv"
)

reconciliation_file <- file.path(
  base_dir,
  "12_candidate_gene_characterization",
  "GSE74076_candidate_gene_identifier_reconciliation.csv"
)

output_dir <- file.path(
  base_dir,
  "13_expression_tissue_specific_edgeR"
)

# ------------------------------------------------------------
# 1. OUTPUT SAFETY CHECK
# ------------------------------------------------------------

if (dir.exists(output_dir)) {
  existing_files <- list.files(
    output_dir,
    recursive = TRUE,
    all.files = TRUE,
    no.. = TRUE
  )

  if (length(existing_files) > 0) {
    stop(
      "Output directory already contains files. ",
      "Analysis stopped to prevent overwriting."
    )
  }
} else {
  dir.create(
    output_dir,
    recursive = TRUE,
    showWarnings = FALSE
  )
}

# ------------------------------------------------------------
# 2. READ INPUT FILES
# ------------------------------------------------------------

counts_df <- read.csv(
  count_file,
  check.names = FALSE
)

metadata <- read.csv(
  metadata_file,
  check.names = FALSE
)

candidate_map <- read.csv(
  reconciliation_file,
  check.names = FALSE
)

# ------------------------------------------------------------
# 3. INPUT STRUCTURE VALIDATION
# ------------------------------------------------------------

required_count_columns <- "Gene_ID"

required_metadata_columns <- c(
  "Sample",
  "Tissue",
  "Fertility_Group"
)

required_candidate_columns <- c(
  "Candidate_Gene",
  "Current_Ensembl_Gene_ID"
)

if (!all(required_count_columns %in% colnames(counts_df))) {
  stop("Gene_ID column missing from count matrix.")
}

if (!all(required_metadata_columns %in% colnames(metadata))) {
  stop("Required metadata columns missing.")
}

if (!all(required_candidate_columns %in% colnames(candidate_map))) {
  stop("Required candidate reconciliation columns missing.")
}

if (anyDuplicated(counts_df$Gene_ID)) {
  stop("Duplicated gene identifiers detected in count matrix.")
}

if (anyDuplicated(metadata$Sample)) {
  stop("Duplicated sample identifiers detected in metadata.")
}

if (anyDuplicated(candidate_map$Candidate_Gene)) {
  stop("Duplicated candidate gene symbols detected.")
}

if (any(is.na(counts_df$Gene_ID)) ||
    any(counts_df$Gene_ID == "")) {
  stop("Missing gene identifiers detected.")
}

if (any(is.na(metadata$Sample)) ||
    any(metadata$Sample == "")) {
  stop("Missing sample identifiers detected.")
}

if (any(is.na(candidate_map$Current_Ensembl_Gene_ID)) ||
    any(candidate_map$Current_Ensembl_Gene_ID == "")) {
  stop("Missing candidate gene identifiers detected.")
}

# ------------------------------------------------------------
# 4. SAMPLE AND GENE ID VALIDATION
# ------------------------------------------------------------

count_samples <- colnames(counts_df)[
  colnames(counts_df) != "Gene_ID"
]

if (!setequal(metadata$Sample, count_samples)) {
  stop(
    "Sample IDs do not match between count matrix and metadata."
  )
}

metadata <- metadata[
  match(count_samples, metadata$Sample),
  ,
  drop = FALSE
]

if (!identical(metadata$Sample, count_samples)) {
  stop("Could not synchronise count matrix and metadata.")
}

candidate_ids <- candidate_map$Current_Ensembl_Gene_ID

missing_candidates <- setdiff(
  candidate_ids,
  counts_df$Gene_ID
)

if (length(missing_candidates) > 0) {
  stop(
    "Candidate genes missing from count matrix: ",
    paste(missing_candidates, collapse = ", ")
  )
}

# -----------------------------------------------------
# 5. VALIDATE COUNT DATA
# ------------------------------------------------------------

gene_ids <- counts_df$Gene_ID

count_matrix <- as.matrix(
  counts_df[, count_samples, drop = FALSE]
)

rownames(count_matrix) <- gene_ids

if (anyNA(count_matrix)) {
  stop("Missing count values detected.")
}

if (any(count_matrix < 0)) {
  stop("Negative count values detected.")
}

if (any(count_matrix != round(count_matrix))) {
  stop("Non-integer count values detected.")
}

storage.mode(count_matrix) <- "integer"

# ------------------------------------------------------------
# 6. VALIDATE SAMPLE DESIGN
# ------------------------------------------------------------

expected_tissues <- c(
  "Endometrium",
  "Corpus_luteum"
)

expected_groups <- c(
  "High fertility",
  "Low fertility"
)

if (!all(metadata$Tissue %in% expected_tissues)) {
  stop("Unexpected tissue labels detected.")
}

if (!all(metadata$Fertility_Group %in% expected_groups)) {
  stop("Unexpected fertility-group labels detected.")
}

sample_table <- table(
  metadata$Tissue,
  metadata$Fertility_Group
)

cat("\n===== VERIFIED SAMPLE DESIGN =====\n")
print(sample_table)

expected_counts <- matrix(
  c(8, 6, 7, 5),
  nrow = 2,
  byrow = TRUE,
  dimnames = list(
    c("Endometrium", "Corpus_luteum"),
    c("High fertility", "Low fertility")
  )
)

if (!all(sample_table[rownames(expected_counts),
                       colnames(expected_counts)] ==
           expected_counts)) {
  stop("Sample counts do not match the verified design.")
}

write.csv(
  as.data.frame.matrix(sample_table),
  file.path(output_dir, "sample_design_counts.csv")
)

# ------------------------------------------------------------
# 7. CANDIDATE GENE SYMBOLS
# ------------------------------------------------------------

candidate_symbols <- candidate_map$Candidate_Gene

names(candidate_ids) <- candidate_symbols

# ------------------------------------------------------------
# 8. TISSUE-SPECIFIC ANALYSIS FUNCTION
# ------------------------------------------------------------

run_tisslysis <- function(tissue_name) {

  cat("\n\n============================================\n")
  cat("TISSUE:", tissue_name, "\n")
  cat("============================================\n")

  tissue_metadata <- metadata[
    metadata$Tissue == tissue_name,
    ,
    drop = FALSE
  ]

  tissue_samples <- tissue_metadata$Sample

  tissue_counts <- count_matrix[
    ,
  tissue_samples,
    drop = FALSE
  ]

  tissue_metadata$Fertility_Group <- factor(
    tissue_metadata$Fertility_Group,
    levels = c("Low fertility", "High fertility")
  )

  # ----------------------------------------------------------
  # Sample design validation
  # ----------------------------------------------------------

  group_counts <- table(
    tissue_metadata$Fertility_Group
  )

  cat("\nSample counts:\n")
  print(group_counts)

  # ----------------------------------------------------------
  #endent tissue-specific edgeR analysis
  # ----------------------------------------------------------

  dge <- DGEList(
    counts = tissue_counts,
    samples = tissue_metadata
  )

  design <- model.matrix(
    ~ Fertility_Group,
    data = tissue_metadata
  )

  # Expression filtering wits tissue
  keep <- filterByExpr(
    dge,
    design = design
  )

  if (sum(keep) == 0) {
    stop("No genes passed expression filtering for ", tissue_name)
  }

  dge_filtered <- dge[
    keep,
    ,
    keep.lib.sizes = FALSE
  ]

  cat("\nGenes before filtering:", nrow(dge), "\n")
  cat("Genes retained:", sum(keep), "\n")
  cat("Genes filtered:", sum(!keep), "\n")

  # ----------------------------------------------------------
  # TMM normalisation
  # ----------------------------------------------------------

  dge_filtered <- calcNormFactors(
    dge_filtered,
    method = "TMM"
  )

  # ----------------------------------------------------------
  # Robust dispersion estimation
  # ----------------------------------------------------------

  dge_filtered <- estimateDisp(
    dge_filtered,
    design,
    robust = TRUE
  )

  # ----------------------------------------------------------
  # Robust quasi-likelihood fitting
  # ----------------------------------------------------------

  fit <- glmQLFit(
    dge_filtered,
    design,
    robust = TRUE
  )

  # High fe vs low fertility
  fertility_cont <- "Fertility_GroupHigh fertility"

  if (!fertility_coefficient %in% colnames(design)) {
    stop(
      "High fertility coefficient not found for ",
      tissue_name
    )
  }

  test <- glmQLFTest(
    fit,
    coef = which(colnames(design) == fertility_coefficient)
  )

  # ----------------------------------------------------------
  # All-gene differential expression results
  # ----------------------------------------------------------

  all_results <- topTags(
    test,
    n = Inf,
    sort.by = "PValue"
  )$table

  all_results$Gene_ID <- rownames(all_results)

  all_results <- all_results[
    ,
 c(
      "Gene_ID",
      setdiff(colnames(all_results), "Gene_ID")
    )
  ]

  all_results_file <- file.path(
    output_dir,
    paste0(
      tissue_name,
      "_FertPlus_vs_FertMinus_all_genes.csv"
    )
  )

  write.csv(
    all_results,
    all_results_file,
    row.names = FALSE
  )

  # ----------------------------------------------------------
  # TMM-normalised log2 CPM
  # ----------------------------------------------------------

  logCPM <- cpm(
    dge_filtered,
    log = TRUE,
    prior.count = 2
  )

  logCPM_output <- data.frame(
    Gene_ID = rownames(logCPM),
    logCPM,
    check.names = FALSE
  )

  write.csv(
    logCPM_output,
    file.path(
      output_dir,
      paste0(tissue_name, "_TMM_log2CPM.csv")
    ),
    row.names = FALSE
  )

  # ---------------------------------------------------
  # Normalised CPM friptive expression summaries
  # ----------------------------------------------------------

  normalized_cpm <- cpm(
    dge_filtered,
    log = FALSE,
    normalized.lib.sizes = TRUE
  )

  normalized_cpm_output <- data.frame(
    Gene_ID = rownames(normalized_cpm),
    normalized_cpm,
    check.names = FALSE
  )

  write.csv(
    normalized_cpm_output,
    fil(
      output_dir,
      paste0(tissue_name, "_normalized_CPM.csv")
    ),
    row.names = FALSE
  )

  # ----------------------------------------------------------
  # MDS plot
  # ---------------------------------------------------

  mds_file <- file.path(
    output_dir,
    paste0(tissue_name, "_MDS.png")
  )

  png(
    mds_file,
    width = 1800,
    height = 1500,
    res = 200
  )

  plotMDS(
    dge_filtered,
    labels = tissue_metadata$Fertility_Group,
    col = ifelse(
      tissue_metadata$Fertility_Group == "High fertility",
      "blue",
      "red"
    ),
    main = paste(
      "MDS:",
      tissue_name,
      "High vs Low Fertility"
    )
  )

  legend(
    "topright",
    legend = c("High fertility", "Low fertility"),
    col = ue", "red"),
    pch = 16
  )

  dev.off()

  # ----------------------------------------------------------
  # Candidate-gene s
  # ----------------------------------------------------------

  candidate_results <- data.frame(
    Candidate_Gene = candidate_symbols,
    Gene_ID = candidate_ids,
    Tissue = tissue_name,
    Passed_Filter = candidate_ids %in% rownames(dge_filtered),
    Mean_Normalized_CPM_High = NA_real_,
    Mean_Normalized_CLow = NA_real_,
    logFC_High_vs_Low = NA_real_,
    F = NA_real_,
    PValue = NA_real_,
    FDR = NA_real_,
    Detection_Status = NA_character_,
    stringsAsFactoALSE
  )

  for (i in seq_len(nrow(candidate_results))) {

    gene_id <- candidate_results$Gene_ID[i]

    if (gene_id %in% rownames(normalized_cpm)) {

      high_samples <- tissue_metadata$Sample[
        tissue_metadata$Fertility_Group == "High fertility"
      ]

      low_samples <- tissue_metadata$Sample[
        tissue_metadata$Fertility_Group == "Low fertility"
      ]

      candidate_results$Mean_Normalized_CPM_High[i] <-
        mean(normalized_cpm[gene_id, high_samples])

      candidate_results$Mean_Normalized_CPM_Low[i] <-
        mean(normalized_cpm[gene_id, low_samples])

    }

    if (gene_id %in% rownames(all_results)) {

      result_row <- all_results[
        all_results$Gene_Igene_id,
        ,
        drop = FALSE
      ]

      candidate_results$logFC_High_vs_Low[i] <-
        result_row$logFC

      candidate_results$F[i] <-
        result_row$F

      candidate_results$PValue[i] <-
   sult_row$PValue

      candidate_results$FDR[i] <-
        result_row$FDR

    }

    # --------------------------------------------------------
    # Detection status
    # --------------------------------------------------------

    if (!candidate_results$Passed_Filter[i]) {

      candidate_results$Detection_Status[i] <-
        "Not detectably expressed under filtering criterion"

    } else if (!is.na(candidate_results$FDR[i]) &&
                candidate_results$FDR[i] < 0.05) {

   idate_results$Detection_Status[i] <-
        "Differentially expressed"

    } 

      candidate_results$Detection_Status[i] <-
        "Expressed; no significant difference detected"
    }
  }

  candidate_file <- file.path(
    output_dir,
    paste0(
      tissue_name,
      "_seven_candidate_gene_results.csv"
    )
  )

  write.csv(
    candidate_results,
    candidate_file,
    row.names = FALSE
  )

  # ----------------------------------------------------------
  # Filtering QC
  # ----------------------------------------------------------

  filtering_qc <- data.frame(
    Gene_ID = rownames(count_matrix),
    Passed_Filter = keep
  )

  write.csv(
    filtering_qc,
    file.path(
      output_
      paste0(tissue_name, "_filtering_QC.csv")
    ),
    row.names = FALSE
  )

  return(
    list(
      tissue = tissue_name,
      samples =_metadata,
      dge = dge_filtered,
      design = design,
      fit = fit,
      results = all_results,
      candidate_results = candidate_results,
      logCPM = logCPM,
      normalized_CPM = normalized_cpm
    )
  )
}

# ------------------------------------------------------------
# 9. RUN THE TWO INDEPENT TISSUE ANALYSES
# ------------------------------------------------------------

endo_analysis <- run_tissue_analysis(
  "Endometrium"
)

corpus_luteum_analysis <- run_tissue_analysis(
  "Corpus_luteum"
)

# -----------------------------------------------------
# 10. COMBINED SEVEN-GENE × TWO-TISSUE SUMMARY
# ------------------------------------------------------------

combined_candidate_results <- rbind(
  endometrium_analysis$candidate_results,
  corpus_luteum_analysis$candidate_results
)

write.csv(
  combined_candidate_results,
  file.path(
    output_dir,
    "GSE74076_seven_candidate_genes_two_tissue_summa"
  ),
  row.names = FALSE
)

# -----------------------------------------------------
# 11. SOFTWARE INFORMATION
# ------------------------------------------------------------

capture.output(
  sessionInfo(),
  file = file.path(
    output_dir,
    "sessionInfo.txt"
  )
)

# ------------------------------------------------------------
# 12. ANALYSIS SUMMARY
# ------------------------------------------------------------

summary_lines <- c(
  "GSE74076 tissue-specific edgeR analysis completed.",
  "",
  "Separate analyses:",
  "Endometrium: High fertility vs Low fertility",
  "Corpus luHigh fertility vs Low fertility",
  "",
  "Filtering: filterByExpr applied independently within tissue.",
  "Normalisation: TMM.",
  "Dispersobust estimateDisp.",
  "Model: robust glmQLFit.",
  "Test: glmQLFTest.",
  "Multiple testing: Benjamini-Hochberg FDR within each tissue.",
  "No samples were automatically removed.",
  "",
  paste("Endometrium samples:", nrow(endometrium_analysis$samples)),
  paste("Corpus luteum samples:", nrow(corpus_luteum_analysis$samples)),
  paste("Endometrium genes tested:", nrow(endometrium_analysis$results)),
  pasCorpus luteum genes tested:", nrow(corpus_luteum_analysis$results)),
  "",
  paste("Output directory:", output_di
)

writeLines(
  summary_lines,
  file.path(
    output_dir,
    "analysis_summary.txt"
  )
)

cat("\n\n============================================\n")
cat("ANALYSIS COMPLETED SUCCESSFULLY\n")
cat("============================================\n")
cat("Output directory:\n", _dir, "\n")
cat("\nCandidate-gene summary:\n")
print(combined_candidate_results)
