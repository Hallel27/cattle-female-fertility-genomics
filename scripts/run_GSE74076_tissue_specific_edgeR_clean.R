options(stringsAsFactors = FALSE)

suppressPackageStartupMessages(library(edgeR))

base_dir <- path.expand(Sys.getenv("CATTLE_FERTILITY_PROJECT_DIR"))
if (!nzchar(Sys.getenv("CATTLE_FERTILITY_PROJECT_DIR"))) {
  stop("CATTLE_FERTILITY_PROJECT_DIR is not set.")
}
if (!dir.exists(base_dir)) {
  stop("CATTLE_FERTILITY_PROJECT_DIR does not identify an existing directory: ", base_dir)
}
base_dir <- normalizePath(base_dir, mustWork = TRUE)
input_dir <- file.path(base_dir, "12_candidate_gene_characterization")
count_file <- file.path(input_dir, "GSE74076_full_count_matrix.csv")
metadata_file <- file.path(input_dir, "GSE74076_full_count_metadata.csv")
reconciliation_file <- file.path(input_dir, "GSE74076_candidate_gene_identifier_reconciliation.csv")
output_dir <- file.path(base_dir, "13_expression_tissue_specific_edgeR")


# Protect existing output: refuse to overwrite a non-empty directory.
if (dir.exists(output_dir)) {
  existing <- list.files(output_dir, recursive = TRUE, all.files = TRUE, no.. = TRUE)
  if (length(existing) > 0) stop("Output directory is not empty; refusing to overwrite.")
} else {
  dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
}


# Read source files.
counts_df <- read.csv(count_file, check.names = FALSE)
metadata <- read.csv(metadata_file, check.names = FALSE)
candidate_map <- read.csv(reconciliation_file, check.names = FALSE)


# Validate required columns.
if (!"Gene_ID" %in% names(counts_df)) stop("Count matrix lacks Gene_ID column.")
required_meta <- c("Sample", "Tissue", "Fertility_Group")
if (!all(required_meta %in% names(metadata))) stop("Metadata lacks required columns.")
required_candidate <- c("Candidate_Gene", "Current_Ensembl_Gene_ID")
if (!all(required_candidate %in% names(candidate_map))) stop("Candidate reconciliation file lacks required columns.")

# Validate IDs and data integrity.
if (anyDuplicated(counts_df$Gene_ID)) stop("Duplicated Gene_ID values in count matrix.")
if (anyDuplicated(metadata$Sample)) stop("Duplicated Sample IDs in metadata.")
if (anyDuplicated(candidate_map$Candidate_Gene)) stop("Duplicated candidate symbols in reconciliation file.")
if (anyNA(counts_df$Gene_ID) || any(counts_df$Gene_ID == "")) stop("Missing gene identifiers.")
if (anyNA(metadata$Sample) || any(metadata$Sample == "")) stop("Missing sample identifiers.")
if (anyNA(candidate_map$Current_Ensembl_Gene_ID) || any(candidate_map$Current_Ensembl_Gene_ID == "")) stop("Missing candidate IDs.")

count_samples <- setdiff(names(counts_df), "Gene_ID")
if (!setequal(metadata$Sample, count_samples)) stop("Count-matrix sample IDs do not match metadata sample IDs.")
metadata <- metadata[match(count_samples, metadata$Sample), , drop = FALSE]
if (!identical(metadata$Sample, count_samples)) stop("Sample alignment failed.")

candidate_ids <- candidate_map$Current_Ensembl_Gene_ID
candidate_symbols <- candidate_map$Candidate_Gene
names(candidate_ids) <- candidate_symbols

# Targeted AMH identifier reconciliation for this dataset:
# the current Ensembl ID is absent, while the documented historical ID is present.
amh_row <- which(candidate_map$Candidate_Gene == "AMH")
if (length(amh_row) == 1L && !(candidate_ids[amh_row] %in% counts_df$Gene_ID)) {
  historical_amh_id <- candidate_map$Historical_Ensembl_Gene_ID[amh_row]
  if (!is.na(historical_amh_id) && historical_amh_id %in% counts_df$Gene_ID) {
    candidate_ids[amh_row] <- historical_amh_id
    message("AMH resolved using dataset-confirmed historical Ensembl ID: ", historical_amh_id)
  }
}

missing_candidates <- setdiff(candidate_ids, counts_df$Gene_ID)
if (length(missing_candidates)) stop("Candidate gene IDs missing from count matrix: ", paste(missing_candidates, collapse = ", "))

# Construct and validate count matrix.
gene_ids <- counts_df$Gene_ID
count_matrix <- as.matrix(counts_df[, count_samples, drop = FALSE])
rownames(count_matrix) <- gene_ids
if (anyNA(count_matrix)) stop("Missing count values.")
if (any(count_matrix < 0)) stop("Negative counts detected.")
if (any(count_matrix != round(count_matrix))) stop("Non-integer count values detected.")
storage.mode(count_matrix) <- "integer"

expected_tissues <- c("Endometrium", "Corpus luteum")
expected_groups <- c("High fertility", "Low fertility")
if (!all(metadata$Tissue %in% expected_tissues)) stop("Unexpected tissue labels.")
if (!all(metadata$Fertility_Group %in% expected_groups)) stop("Unexpected fertility-group labels.")

sample_table <- table(metadata$Tissue, metadata$Fertility_Group)
print(sample_table)
expected_counts <- matrix(c(8, 6, 7, 5), nrow = 2, byrow = TRUE,
  dimnames = list(expected_tissues, expected_groups))
if (!all(sample_table[rownames(expected_counts), colnames(expected_counts)] == expected_counts)) {
  stop("Sample counts do not match expected counts (Endometrium 8/6; Corpus luteum 7/5).")
}
write.csv(as.data.frame.matrix(sample_table), file.path(output_dir, "sample_design_counts.csv"))


run_tissue_analysis <- function(tissue_name) {
  cat("\n--- Tissue: ", tissue_name, " ---\n", sep = "")
  tissue_metadata <- metadata[metadata$Tissue == tissue_name, , drop = FALSE]
  tissue_samples <- tissue_metadata$Sample
  tissue_counts <- count_matrix[, tissue_samples, drop = FALSE]
  tissue_metadata$Fertility_Group <- factor(tissue_metadata$Fertility_Group,
    levels = c("Low fertility", "High fertility"))

  dge <- DGEList(counts = tissue_counts, samples = tissue_metadata)
  design <- model.matrix(~ Fertility_Group, data = tissue_metadata)
  if (ncol(design) != 2L) stop("Unexpected model matrix for ", tissue_name)

  # Retain all-gene descriptive CPM separately for QC.
  keep <- filterByExpr(dge, design = design)
  if (!any(keep)) stop("No genes retained by filterByExpr for ", tissue_name)
  dge_descriptive <- calcNormFactors(dge, method = "TMM")
  descriptive_cpm <- cpm(dge_descriptive, log = FALSE, normalized.lib.sizes = TRUE)

  # Statistical workflow: filter, reset library sizes, then apply TMM.
  dge_filtered <- dge[keep, , keep.lib.sizes = FALSE]
  dge_filtered <- calcNormFactors(dge_filtered, method = "TMM")
  dge_filtered <- estimateDisp(dge_filtered, design, robust = TRUE)
  fit <- glmQLFit(dge_filtered, design, robust = TRUE)
  test <- glmQLFTest(fit, coef = 2L) # High fertility relative to Low fertility

  all_results <- topTags(test, n = Inf, sort.by = "PValue")$table
  all_results$Gene_ID <- rownames(all_results)
  all_results <- all_results[, c("Gene_ID", setdiff(names(all_results), "Gene_ID")), drop = FALSE]
  write.csv(all_results, file.path(output_dir, paste0(tissue_name, "_FertPlus_vs_FertMinus_all_genes.csv")), row.names = FALSE)

  logCPM <- cpm(dge_filtered, log = TRUE, prior.count = 2)
  logCPM_out <- data.frame(Gene_ID = rownames(logCPM), logCPM, check.names = FALSE)
  write.csv(logCPM_out, file.path(output_dir, paste0(tissue_name, "_TMM_log2CPM.csv")), row.names = FALSE)

  normalized_cpm_out <- data.frame(Gene_ID = rownames(descriptive_cpm), descriptive_cpm, check.names = FALSE)
  write.csv(normalized_cpm_out, file.path(output_dir, paste0(tissue_name, "_normalized_CPM.csv")), row.names = FALSE)


  # MDS is for visual inspection only; no samples are automatically removed.
  png(file.path(output_dir, paste0(tissue_name, "_MDS.png")), width = 1800, height = 1500, res = 200)
  plotMDS(dge_filtered, labels = tissue_metadata$Sample,
    col = ifelse(tissue_metadata$Fertility_Group == "High fertility", "blue", "red"),
    main = paste("MDS:", tissue_name))
  legend("topright", legend = c("High fertility", "Low fertility"), col = c("blue", "red"), pch = 16)
  dev.off()

  candidate_results <- data.frame(
    Candidate_Gene = candidate_symbols,
    Gene_ID = unname(candidate_ids),
    Tissue = tissue_name,
    Passed_Filter = unname(candidate_ids) %in% rownames(dge_filtered),
    Mean_Normalized_CPM_High = NA_real_,
    Mean_Normalized_CPM_Low = NA_real_,
    logFC_High_vs_Low = NA_real_, F = NA_real_, PValue = NA_real_, FDR = NA_real_,
    Detection_Status = NA_character_, check.names = FALSE
  )
  high_samples <- tissue_metadata$Sample[tissue_metadata$Fertility_Group == "High fertility"]
  low_samples <- tissue_metadata$Sample[tissue_metadata$Fertility_Group == "Low fertility"]

  for (i in seq_len(nrow(candidate_results))) {
    gid <- candidate_results$Gene_ID[i]
    candidate_results$Mean_Normalized_CPM_High[i] <- mean(descriptive_cpm[gid, high_samples])
    candidate_results$Mean_Normalized_CPM_Low[i] <- mean(descriptive_cpm[gid, low_samples])
    if (gid %in% rownames(all_results)) {
      rr <- all_results[match(gid, all_results$Gene_ID), , drop = FALSE]
      candidate_results$logFC_High_vs_Low[i] <- rr$logFC
      candidate_results$F[i] <- rr$F
      candidate_results$PValue[i] <- rr$PValue
      candidate_results$FDR[i] <- rr$FDR
    }
    if (!candidate_results$Passed_Filter[i]) {
      candidate_results$Detection_Status[i] <- "Not retained by expression filtering"
    } else if (!is.na(candidate_results$FDR[i]) && candidate_results$FDR[i] < 0.05) {
      candidate_results$Detection_Status[i] <- "Differentially expressed"
    } else {
      candidate_results$Detection_Status[i] <- "Expressed; no significant difference detected"
    }
  }
  write.csv(candidate_results, file.path(output_dir, paste0(tissue_name, "_seven_candidate_gene_results.csv")), row.names = FALSE)

  filtering_qc <- data.frame(Gene_ID = rownames(count_matrix), Passed_Filter = keep)
  write.csv(filtering_qc, file.path(output_dir, paste0(tissue_name, "_filtering_QC.csv")), row.names = FALSE)


  list(tissue = tissue_name, samples = tissue_metadata, results = all_results, candidates = candidate_results)
}


endometrium_analysis <- run_tissue_analysis("Endometrium")
corpus_luteum_analysis <- run_tissue_analysis("Corpus luteum")
combined_candidates <- rbind(endometrium_analysis$candidates, corpus_luteum_analysis$candidates)
write.csv(combined_candidates, file.path(output_dir, "GSE74076_seven_candidate_genes_two_tissue_summary.csv"), row.names = FALSE)
capture.output(sessionInfo(), file = file.path(output_dir, "sessionInfo.txt"))
summary_lines <- c(
  "GSE74076 tissue-specific edgeR analysis completed.",
  "Endometrium: High fertility vs Low fertility",
  "Corpus luteum: High fertility vs Low fertility",
  "Filtering: filterByExpr independently within tissue; Normalisation: TMM; robust estimateDisp; robust glmQLFit; glmQLFTest.",
  "BH FDR is calculated across all tested genes within each tissue.",
  "MDS plots are for inspection; no samples were automatically removed.",
  paste("Endometrium samples:", nrow(endometrium_analysis$samples)),
  paste("Corpus luteum samples:", nrow(corpus_luteum_analysis$samples)),
  paste("Endometrium genes tested:", nrow(endometrium_analysis$results)),
  paste("Corpus luteum genes tested:", nrow(corpus_luteum_analysis$results)),
  paste("Output directory:", output_dir)
)
writeLines(summary_lines, file.path(output_dir, "analysis_summary.txt"))
cat("\nANALYSIS COMPLETED SUCCESSFULLY\nOutput directory: ", output_dir, "\n", sep = "")
print(combined_candidates)
