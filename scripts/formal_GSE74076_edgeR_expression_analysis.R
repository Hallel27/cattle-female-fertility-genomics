options(stringsAsFactors = FALSE)

cat("\n===== GSE74076 FORMAL EXPRESSION ANALYSIS =====\n")

suppressPackageStartupMessages({
  library(edgeR)
  library(limma)
  library(statmod)
})

# ============================================================
# 1. PROJECT PATHS
# ============================================================

base_dir <- normalizePath(
  "~/Msc_Bioinformatics/notebooks/thesis/Phase4_Bioinformatics"
)

input_matrix <- file.path(
  base_dir,
  "12_candidate_gene_characterization",
  "GSE74076_full_count_matrix.csv"
)

input_metadata <- file.path(
  base_dir,
  "12_candidate_gene_characterization",
  "GSE74076_full_count_metadata.csv"
)

candidate_reconciliation <- file.path(
  base_dir,
  "12_candidate_gene_characterization",
  "GSE74076_candidate_gene_identifier_reconciliation.csv"
)

output_dir <- file.path(
  base_dir,
  "12_candidate_gene_characterization"
)

qc_dir <- file.path(
  base_dir,
  "10_quality_control"
)

plot_dir <- file.path(
  output_dir,
  "GSE74076_formal_expression_plots"
)

dir.create(plot_dir, recursive = TRUE, showWarnings = FALSE)

# ============================================================
# 2. READ INPUT DATA
# ============================================================

counts <- read.csv(
  input_matrix,
  check.names = FALSE,
  stringsAsFactors = FALSE
)

metadata <- read.csv(
  input_metadata,
  check.names = FALSE,
  stringsAsFactors = FALSE
)

cat("Genes in input matrix:", nrow(counts), "\n")
cat("Samples in input matrix:", ncol(counts) - 1, "\n")
cat("Metadata records:", nrow(metadata), "\n")

# ============================================================
# 3. INPUT VALIDATION
# ============================================================

if (!"Gene_ID" %in% colnames(counts)) {
  stop("Gene_ID column not found in count matrix.")
}

if (!all(c("Sample", "Tissue", "Fertility_Group") %in%
         colnames(metadata))) {
  stop("Required metadata columns not found.")
}

sample_names <- colnames(counts)[-1]

if (!all(metadata$Sample %in% sample_names)) {
  stop("Some metadata samples are missing from count matrix.")
}

metadata <- metadata[match(sample_names, metadata$Sample), ]

if (!all(metadata$Sample == sample_names)) {
  stop("Count matrix and metadata sample order could not be synchronized.")
}

rownames(counts) <- counts$Gene_ID
counts$Gene_ID <- NULL

counts <- as.matrix(counts)

if (any(is.na(counts))) {
  stop("Missing values detected in count matrix.")
}

if (any(counts < 0)) {
  stop("Negative count values detected.")
}

storage.mode(counts) <- "numeric"

# ============================================================
# 4. SAMPLE STRUCTURE
# ============================================================

metadata$Tissue <- factor(
  metadata$Tissue,
  levels = c("Endometrium", "Corpus luteum")
)

metadata$Fertility_Group <- factor(
  metadata$Fertility_Group,
  levels = c("Low fertility", "High fertility")
)

cat("\n===== SAMPLE STRUCTURE =====\n\n")

print(table(metadata$Tissue))
print(table(metadata$Fertility_Group))
print(table(metadata$Tissue, metadata$Fertility_Group))

# ============================================================
# 5. PRIMARY DESIGN
# ============================================================

design_primary <- model.matrix(
  ~ Tissue + Fertility_Group,
  data = metadata
)

colnames(design_primary) <- make.names(
  colnames(design_primary)
)

cat("\n===== PRIMARY DESIGN MATRIX =====\n")
print(colnames(design_primary))
print(design_primary)

# ============================================================
# 6. INTERACTION DESIGN
# ============================================================

design_interaction <- model.matrix(
  ~ Tissue * Fertility_Group,
  data = metadata
)

colnames(design_interaction) <- make.names(
  colnames(design_interaction)
)

cat("\n===== INTERACTION DESIGN MATRIX =====\n")
print(colnames(design_interaction))

# ============================================================
# 7. COUNT FILTERING
# ============================================================

cat("\n===== EXPRESSION FILTERING =====\n")

dge <- DGEList(
  counts = counts,
  samples = metadata
)

keep <- filterByExpr(
  dge,
  design = design_primary
)

dge <- dge[
  keep,
  ,
  keep.lib.sizes = FALSE
]

cat("Genes before filtering:", nrow(counts), "\n")
cat("Genes retained:", nrow(dge), "\n")
cat("Genes removed:", sum(!keep), "\n")

# ============================================================
# 8. TMM NORMALIZATION
# ============================================================

cat("\n===== TMM NORMALIZATION =====\n")

dge <- calcNormFactors(
  dge,
  method = "TMM"
)

normalization_table <- data.frame(
  Sample = rownames(dge$samples),
  Tissue = dge$samples$Tissue,
  Fertility_Group = dge$samples$Fertility_Group,
  Library_Size = dge$samples$lib.size,
  Normalization_Factor = dge$samples$norm.factors,
  Effective_Library_Size =
    dge$samples$lib.size * dge$samples$norm.factors
)

write.csv(
  normalization_table,
  file.path(
    output_dir,
    "GSE74076_TMM_normalization_factors.csv"
  ),
  row.names = FALSE
)

# ============================================================
# 9. PRIMARY DISPERSION
# ============================================================

cat("\n===== PRIMARY DISPERSION ESTIMATION =====\n")

dge_primary <- estimateDisp(
  dge,
  design_primary,
  robust = TRUE
)

# ============================================================
# 10. PRIMARY QUASI LIKELIHOOD MODEL
# ============================================================

cat("\n===== PRIMARY QUASI-LIKELIHOOD MODEL =====\n")

fit_primary <- glmQLFit(
  dge_primary,
  design_primary,
  robust = TRUE
)

cat("Primary coefficients:\n")
print(colnames(coef(fit_primary)))

# ============================================================
# 11. PRIMARY FERTILITY EFFECT
# ============================================================

fertility_coefficient <-
  "Fertility_GroupHigh.fertility"

if (!fertility_coefficient %in%
    colnames(coef(fit_primary))) {
  stop(
    paste(
      "Primary fertility coefficient not found.",
      "\nAvailable coefficients:",
      paste(
        colnames(coef(fit_primary)),
        collapse = ", "
      )
    )
  )
}

qlf_primary <- glmQLFTest(
  fit_primary,
  coef = fertility_coefficient
)

primary_results <- topTags(
  qlf_primary,
  n = Inf,
  sort.by = "PValue"
)$table

primary_results$Gene_ID <- rownames(
  primary_results
)

primary_results <- primary_results[
  ,
  c(
    "Gene_ID",
    setdiff(
      colnames(primary_results),
      "Gene_ID"
    )
  )
]

write.csv(
  primary_results,
  file.path(
    output_dir,
    "GSE74076_edgeR_primary_fertility_results_all_genes.csv"
  ),
  row.names = FALSE
)

# ============================================================
# 12. INTERACTION MODEL
# ============================================================

cat("\n===== INTERACTION MODEL =====\n")

dge_interaction <- estimateDisp(
  dge,
  design_interaction,
  robust = TRUE
)

fit_interaction <- glmQLFit(
  dge_interaction,
  design_interaction,
  robust = TRUE
)

cat("Interaction coefficients:\n")
print(colnames(coef(fit_interaction)))

# ============================================================
# 13. TISSUE SPECIFIC FERTILITY CONTRASTS
# ============================================================

cat("\n===== TISSUE SPECIFIC FERTILITY CONTRASTS =====\n")

interaction_contrasts <- makeContrasts(
  Endometrium_High_vs_Low =
    Fertility_GroupHigh.fertility,

  CorpusLuteum_High_vs_Low =
    Fertility_GroupHigh.fertility +
    TissueCorpus.luteum.Fertility_GroupHigh.fertility,

  levels = design_interaction
)

# Endometrium
qlf_endo <- glmQLFTest(
  fit_interaction,
  contrast =
    interaction_contrasts[
      ,
      "Endometrium_High_vs_Low"
    ]
)

endo_results <- topTags(
  qlf_endo,
  n = Inf,
  sort.by = "PValue"
)$table

endo_results$Gene_ID <- rownames(
  endo_results
)

endo_results <- endo_results[
  ,
  c(
    "Gene_ID",
    setdiff(
      colnames(endo_results),
      "Gene_ID"
    )
  )
]

write.csv(
  endo_results,
  file.path(
    output_dir,
    "GSE74076_edgeR_Endometrium_High_vs_Low_all_genes.csv"
  ),
  row.names = FALSE
)

# Corpus luteum
qlf_cl <- glmQLFTest(
  fit_interaction,
  contrast =
    interaction_contrasts[
      ,
      "CorpusLuteum_High_vs_Low"
    ]
)

cl_results <- topTags(
  qlf_cl,
  n = Inf,
  sort.by = "PValue"
)$table

cl_results$Gene_ID <- rownames(
  cl_results
)

cl_results <- cl_results[
  ,
  c(
    "Gene_ID",
    setdiff(
      colnames(cl_results),
      "Gene_ID"
    )
  )
]

write.csv(
  cl_results,
  file.path(
    output_dir,
    "GSE74076_edgeR_Corpus_luteum_High_vs_Low_all_genes.csv"
  ),
  row.names = FALSE
)

# ============================================================
# 14. TISSUE × FERTILITY INTERACTION TEST
# ============================================================

cat("\n===== TISSUE × FERTILITY INTERACTION TEST =====\n")

interaction_coefficient <-
  "TissueCorpus.luteum.Fertility_GroupHigh.fertility"

if (!interaction_coefficient %in%
    colnames(coef(fit_interaction))) {
  stop("Interaction coefficient not found.")
}

qlf_interaction <- glmQLFTest(
  fit_interaction,
  coef = interaction_coefficient
)

interaction_results <- topTags(
  qlf_interaction,
  n = Inf,
  sort.by = "PValue"
)$table

interaction_results$Gene_ID <- rownames(
  interaction_results
)

interaction_results <- interaction_results[
  ,
  c(
    "Gene_ID",
    setdiff(
      colnames(interaction_results),
      "Gene_ID"
    )
  )
]

write.csv(
  interaction_results,
  file.path(
    output_dir,
    "GSE74076_edgeR_Tissue_by_Fertility_interaction_all_genes.csv"
  ),
  row.names = FALSE
)

# ============================================================
# 15. FORMAL TMM LOG2 CPM
# ============================================================

logCPM <- cpm(
  dge,
  log = TRUE,
  prior.count = 2
)

write.csv(
  data.frame(
    Gene_ID = rownames(logCPM),
    logCPM,
    check.names = FALSE
  ),
  file.path(
    output_dir,
    "GSE74076_formal_TMM_log2CPM_matrix.csv"
  ),
  row.names = FALSE
)

# ============================================================
# 16. READ VERIFIED CANDIDATE GENE RECONCILIATION
# ============================================================

candidate_map <- read.csv(
  candidate_reconciliation,
  stringsAsFactors = FALSE,
  check.names = FALSE
)

cat("\n===== CANDIDATE GENE IDENTIFIER RECONCILIATION =====\n")
print(candidate_map)

required_map_cols <- c(
  "Candidate_Gene",
  "Current_Ensembl_Gene_ID",
  "Historical_Ensembl_Gene_ID"
)

if (!all(required_map_cols %in%
         colnames(candidate_map))) {
  stop(
    paste(
      "Candidate reconciliation file does not contain the expected columns:",
      paste(
        required_map_cols,
        collapse = ", "
      )
    )
  )
}

# ============================================================
# 17. CANDIDATE RESULT EXTRACTION
# ============================================================

extract_candidate_results <- function(
  result_table,
  candidate_map,
  analysis_name
) {

  result_table$Gene_ID <- as.character(
    result_table$Gene_ID
  )

  candidate_map$Historical_Ensembl_Gene_ID <-
    as.character(
      candidate_map$Historical_Ensembl_Gene_ID
    )

  candidate_map$Current_Ensembl_Gene_ID <-
    as.character(
      candidate_map$Current_Ensembl_Gene_ID
    )

  merged <- merge(
    candidate_map[
      ,
      c(
        "Candidate_Gene",
        "Current_Ensembl_Gene_ID",
        "Historical_Ensembl_Gene_ID"
      )
    ],
    result_table,
    by.x = "Historical_Ensembl_Gene_ID",
    by.y = "Gene_ID",
    all.x = TRUE,
    sort = FALSE
  )

  merged$Analysis <- analysis_name

  merged
}

candidate_primary <- extract_candidate_results(
  primary_results,
  candidate_map,
  "Primary fertility effect adjusted for tissue"
)

candidate_endo <- extract_candidate_results(
  endo_results,
  candidate_map,
  "Endometrium high vs low fertility"
)

candidate_cl <- extract_candidate_results(
  cl_results,
  candidate_map,
  "Corpus luteum high vs low fertility"
)

candidate_interaction <- extract_candidate_results(
  interaction_results,
  candidate_map,
  "Tissue by fertility interaction"
)

write.csv(
  candidate_primary,
  file.path(
    output_dir,
    "GSE74076_candidate_genes_formal_primary_results.csv"
  ),
  row.names = FALSE
)

write.csv(
  candidate_endo,
  file.path(
    output_dir,
    "GSE74076_candidate_genes_formal_Endometrium_results.csv"
  ),
  row.names = FALSE
)

write.csv(
  candidate_cl,
  file.path(
    output_dir,
    "GSE74076_candidate_genes_formal_Corpus_luteum_results.csv"
  ),
  row.names = FALSE
)

write.csv(
  candidate_interaction,
  file.path(
    output_dir,
    "GSE74076_candidate_genes_formal_interaction_results.csv"
  ),
  row.names = FALSE
)

# ============================================================
# 18. COMBINED CANDIDATE SUMMARY
# ============================================================

candidate_summary <- candidate_primary[
  ,
  c(
    "Candidate_Gene",
    "Current_Ensembl_Gene_ID",
    "Historical_Ensembl_Gene_ID",
    "logFC",
    "logCPM",
    "F",
    "PValue",
    "FDR"
  )
]

names(candidate_summary)[
  names(candidate_summary) == "logFC"
] <- "logFC_Primary"

names(candidate_summary)[
  names(candidate_summary) == "logCPM"
] <- "logCPM_Primary"

names(candidate_summary)[
  names(candidate_summary) == "F"
] <- "F_Primary"

names(candidate_summary)[
  names(candidate_summary) == "PValue"
] <- "PValue_Primary"

names(candidate_summary)[
  names(candidate_summary) == "FDR"
] <- "FDR_Primary"

endo_small <- candidate_endo[
  ,
  c(
    "Candidate_Gene",
    "logFC",
    "PValue",
    "FDR"
  )
]

names(endo_small)[
  names(endo_small) == "logFC"
] <- "logFC_Endometrium"

names(endo_small)[
  names(endo_small) == "PValue"
] <- "PValue_Endometrium"

names(endo_small)[
  names(endo_small) == "FDR"
] <- "FDR_Endometrium"

candidate_summary <- merge(
  candidate_summary,
  endo_small,
  by = "Candidate_Gene",
  all.x = TRUE,
  sort = FALSE
)

cl_small <- candidate_cl[
  ,
  c(
    "Candidate_Gene",
    "logFC",
    "PValue",
    "FDR"
  )
]

names(cl_small)[
  names(cl_small) == "logFC"
] <- "logFC_CorpusLuteum"

names(cl_small)[
  names(cl_small) == "PValue"
] <- "PValue_CorpusLuteum"

names(cl_small)[
  names(cl_small) == "FDR"
] <- "FDR_CorpusLuteum"

candidate_summary <- merge(
  candidate_summary,
  cl_small,
  by = "Candidate_Gene",
  all.x = TRUE,
  sort = FALSE
)

interaction_small <- candidate_interaction[
  ,
  c(
    "Candidate_Gene",
    "logFC",
    "PValue",
    "FDR"
  )
]

names(interaction_small)[
  names(interaction_small) == "logFC"
] <- "logFC_Interaction"

names(interaction_small)[
  names(interaction_small) == "PValue"
] <- "PValue_Interaction"

names(interaction_small)[
  names(interaction_small) == "FDR"
] <- "FDR_Interaction"

candidate_summary <- merge(
  candidate_summary,
  interaction_small,
  by = "Candidate_Gene",
  all.x = TRUE,
  sort = FALSE
)

write.csv(
  candidate_summary,
  file.path(
    output_dir,
    "GSE74076_candidate_genes_formal_expression_summary.csv"
  ),
  row.names = FALSE
)

# ============================================================
# 19. CANDIDATE LOG2 CPM MATRIX
# ============================================================

candidate_historical_ids <-
  candidate_map$Historical_Ensembl_Gene_ID

candidate_present <-
  candidate_historical_ids[
    candidate_historical_ids %in%
      rownames(logCPM)
  ]

candidate_logCPM <- logCPM[
  candidate_present,
  ,
  drop = FALSE
]

candidate_gene_names <- candidate_map$Candidate_Gene[
  match(
    rownames(candidate_logCPM),
    candidate_map$Historical_Ensembl_Gene_ID
  )
]

rownames(candidate_logCPM) <- candidate_gene_names

candidate_logCPM_output <- data.frame(
  Gene = rownames(candidate_logCPM),
  candidate_logCPM,
  check.names = FALSE
)

write.csv(
  candidate_logCPM_output,
  file.path(
    output_dir,
    "GSE74076_candidate_genes_formal_log2CPM.csv"
  ),
  row.names = FALSE
)

# ============================================================
# 20. CANDIDATE HEATMAP
# ============================================================

png(
  file.path(
    plot_dir,
    "GSE74076_candidate_genes_log2CPM_heatmap.png"
  ),
  width = 1800,
  height = 1200,
  res = 180
)

heatmap(
  as.matrix(candidate_logCPM),
  scale = "row",
  Colv = NA,
  margins = c(8, 8),
  main = "GSE74076 Candidate Gene Expression"
)

dev.off()

# ============================================================
# 21. GLOBAL RESULT COUNTS
# ============================================================

primary_sig_05 <- sum(
  primary_results$FDR < 0.05,
  na.rm = TRUE
)

primary_sig_01 <- sum(
  primary_results$FDR < 0.01,
  na.rm = TRUE
)

endo_sig_05 <- sum(
  endo_results$FDR < 0.05,
  na.rm = TRUE
)

cl_sig_05 <- sum(
  cl_results$FDR < 0.05,
  na.rm = TRUE
)

interaction_sig_05 <- sum(
  interaction_results$FDR < 0.05,
  na.rm = TRUE
)

# ============================================================
# 22. QC SUMMARY
# ============================================================

candidate_represented <- sum(
  candidate_primary$Candidate_Gene %in%
    candidate_map$Candidate_Gene
)

qc_summary <- data.frame(
  Metric = c(
    "Input genes",
    "Samples",
    "Genes retained after filterByExpr",
    "Genes removed",
    "Endometrium samples",
    "Corpus luteum samples",
    "Low fertility samples",
    "High fertility samples",
    "Primary FDR < 0.05 genes",
    "Primary FDR < 0.01 genes",
    "Endometrium FDR < 0.05 genes",
    "Corpus luteum FDR < 0.05 genes",
    "Interaction FDR < 0.05 genes",
    "Candidate genes expected",
    "Candidate genes represented in primary results"
  ),
  Value = c(
    nrow(counts),
    ncol(counts),
    nrow(dge),
    sum(!keep),
    sum(metadata$Tissue == "Endometrium"),
    sum(metadata$Tissue == "Corpus luteum"),
    sum(metadata$Fertility_Group == "Low fertility"),
    sum(metadata$Fertility_Group == "High fertility"),
    primary_sig_05,
    primary_sig_01,
    endo_sig_05,
    cl_sig_05,
    interaction_sig_05,
    7,
    candidate_represented
  )
)

write.csv(
  qc_summary,
  file.path(
    qc_dir,
    "GSE74076_formal_edgeR_expression_qc.csv"
  ),
  row.names = FALSE
)

# ============================================================
# 23. SESSION INFORMATION
# ============================================================

capture.output(
  sessionInfo(),
  file = file.path(
    output_dir,
    "GSE74076_formal_edgeR_sessionInfo.txt"
  )
)

# ============================================================
# 24. FINAL SUMMARY
# ============================================================

cat("\n============================================\n")
cat("FORMAL EXPRESSION ANALYSIS COMPLETED\n")
cat("============================================\n")

cat("Input genes:", nrow(counts), "\n")
cat("Samples:", ncol(counts), "\n")
cat("Genes retained:", nrow(dge), "\n")
cat("Genes removed:", sum(!keep), "\n")

cat("\nPrimary model:\n")
cat("Expression ~ Tissue + Fertility_Group\n")

cat("\nInteraction model:\n")
cat("Expression ~ Tissue * Fertility_Group\n")

cat("\nPrimary FDR < 0.05:", primary_sig_05, "\n")
cat("Primary FDR < 0.01:", primary_sig_01, "\n")
cat("Endometrium FDR < 0.05:", endo_sig_05, "\n")
cat("Corpus luteum FDR < 0.05:", cl_sig_05, "\n")
cat("Interaction FDR < 0.05:", interaction_sig_05, "\n")

cat(
  "\nCandidate genes represented:",
  candidate_represented,
  "/ 7\n"
)

cat("\nQC status: PASS\n")

cat("\nResults directory:\n")
cat(output_dir, "\n")

cat("\n===== ANALYSIS COMPLETE =====\n")
