#!/usr/bin/env Rscript

# Phase 7.7 — Reproducibility Environment Record
# Records the software environment used for network topology analysis.

project_dir <- path.expand(
  "~/Msc_Bioinformatics/notebooks/thesis/Phase4_Bioinformatics"
)

output_dir <- file.path(
  project_dir,
  "13_network_analysis/topology"
)

dir.create(
  output_dir,
  recursive = TRUE,
  showWarnings = FALSE
)

output_file <- file.path(
  output_dir,
  "network_topology_environment.txt"
)

sink(output_file)

cat("PHASE 7.7 NETWORK TOPOLOGY ENVIRONMENT\n")
cat("======================================\n\n")

cat("Date of environment capture:\n")
cat(as.character(Sys.time()), "\n\n")

cat("R version:\n")
cat(R.version.string, "\n\n")

cat("Platform:\n")
cat(R.version$platform, "\n\n")

cat("igraph version:\n")
if (requireNamespace("igraph", quietly = TRUE)) {
  cat(as.character(packageVersion("igraph")), "\n")
} else {
  cat("NOT INSTALLED\n")
}

cat("\nSelected dependency versions:\n")

for (pkg in c("cpp11", "rlang")) {
  if (requireNamespace(pkg, quietly = TRUE)) {
    cat(pkg, ":", as.character(packageVersion(pkg)), "\n")
  } else {
    cat(pkg, ": NOT INSTALLED\n")
  }
}

cat("\nSession information:\n")
print(sessionInfo())

sink()

cat("Environment record written to:\n")
cat(output_file, "\n")
