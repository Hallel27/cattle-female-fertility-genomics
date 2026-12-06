#!/usr/bin/env Rscript

# Phase 7.7 — Reproducibility Environment Record
# Records the software environment used for network topology analysis.

project_dir <- path.expand(Sys.getenv("CATTLE_FERTILITY_PROJECT_DIR"))
if (!nzchar(Sys.getenv("CATTLE_FERTILITY_PROJECT_DIR"))) {
  stop("CATTLE_FERTILITY_PROJECT_DIR is not set.")
}
if (!dir.exists(project_dir)) {
  stop("CATTLE_FERTILITY_PROJECT_DIR does not identify an existing directory: ", project_dir)
}
project_dir <- normalizePath(project_dir, mustWork = TRUE)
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
