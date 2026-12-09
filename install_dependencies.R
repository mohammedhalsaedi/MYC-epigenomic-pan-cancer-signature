# SPDX-License-Identifier: MIT
# Copyright (c) 2026 Mohammed A H Alsaedi
# ==============================================================================
# Script  : install_dependencies.R
# Purpose : Install every CRAN and Bioconductor package used by the scripts in
#           this repository (Stage 1: 01-03; Stage 2: MYC_revised_pipeline_v2.R
#           and 04-08). Packages that are already installed are left as they are.
# Parameters: none. Needs R >= 4.3 and an internet connection.
# Inputs  : none
# Outputs : installed packages; a table of installed versions printed at the end
# Notes   : Stage 2 was run with R 4.6.0 and the package versions listed in
#           README.md (and in run_manifest.csv written by the pipeline). This script
#           installs the current Bioconductor release for your R version; exact
#           versions can differ.
# ==============================================================================

if (getRversion() < "4.3.0") stop("R >= 4.3 is required.")
set.seed(123)   # no random step here; set for consistency with the other scripts

cran_pkgs <- c(
  # Stage 2 pipeline and scripts 04-08
  "data.table", "ggplot2", "ggrepel", "patchwork", "pheatmap", "openxlsx",
  "survival", "pROC", "glmnet", "jsonlite", "httr", "matrixStats", "dplyr", "tidyr",
  "RColorBrewer", "msigdbr",
  # Stage 1 scripts 01-03
  "survminer", "gridExtra", "cowplot", "ggpubr", "tidyverse"
)
bioc_pkgs <- c(
  "limma", "edgeR", "DMRcate", "minfi", "GenomicRanges", "SummarizedExperiment",
  "IlluminaHumanMethylation450kanno.ilmn12.hg19", "TxDb.Hsapiens.UCSC.hg19.knownGene",
  "GenomicFeatures", "GenomeInfoDb", "org.Hs.eg.db", "AnnotationDbi", "IRanges",
  "S4Vectors", "TCGAbiolinks", "clusterProfiler", "enrichplot", "DOSE", "GSVA"
)

if (!requireNamespace("BiocManager", quietly = TRUE))
  install.packages("BiocManager", repos = "https://cloud.r-project.org")

all_pkgs <- unique(c(cran_pkgs, bioc_pkgs))
missing  <- all_pkgs[!vapply(all_pkgs, requireNamespace, logical(1), quietly = TRUE)]
if (length(missing)) {
  message("Installing: ", paste(missing, collapse = ", "))
  # BiocManager installs CRAN and Bioconductor packages from matching releases
  BiocManager::install(missing, ask = FALSE, update = FALSE)
} else {
  message("All packages are already installed.")
}

# Report what is now available
still_missing <- all_pkgs[!vapply(all_pkgs, requireNamespace, logical(1), quietly = TRUE)]
versions <- data.frame(
  package = all_pkgs,
  version = vapply(all_pkgs, function(p) if (p %in% still_missing) NA_character_ else as.character(utils::packageVersion(p)), character(1)),
  row.names = NULL
)
print(versions, row.names = FALSE)
if (length(still_missing)) warning("Not installed: ", paste(still_missing, collapse = ", "))

print(sessionInfo())
