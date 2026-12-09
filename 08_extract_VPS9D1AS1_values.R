#!/usr/bin/env Rscript
# SPDX-License-Identifier: MIT
# Copyright (c) 2026 Mohammed A H Alsaedi
# =============================================================================
# Script  : 08_extract_VPS9D1AS1_values.R
#
# PURPOSE
#   Utility. Locate and export every value the Stage 2 pipeline has already
#   written to disk for VPS9D1-AS1 (and the sense gene VPS9D1), and report which
#   evidence layers have at least one table. It computes no new statistics:
#   it only reads existing result tables and writes to VPS9D1AS1_extraction/.
#
# PARAMETERS
#   results_dir  results folder of MYC_revised_pipeline_v2.R (results_v2/); if NULL,
#                taken from the first command-line argument, then from out_dir in
#                run_manifest.csv, then asked for interactively
#   depmap_dir   folder holding DepMap CRISPRGeneEffect.csv (second command-line
#                argument); NULL skips the DepMap library check
#   gene, partner, max_mb (largest table scanned, MB)
#
# USAGE
#   Rscript 08_extract_VPS9D1AS1_values.R results_v2 [path/to/DepMap]
#
# OUTPUTS  (<results_dir>/VPS9D1AS1_extraction/)
#   hits__<table>.csv           rows mentioning the gene in each result table
#   extraction_index.csv        every table scanned, with hit counts
#   evidence_layers_present.csv which evidence layers have a table
#   depmap_library_check.csv    whether the genes are columns of CRISPRGeneEffect.csv
#   sessionInfo_08.txt
# =============================================================================

suppressPackageStartupMessages(library(data.table))
set.seed(123)

# ---- parameters -------------------------------------------------------------
# Option 1: Set the folder path directly (e.g. "C:/path/to/results" or "/path/to/results")
# Option 2: Leave NULL to auto-read 'out_dir' from run_manifest.csv or pick interactively
results_dir <- NULL
depmap_dir  <- NULL   # <- SET folder holding CRISPRGeneEffect.csv, or leave NULL to skip
gene        <- "VPS9D1-AS1"
partner     <- "VPS9D1"
max_mb      <- 300

# ---- resolve results_dir automatically if left NULL -------------------------
args <- commandArgs(trailingOnly = TRUE)
if (is.null(results_dir) && length(args) >= 1 && nzchar(args[1])) {
  results_dir <- args[1]
}
if (is.null(depmap_dir) && length(args) >= 2 && nzchar(args[2])) {
  depmap_dir <- args[2]
}

if (is.null(results_dir)) {
  manifest_candidates <- c(
    "run_manifest.csv",
    list.files(".", pattern = "^run_manifest\\.csv$", recursive = TRUE, full.names = TRUE)
  )
  manifest_candidates <- unique(manifest_candidates[file.exists(manifest_candidates)])
  if (length(manifest_candidates) >= 1) {
    mf <- tryCatch(fread(manifest_candidates[1], showProgress = FALSE), error = function(e) NULL)
    if (!is.null(mf) && nrow(mf) > 0) {
      if ("out_dir" %in% names(mf)) {
        results_dir <- as.character(mf$out_dir[1])
      } else if (ncol(mf) >= 2) {
        hit_row <- which(tolower(as.character(mf[[1]])) == "out_dir")
        if (length(hit_row) >= 1) results_dir <- as.character(mf[[2]][hit_row[1]])
      }
    }
  }
}

if (is.null(results_dir) && interactive()) {
  if (requireNamespace("rstudioapi", quietly = TRUE) && rstudioapi::isAvailable()) {
    results_dir <- rstudioapi::selectDirectory(caption = "Select pipeline results_dir")
  } else if (.Platform$OS.type == "windows") {
    results_dir <- utils::choose.dir(caption = "Select pipeline results_dir")
  } else {
    results_dir <- trimws(readline("Enter path to results_dir: "))
  }
}

if (is.null(results_dir) || is.na(results_dir) || !nzchar(results_dir) || !dir.exists(results_dir)) {
  stop(
    "Invalid or unset 'results_dir'. Set results_dir <- \"/your/actual/path\" ",
    "(see 'out_dir' in run_manifest.csv) or pass it as a CLI argument.",
    call. = FALSE
  )
}

results_dir <- normalizePath(results_dir, winslash = "/", mustWork = TRUE)
out_dir <- file.path(results_dir, "VPS9D1AS1_extraction")
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

# ---- 1. scan every delimited table for the gene -----------------------------
files <- list.files(results_dir, pattern = "\\.(csv|tsv|txt)(\\.gz)?$",
                    recursive = TRUE, full.names = TRUE)
files <- normalizePath(files, winslash = "/", mustWork = FALSE)
files <- files[!grepl("/VPS9D1AS1_extraction/", files, fixed = TRUE)]

if (length(files) == 0L) {
  stop("No .csv, .tsv, or .txt files found under: ", results_dir, call. = FALSE)
}

scan_one <- function(f) {
  sz_mb <- file.size(f) / 1e6
  if (isTRUE(sz_mb > max_mb)) {
    return(data.table(file = f, status = "skipped (size)", n_hit = NA_integer_,
                      gene_as_column = "", first_columns = ""))
  }
  dt <- tryCatch(fread(f, showProgress = FALSE), error = function(e) NULL)
  if (is.null(dt) || !nrow(dt)) {
    return(data.table(file = f, status = "unreadable or empty", n_hit = NA_integer_,
                      gene_as_column = "", first_columns = ""))
  }
  chr <- names(dt)[vapply(dt, is.character, logical(1))]
  hit <- rep(FALSE, nrow(dt))
  for (j in chr) {
    vals <- dt[[j]]
    hit <- hit | (vals %in% c(gene, partner)) | grepl(gene, vals, fixed = TRUE)
  }
  hit[is.na(hit)] <- FALSE
  as_col <- intersect(c(gene, partner), names(dt))
  if (any(hit)) {
    rel <- sub("^/+", "", sub(results_dir, "", f, fixed = TRUE))
    tag <- gsub("[/\\\\]", "_", sub("\\.(csv|tsv|txt)(\\.gz)?$", "", rel, ignore.case = TRUE))
    fwrite(dt[hit], file.path(out_dir, paste0("hits__", tag, ".csv")))
  }
  data.table(file = f, status = "ok", n_hit = sum(hit),
             gene_as_column = paste(as_col, collapse = ";"),
             first_columns = paste(head(names(dt), 12), collapse = ","))
}

idx <- rbindlist(lapply(files, scan_one), fill = TRUE)
fwrite(idx, file.path(out_dir, "extraction_index.csv"))

cat("\nResults dir:", results_dir, "\n")
cat("Files scanned:", nrow(idx), "| with rows for", gene, ":", sum(idx$n_hit > 0, na.rm = TRUE), "\n")
cat("Skipped for size:\n")
print(idx[status == "skipped (size)", file])

cat("\nFiles with hits:\n")
hits_summary <- idx[(!is.na(n_hit) & n_hit > 0) | (!is.na(gene_as_column) & nzchar(gene_as_column)),
                    .(file = sub("^/+", "", sub(results_dir, "", file, fixed = TRUE)),
                      n_hit, gene_as_column)]
print(hits_summary, nrows = 200)

# ---- 2. show the key columns of every hit table -----------------------------
key_pat <- paste0("^(cancer|spec|gene|symbol|logFC|adj|region_class|dmr_id|chr|start|end|",
                  "no\\.cpgs|meandiff|maxdiff|Stouffer|min_smoothed|rho|p_adj|q_|pct_gain|",
                  "HR|AUC|logrank|cox|N$|events)")
hit_files <- list.files(out_dir, pattern = "^hits__", full.names = TRUE)
for (f in hit_files) {
  h <- fread(f, showProgress = FALSE)
  cat("\n====", basename(f), "(", nrow(h), "rows )\n")
  keep <- grep(key_pat, names(h), value = TRUE, ignore.case = TRUE)
  if (length(keep)) print(head(h[, .SD, .SDcols = keep], 15)) else print(head(h, 5))
}

# ---- 3. checklist: which evidence layers have at least one table ------------
layers <- c(expression_logFC     = "logFC",
            DMR_statistics       = "meandiff",
            region_class         = "region_class",
            methylation_coupling = "rho_adj",
            copy_number          = "pct_gain|rho_CN|rho_beta_CN",
            survival             = "^HR|logrank",
            ROC                  = "^AUC")
have <- vapply(layers, function(p) {
  any(vapply(hit_files, function(f) {
    any(grepl(p, names(fread(f, nrows = 0, showProgress = FALSE)), ignore.case = TRUE))
  }, logical(1)))
}, logical(1))

cat("\nEvidence layers with at least one", gene, "table:\n")
layer_tab <- data.table(layer = names(layers), column_pattern = unname(layers), present = unname(have))
print(layer_tab)
fwrite(layer_tab, file.path(out_dir, "evidence_layers_present.csv"))

# ---- 4. DepMap: is each gene a column of the CRISPR gene-effect matrix? -----
# (same check as Section 8 of 06_final_genes_PVT1_VPS9D1AS1_downstream.R)
if (!is.null(depmap_dir) && file.exists(file.path(depmap_dir, "CRISPRGeneEffect.csv"))) {
  hdr <- names(fread(file.path(depmap_dir, "CRISPRGeneEffect.csv"), nrows = 0))
  sym <- sub(" \\(.*\\)$", "", hdr)            # "SYMBOL (EntrezID)" -> "SYMBOL"
  lib <- data.table(gene = c(gene, partner), column_in_CRISPRGeneEffect = c(gene, partner) %in% sym)
  cat("\nDepMap CRISPR library check:\n"); print(lib)
  fwrite(lib, file.path(out_dir, "depmap_library_check.csv"))
} else {
  cat("\nDepMap check skipped (depmap_dir not set or CRISPRGeneEffect.csv not found).\n")
}

writeLines(capture.output(sessionInfo()), file.path(out_dir, "sessionInfo_08.txt"))
print(sessionInfo())
