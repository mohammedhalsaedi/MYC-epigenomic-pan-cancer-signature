# SPDX-License-Identifier: MIT
# Copyright (c) 2026 Mohammed A H Alsaedi
# ==============================================================================
# Script  : MYC_revised_pipeline_v2.R   (revision pipeline, "v2")
# Study   : MYC-associated hypomethylation / up-regulation signature in TCGA
#           BRCA, LIHC and COAD (+ DepMap follow-up)
#
# PURPOSE
#   One reproducible script, from raw GDC downloads to publication tables and
#   figures, that addresses the reviewers' methodological comments and compares
#   the ORIGINAL pipeline (v1: log2(count+1), raw-count proliferation score, no
#   purity effect) with the REVISED pipeline (v2) -- with and without
#   proliferation adjustment -- at every step.
#   In the article this is the Stage 2 pipeline: it runs all 14 specifications
#   (L0_legacy ... P_CNadj and the S_* sensitivity runs) and writes most of the
#   Supplementary Tables (README.md maps each table to the file that holds it).
#
# HOW TO RUN
#   From the project folder that holds data/ and clinical/ (or with the
#   environment variable MYC_PROJECT_ROOT pointing to it):
#     Rscript MYC_revised_pipeline_v2.R
#   To load the functions without running the analysis (scripts 04 and 06 do this):
#     MYC_NO_RUN <- TRUE; source("MYC_revised_pipeline_v2.R")
#   DepMap module (Sec 14): put the DepMap 26Q1 files in <project>/DepMap or set
#   MYC_DEPMAP_DIR; the module is skipped when CRISPRGeneEffect.csv is absent.
#   Heavy steps are cached in cache_v2/ (delete it, or set CFG$force, to recompute).
#
#   Reviewer map (R1 = reviewer 1, R2 = reviewer 2)
#     R1.1/R2.1   TMM + voom differential expression; full DE tables ........ Sec 4
#     R1.2/R2.2/3 proliferation: normalised, z-scored, PC1, ssGSEA; with vs
#                 without adjustment; purity; subtype; copy number ........... Sec 3-5
#     R1.3        methylation QC, imputation sensitivity, |delta-beta| and
#                 CpG-count thresholds, DMR effect-size distributions ......... Sec 5-6
#     R1.4/R2.4   no unadjusted-p fallback; one FDR rule for all cohorts ...... Sec 5
#     R1.5/R2.5   promoter / gene-body / flank classes; DMR-expression
#                 correlation in matched tumours ............................. Sec 7
#     R1.6/R2.6   TCGA copy number: regional status, CN-adjusted DE, CN vs
#                 methylation, signature without 8q24 / chr8q genes .......... Sec 8
#     R2.7        matched null model (CpG density, gene length, expression) .. Sec 9
#     R1.7        overlap with MSigDB MYC signatures; independence of
#                 signature from MYC-target score / proliferation ............ Sec 10
#     R1.8/R2.10  multivariable Cox (age, stage, grade), PH test, BH ......... Sec 11
#     R1.14/R2.11 ROC with fixed direction, paired subset, cross-validation ... Sec 12
#     R1.9/R2.8   DepMap: lineage-adjusted models, MYC activity / CN,
#                 FOXK2 paralog, culture medium ............................ Sec 14
#     R1.10       full supplementary tables + full expression / methylation
#                 matrices + sample-flow table ............................. Sec 15
#     R1.11       LIHC DMR disparity: variability, coverage, power
#                 (down-sampling), inflation ................................ Sec 6
#
# INPUTS (all configurable in CFG below)
#   data/<CANCER>_Expression/<uuid>/*.tsv    GDC STAR-counts files
#   data/<CANCER>_Methylation/<uuid>/*.txt   GDC level-3 beta files (450K)
#   data/<CANCER>_CopyNumber/<uuid>/*.tsv    GDC "Gene Level Copy Number" files
#       (if the folder is absent the script downloads them with TCGAbiolinks)
#   clinical/clinical.cart.<CANCER>_Expression/{clinical,follow_up}.tsv
#   DepMap public release (optional, Sec 14): CRISPRGeneEffect.csv, Model.csv,
#       OmicsExpressionTPMLogp1HumanAllGenes.csv [, OmicsCNGene.csv]
#
# OUTPUTS (CFG$out_dir)
#   tables/      CSV(.gz) for every analysis; Supplementary_Tables.xlsx
#   figures/     PDF (vector) + PNG (300 dpi)
#   supplement/  full normalised expression matrix, full methylation beta matrix
#                (QC-passed probes, analysed samples), DMR tables, gene->DMR map
#   objects/     SummarizedExperiment .rds files, run manifest, sessionInfo
# ==============================================================================

# --- 0. CONFIGURATION ---------------------------------------------------------
find_project_root <- function() {
  env_root <- Sys.getenv("MYC_PROJECT_ROOT")          # optional override
  cands <- unique(c(
    if (nzchar(env_root)) path.expand(env_root),
    getwd(),
    dirname(getwd())
  ))
  for (p in cands) {
    if (dir.exists(file.path(p, "data", "BRCA_Expression")) ||
        dir.exists(file.path(p, "BRCA_Expression"))) {
      return(normalizePath(p, mustWork = FALSE))
    }
  }
  normalizePath(getwd(), mustWork = FALSE)
}

ROOT_DIR <- find_project_root()
DATA_DIR <- if (dir.exists(file.path(ROOT_DIR, "data", "BRCA_Expression"))) file.path(ROOT_DIR, "data") else ROOT_DIR
CLIN_DIR <- if (dir.exists(file.path(ROOT_DIR, "clinical"))) file.path(ROOT_DIR, "clinical") else ROOT_DIR

CFG <- list(
  base_dir     = ROOT_DIR,
  data_dir     = DATA_DIR,
  clinical_dir = CLIN_DIR,
  cache_dir    = file.path(ROOT_DIR, "cache_v2"),
  out_dir      = file.path(ROOT_DIR, "results_v2"),
  depmap_dir   = Sys.getenv("MYC_DEPMAP_DIR", file.path(ROOT_DIR, "DepMap")),   # DepMap 26Q1 files; Sec 14 skipped if absent (or set NULL)
  cancers      = c("BRCA", "LIHC", "COAD"),
  mode         = "full",     # "quick": L0 + primary + no-proliferation only
  # "standard": + purity/prolif ladder + imputation variants
  # "full": + PC1/ssGSEA/subtype variants + down-sampling
  seed         = 123,
  myc_q        = 0.25,       # MYC-high >= Q3, MYC-low <= Q1 (as in v1)
  de_fdr       = 0.05,
  de_lfc       = 0.5,        # kept from v1; |log2FC| >= 1 reported as sensitivity
  meth_fdr     = 0.05,       # CpG-level FDR, SAME rule in every cohort
  gene_window  = 10000,      # bp either side of a DMR (v1 convention)
  prom_up      = 2000, prom_down = 500,          # promoter = TSS -2000/+500
  primary_min_cpgs  = 3,     # primary DMR filter (v1 used 2)
  primary_min_delta = 0.05,  # primary |mean delta-beta| (v1 used none)
  region_fdr   = 0.05,       # DMRcate Stouffer (region-level) FDR
  max_na_primary = 0.05,     # probes kept if < 5% missing (v1: 20%)
  n_perm       = 10000,
  n_random_sets = 1000,
  n_downsample = 3,          # draws per cohort for the power analysis (full mode)
  cv_repeats   = 5, cv_folds = 5,
  export_full_methylation = TRUE,   # write the full QC-passed beta matrix
  force        = FALSE       # TRUE = ignore cache
)

SIG15 <- c("MYC","PVT1","CASC11","BOP1","SNHG17","BYSL","CHD7","MLLT10","FOXK1",
           "SNHG16","SNORA71B","SLC7A1","ZBTB10","PRKAR1B","FCHSD1")
GENES_8Q24 <- c("MYC","PVT1","CASC11","BOP1")          # as defined in the manuscript
GENES_CHR8 <- c(GENES_8Q24, "CHD7","ZBTB10")           # signature genes on chr8q
PROLIF26 <- c("E2F1","E2F2","E2F3","E2F7","E2F8","CDC6","CDK1","CCNE1","CCNE2","CCNA2",
              "MCM2","MCM3","MCM4","MCM5","MCM6","MCM7","PCNA","RRM1","RRM2","TK1",
              "TYMS","CDC25A","CDC25C","DHFR","POLA1","POLE")
PRIMARY_ID <- "P_primary"

# Specification table: every analytical variant evaluated. v1 = L0; v2 = P_primary.
SPECS <- list(
  L0_legacy      = list(expr="legacy", prolif="raw",   purity=FALSE, subtype=FALSE, meth="mean20",   qc=FALSE, filt="none",    cn=FALSE, tier="quick"),
  L1_voom        = list(expr="voom",   prolif="zmean", purity=FALSE, subtype=FALSE, meth="mean20",   qc=FALSE, filt="none",    cn=FALSE, tier="standard"),
  L2_purity      = list(expr="voom",   prolif="zmean", purity=TRUE,  subtype=FALSE, meth="mean20",   qc=FALSE, filt="none",    cn=FALSE, tier="standard"),
  L3_methQC      = list(expr="voom",   prolif="zmean", purity=TRUE,  subtype=FALSE, meth="mean5",    qc=TRUE,  filt="none",    cn=FALSE, tier="quick"),
  P_primary      = list(expr="voom",   prolif="zmean", purity=TRUE,  subtype=FALSE, meth="mean5",    qc=TRUE,  filt="primary", cn=FALSE, tier="quick"),
  P_CNadj        = list(expr="voom",   prolif="zmean", purity=TRUE,  subtype=FALSE, meth="mean5",    qc=TRUE,  filt="primary", cn=TRUE,  tier="quick"),
  S_noProlif     = list(expr="voom",   prolif=NA,      purity=TRUE,  subtype=FALSE, meth="mean5",    qc=TRUE,  filt="primary", cn=FALSE, tier="quick"),
  S_noAdj        = list(expr="voom",   prolif=NA,      purity=FALSE, subtype=FALSE, meth="mean5",    qc=TRUE,  filt="primary", cn=FALSE, tier="standard"),
  S_prolifOnly   = list(expr="voom",   prolif="zmean", purity=FALSE, subtype=FALSE, meth="mean5",    qc=TRUE,  filt="primary", cn=FALSE, tier="standard"),
  S_impute20     = list(expr="voom",   prolif="zmean", purity=TRUE,  subtype=FALSE, meth="mean20",   qc=TRUE,  filt="primary", cn=FALSE, tier="standard"),
  S_completeCase = list(expr="voom",   prolif="zmean", purity=TRUE,  subtype=FALSE, meth="complete", qc=TRUE,  filt="primary", cn=FALSE, tier="standard"),
  S_PC1          = list(expr="voom",   prolif="pc1",   purity=TRUE,  subtype=FALSE, meth="mean5",    qc=TRUE,  filt="primary", cn=FALSE, tier="full"),
  S_ssGSEA       = list(expr="voom",   prolif="gsva",  purity=TRUE,  subtype=FALSE, meth="mean5",    qc=TRUE,  filt="primary", cn=FALSE, tier="full"),
  S_subtype      = list(expr="voom",   prolif="zmean", purity=TRUE,  subtype=TRUE,  meth="mean5",    qc=TRUE,  filt="primary", cn=FALSE, tier="full")
)
TIER_RANK <- c(quick = 1, standard = 2, full = 3)
SPECS <- SPECS[vapply(SPECS, function(s) TIER_RANK[[s$tier]] <= TIER_RANK[[CFG$mode]], logical(1))]

# --- 1. PACKAGES / PRE-FLIGHT -------------------------------------------------
cran_pkgs <- c("data.table","ggplot2","ggrepel","patchwork","pheatmap","openxlsx",
               "survival","pROC","glmnet","jsonlite","httr","matrixStats","dplyr","tidyr")
bioc_pkgs <- c("limma","edgeR","DMRcate","minfi","GenomicRanges","SummarizedExperiment",
               "IlluminaHumanMethylation450kanno.ilmn12.hg19",
               "TxDb.Hsapiens.UCSC.hg19.knownGene","GenomicFeatures","GenomeInfoDb","org.Hs.eg.db","AnnotationDbi",
               "TCGAbiolinks","clusterProfiler","GSVA","msigdbr","IRanges","S4Vectors")
preflight <- function() {
  ok <- tryCatch({ loadNamespace("cli"); TRUE }, error = function(e) FALSE)
  if (!ok) stop("'cli' fails to load (corrupt sysdata.rdb). In a clean R session run:\n",
                "  install.packages(c('cli','readxl','openxlsx','tidyverse','data.table','rlang','vctrs','pillar'), type = 'binary')")
  miss <- c(cran_pkgs, bioc_pkgs)[!vapply(c(cran_pkgs, bioc_pkgs), requireNamespace, logical(1), quietly = TRUE)]
  if (length(miss)) {
    if (!requireNamespace("BiocManager", quietly = TRUE)) install.packages("BiocManager", repos = "https://cloud.r-project.org")
    BiocManager::install(miss, ask = FALSE, update = FALSE)
  }
  suppressPackageStartupMessages({
    library(data.table); library(ggplot2); library(GenomicRanges); library(SummarizedExperiment)
    library(limma); library(edgeR); library(survival); library(patchwork)
    library(minfi); library(DMRcate)
    library(IlluminaHumanMethylation450kanno.ilmn12.hg19)
    library(TxDb.Hsapiens.UCSC.hg19.knownGene)
    library(org.Hs.eg.db); library(AnnotationDbi); library(GenomicFeatures); library(GenomeInfoDb)
  })
  invisible(TRUE)
}

# --- 2. SMALL UTILITIES -------------------------------------------------------
msg <- function(...) cat(format(Sys.time(), "[%H:%M:%S] "), ..., "\n", sep = "")
dirs <- function() {
  for (d in c("tables","figures","supplement","objects")) dir.create(file.path(CFG$out_dir, d), recursive = TRUE, showWarnings = FALSE)
  dir.create(CFG$cache_dir, recursive = TRUE, showWarnings = FALSE)
}
cached <- function(key, fun) {                       # RDS cache: heavy steps run once
  f <- file.path(CFG$cache_dir, paste0(key, ".rds"))
  if (file.exists(f) && !CFG$force) { msg("cache hit: ", key); return(readRDS(f)) }
  x <- fun(); saveRDS(x, f, compress = FALSE); x
}
clean_broken_cache <- function() {
  if (!dir.exists(CFG$cache_dir)) return(invisible(NULL))
  rds_files <- list.files(CFG$cache_dir, pattern = "^(dmr_|spec_|down_).*\\.rds$", full.names = TRUE)
  for (f in rds_files) {
    obj <- tryCatch(readRDS(f), error = function(e) NULL)
    if (is.null(obj) || (is.list(obj) && "cpg" %in% names(obj) && is.null(obj$cpg))) {
      msg("Removing incomplete cache file: ", basename(f))
      unlink(f)
    }
  }
}
ensure_numeric_matrix <- function(M, drop_bad_rows = TRUE) {
  if (is.null(M)) return(NULL)
  rn <- rownames(M); cn <- colnames(M)
  if (!is.null(rn) && drop_bad_rows) {
    bad <- is.na(rn) | !nzchar(rn) | grepl("^Composite|^probe$|^gene_id$|^gene_name$|^N_", rn, ignore.case = TRUE)
    if (any(bad)) { M <- M[!bad, , drop = FALSE]; rn <- rownames(M) }
  }
  if (!is.numeric(M)) {
    M <- matrix(suppressWarnings(as.numeric(M)), nrow = nrow(M), ncol = ncol(M), dimnames = list(rn, cn))
  }
  M
}
SUPP <- new.env()                                    # collects tables for the supplementary workbook
write_tbl <- function(df, name, supp = TRUE, gz = FALSE) {
  if (is.null(df) || !NROW(df)) return(invisible(NULL))
  f <- file.path(CFG$out_dir, "tables", paste0(name, if (gz) ".csv.gz" else ".csv"))
  data.table::fwrite(as.data.frame(df), f)
  if (supp && nrow(df) <= 100000) assign(name, as.data.frame(df), envir = SUPP)
  invisible(f)
}
save_fig <- function(p, name, w = 8, h = 6) {        # ggplot -> PDF (vector) + PNG
  f <- file.path(CFG$out_dir, "figures", name)
  ggplot2::ggsave(paste0(f, ".pdf"), p, width = w, height = h, useDingbats = FALSE)
  ggplot2::ggsave(paste0(f, ".png"), p, width = w, height = h, dpi = 300)
}
cfg_tag <- function() paste(CFG$meth_fdr, CFG$de_lfc, CFG$de_fdr, CFG$myc_q, CFG$max_na_primary, CFG$gene_window, CFG$primary_min_cpgs, CFG$primary_min_delta, CFG$region_fdr, sep = "_")
bh <- function(p) p.adjust(p, "BH")
fmt_p <- function(p) ifelse(is.na(p), NA, ifelse(p < 1e-4, formatC(p, format = "e", digits = 1), formatC(p, format = "f", digits = 4)))
norm_lib_sizes <- function(y, method = "TMM") {
  if (exists("normLibSizes", asNamespace("edgeR"))) edgeR::normLibSizes(y, method = method)
  else edgeR::calcNormFactors(y, method = method)
}

resolve_dir <- function(subdir_name, kind = c("data", "clinical")) {
  kind <- match.arg(kind)
  roots <- unique(c(
    if (kind == "data") CFG$data_dir else CFG$clinical_dir,
    CFG$base_dir,
    file.path(CFG$base_dir, "data"),
    file.path(CFG$base_dir, "clinical"),
    getwd()
  ))
  cands <- file.path(roots, subdir_name)
  hit <- cands[dir.exists(cands)]
  if (length(hit)) return(hit[1])
  cands[1]
}

# --- 3. DATA LOADING ----------------------------------------------------------
# 3a. GDC file UUID -> TCGA barcode (batched JSON POST calls, with retries)
choose_barcode <- function(ids) {
  ids <- ids[grepl("^TCGA-[A-Z0-9]{2}-[A-Z0-9]{4}-[0-9]{2}", ids)]
  if (!length(ids)) return(NA_character_)
  prim <- ids[substr(ids, 14, 15) == "01"]          # CN files can list a blood-normal aliquot too
  if (length(prim)) ids <- prim
  ids[order(nchar(ids))][1]                          # shortest = sample-level barcode
}

gdc_map <- function(uuids, batch = 200) {
  uuids <- unique(as.character(uuids[!is.na(uuids) & nzchar(uuids)]))
  empty_df <- data.frame(uuid = character(0), barcode = character(0), stringsAsFactors = FALSE)
  if (!length(uuids)) return(empty_df)
  out <- list()
  for (b in split(uuids, ceiling(seq_along(uuids) / batch))) {
    payload <- list(
      filters = list(op = "in", content = list(field = "file_id", value = as.list(b))),
      fields  = "file_id,associated_entities.entity_submitter_id",
      format  = "JSON",
      size    = length(b)
    )
    resp <- NULL
    for (try_i in 1:3) {
      resp <- tryCatch(
        httr::POST("https://api.gdc.cancer.gov/files",
                   body = jsonlite::toJSON(payload, auto_unbox = TRUE),
                   httr::content_type_json(),
                   httr::timeout(60)),
        error = function(e) NULL
      )
      if (!is.null(resp) && httr::status_code(resp) == 200) break
      Sys.sleep(2)
    }
    if (is.null(resp) || httr::status_code(resp) != 200) {
      stop("GDC API request failed (HTTP status: ", if (is.null(resp)) "NULL" else httr::status_code(resp), ")")
    }
    parsed <- jsonlite::fromJSON(httr::content(resp, as = "text", encoding = "UTF-8"), flatten = TRUE)
    h <- parsed$data$hits
    if (is.null(h) || !NROW(h)) next
    fid <- if (!is.null(h$file_id)) h$file_id else h$id
    bc <- vapply(h$associated_entities, function(e) {
      ids <- if (is.data.frame(e) && nrow(e)) e$entity_submitter_id else if (is.list(e) && length(e)) vapply(e, function(z) as.character(z$entity_submitter_id), "") else character(0)
      choose_barcode(ids)
    }, character(1))
    if (length(fid) && length(bc) == length(fid)) {
      out[[length(out) + 1]] <- data.frame(uuid = as.character(fid), barcode = as.character(bc), stringsAsFactors = FALSE)
    }
    Sys.sleep(0.3)
  }
  if (!length(out)) return(empty_df)
  o <- do.call(rbind, out)
  o[!is.na(o$barcode) & nzchar(o$barcode), , drop = FALSE]
}

list_files <- function(dir, pattern) {
  if (!dir.exists(dir)) {
    stop("Directory not found: ", dir,
         "\nEnsure your working directory or CFG$base_dir points to your TCGA project folder (currently CFG$base_dir = '", CFG$base_dir, "').")
  }
  all_f <- list.files(dir, pattern = pattern, recursive = TRUE, full.names = TRUE)
  all_f <- all_f[!grepl("annotations\\.txt$|parcel|manifest|logs", basename(all_f), ignore.case = TRUE)]
  if (!length(all_f)) stop("No files matching '", pattern, "' found inside: ", dir)
  uuid_re <- "^[0-9a-fA-F]{8}-([0-9a-fA-F]{4}-){3}[0-9a-fA-F]{12}$"
  extract_uuid <- function(path) {
    parts <- rev(strsplit(normalizePath(dirname(path), mustWork = FALSE), "[/\\\\]")[[1]])
    hit <- parts[grepl(uuid_re, parts)]
    if (length(hit)) tolower(hit[1]) else basename(dirname(path))
  }
  uuids <- vapply(all_f, extract_uuid, character(1))
  df <- data.frame(uuid = unname(uuids), file = unname(all_f), stringsAsFactors = FALSE)
  df[!duplicated(df$uuid), , drop = FALSE]
}

sample_info <- function(bc) {
  code <- substr(bc, 14, 15)
  data.frame(barcode = bc, patient = substr(bc, 1, 12), sample_code = code,
             type = ifelse(code == "01", "Tumour", ifelse(code == "11", "Normal", "Other")), stringsAsFactors = FALSE)
}

# 3b. Expression counts (STAR unstranded) -> genes x samples
read_counts <- function(fl) {
  hdr <- names(data.table::fread(fl$file[1], skip = "gene_id", nrows = 1))
  gcol <- if ("gene_name" %in% hdr) "gene_name" else "gene_id"
  vcol <- if ("unstranded" %in% hdr) "unstranded" else hdr[grep("unstranded|fpkm", hdr)[1]]
  rd <- function(f) data.table::fread(f, skip = "gene_id", select = c(gcol, vcol), showProgress = FALSE)
  first <- rd(fl$file[1]); key <- as.character(first[[1]])
  keep <- !is.na(key) & nzchar(key) & !grepl("^N_|^gene_id$|^gene_name$", key)
  if (gcol == "gene_id") {                                  # Ensembl-only files -> symbols
    sym <- AnnotationDbi::mapIds(org.Hs.eg.db::org.Hs.eg.db, sub("\\..*", "", key), "SYMBOL", "ENSEMBL", multiVals = "first")
    keep <- keep & !is.na(sym); symbols <- unname(sym)
  } else symbols <- key
  keep <- keep & !duplicated(symbols)                       # keep first occurrence (as v1)
  mat <- matrix(NA_real_, sum(keep), nrow(fl), dimnames = list(symbols[keep], fl$uuid))
  for (i in seq_len(nrow(fl))) { d <- rd(fl$file[i]); mat[, i] <- suppressWarnings(as.numeric(d[[2]][match(key[keep], d[[1]])])) }
  mat
}

# 3c. Methylation level-3 beta files -> probes x samples (only requested files)
read_beta <- function(fl) {
  rd <- function(f) data.table::fread(f, header = FALSE, select = 1:2, col.names = c("probe", "beta"), na.strings = c("NA", ""), showProgress = FALSE)
  first <- rd(fl$file[1])
  keep_p <- !is.na(first$probe) & !grepl("^Composite|^probe$", first$probe, ignore.case = TRUE)
  first <- first[keep_p, ]
  probes <- as.character(first$probe)
  mat <- matrix(NA_real_, length(probes), nrow(fl), dimnames = list(probes, fl$id))
  mat[, 1] <- suppressWarnings(as.numeric(first$beta))
  for (i in seq_len(nrow(fl))[-1]) {
    d <- rd(fl$file[i])
    if (nrow(d) != length(probes) || !identical(as.character(d$probe), probes)) {
      mat[, i] <- suppressWarnings(as.numeric(d$beta[match(probes, as.character(d$probe))]))
    } else {
      mat[, i] <- suppressWarnings(as.numeric(d$beta))
    }
  }
  mat
}

# 3d. TCGA gene-level copy number (ASCAT absolute CN) -> genes x patients (primary tumours)
load_cn <- function(cancer, patients = NULL) {
  cn_dir <- resolve_dir(paste0(cancer, "_CopyNumber"), "data")
  dl <- file.path(CFG$data_dir, "GDCdata_CN")
  proj_dl <- file.path(dl, paste0("TCGA-", cancer))
  need_dl <- !dir.exists(cn_dir) || !length(list.files(cn_dir, pattern = "\\.tsv(\\.gz)?$", recursive = TRUE))
  if (need_dl) {
    msg(cancer, ": querying GDC for gene-level copy number (matched primary tumours)")
    q <- TCGAbiolinks::GDCquery(project = paste0("TCGA-", cancer), data.category = "Copy Number Variation", data.type = "Gene Level Copy Number")
    res <- q$results[[1]]
    if (!is.null(res) && nrow(res)) {
      case_bc <- as.character(res$cases)
      pt_id <- substr(case_bc, 1, 12)
      st_code <- substr(case_bc, 14, 15)
      keep_q <- (!nzchar(st_code) | st_code == "01")
      if (!is.null(patients) && length(patients)) keep_q <- keep_q & (pt_id %in% patients)
      res <- res[keep_q, , drop = FALSE]
      if ("analysis_workflow_type" %in% names(res)) {
        res <- res[order(!grepl("ASCAT", res$analysis_workflow_type, ignore.case = TRUE)), , drop = FALSE]
      }
      res <- res[!duplicated(substr(res$cases, 1, 12)), , drop = FALSE]
      q$results[[1]] <- res
      msg(cancer, ": downloading ", nrow(res), " deduplicated CN files (50 files per chunk)")
    }
    for (try_i in 1:5) {
      ok <- tryCatch({ TCGAbiolinks::GDCdownload(q, directory = dl, files.per.chunk = 50); TRUE }, error = function(e) FALSE)
      if (ok) break
      Sys.sleep(3)
    }
    cn_dir <- if (dir.exists(proj_dl)) proj_dl else dl
  }
  fl <- list_files(cn_dir, "\\.tsv(\\.gz)?$")
  has_cols <- vapply(fl$file, function(f) {
    hdr <- tryCatch(names(data.table::fread(f, nrows = 0)), error = function(e) character(0))
    all(c("gene_name", "copy_number") %in% hdr)
  }, logical(1))
  fl <- fl[has_cols, , drop = FALSE]
  if (!nrow(fl)) stop(cancer, ": no copy-number TSV files with 'gene_name' and 'copy_number' columns found in ", cn_dir)
  mp <- gdc_map(fl$uuid); fl <- merge(fl, mp, by = "uuid")
  if (!nrow(fl)) stop(cancer, ": GDC UUID mapping returned 0 matched copy-number files.")
  fl <- fl[substr(fl$barcode, 14, 15) == "01", ]; fl$patient <- substr(fl$barcode, 1, 12); fl <- fl[!duplicated(fl$patient), ]
  rd <- function(f) data.table::fread(f, select = c("gene_name", "copy_number"), showProgress = FALSE)
  first <- rd(fl$file[1]); key <- first$gene_name; keep <- !is.na(key) & nzchar(key) & !duplicated(key)
  mat <- matrix(NA_real_, sum(keep), nrow(fl), dimnames = list(key[keep], fl$patient))
  for (i in seq_len(nrow(fl))) { d <- rd(fl$file[i]); mat[, i] <- suppressWarnings(as.numeric(d$copy_number[match(key[keep], d$gene_name)])) }
  mat
}

# 3e. Clinical: one row per patient (OS, age, sex, stage, grade)
pick_col <- function(df, nms) {
  for (n in nms) {
    h <- intersect(c(n, paste0("cases.", n), paste0("diagnoses.", n), paste0("demographic.", n), paste0("follow_ups.", n)), names(df))
    if (length(h)) return(h[1])
  }
  NULL
}
load_clinical <- function(cancer) {
  d <- resolve_dir(paste0("clinical.cart.", cancer, "_Expression"), "clinical")
  if (!dir.exists(d)) stop("Clinical directory not found for ", cancer, ": ", d)
  na <- c("'--", "--", "NA", "")
  cl <- data.table::fread(file.path(d, "clinical.tsv"), data.table = FALSE, na.strings = na)
  fu <- if (file.exists(file.path(d, "follow_up.tsv"))) data.table::fread(file.path(d, "follow_up.tsv"), data.table = FALSE, na.strings = na) else NULL
  g <- function(nms) { cc <- pick_col(cl, nms); if (is.null(cc)) rep(NA, nrow(cl)) else cl[[cc]] }
  chr <- function(nms) as.character(g(nms))
  dt <- data.table::data.table(patient = chr(c("case_submitter_id", "submitter_id")), vital = chr("vital_status"),
                               death = suppressWarnings(as.numeric(g("days_to_death"))), lfu = suppressWarnings(as.numeric(g("days_to_last_follow_up"))),
                               age = suppressWarnings(as.numeric(g("age_at_diagnosis"))) / 365.25, sex = chr("gender"),
                               stage = chr("ajcc_pathologic_stage"), grade = chr("tumor_grade"))
  mx <- function(x) { x <- x[!is.na(x)]; if (length(x)) max(x) else NA_real_ }
  fz <- function(x) { x <- x[!is.na(x)]; if (length(x)) x[1] else NA_character_ }
  pt <- dt[, .(dead = any(tolower(vital) %in% c("dead", "deceased")), death = mx(death), lfu = mx(lfu), age = mx(age),
               sex = fz(sex), stage = fz(stage), grade = fz(grade)), by = patient]
  if (!is.null(fu)) {
    fc <- pick_col(fu, "days_to_follow_up"); pc <- pick_col(fu, c("case_submitter_id", "submitter_id"))
    if (!is.null(fc) && !is.null(pc)) {
      fm <- tapply(suppressWarnings(as.numeric(fu[[fc]])), fu[[pc]], mx)
      pt$lfu <- pmax(pt$lfu, fm[match(pt$patient, names(fm))], na.rm = TRUE)
    }
  }
  pt$os_time <- ifelse(pt$dead & !is.na(pt$death), pt$death, pt$lfu); pt$os_time[is.infinite(pt$os_time)] <- NA
  pt$os_event <- as.integer(pt$dead)
  pt$stage_grp <- ifelse(grepl("^Stage (I|II)[ABC]?$", pt$stage), "I-II", ifelse(grepl("^Stage (III|IV)[ABC]?$", pt$stage), "III-IV", NA))
  pt$grade_grp <- ifelse(grepl("G1|G2", pt$grade), "G1-2", ifelse(grepl("G3|G4", pt$grade), "G3-4", NA))
  as.data.frame(pt)
}

# 3f. Tumour purity (CPE): key by sample barcode; CPE is stored as a comma-decimal factor
get_purity <- function(sample_bc) {
  e <- new.env(); utils::data("Tumor.purity", package = "TCGAbiolinks", envir = e); p <- e$Tumor.purity
  cpe <- suppressWarnings(as.numeric(sub(",", ".", as.character(p$CPE))))
  key <- if ("Sample.ID" %in% names(p)) as.character(p$Sample.ID) else rownames(p)
  out <- cpe[match(substr(sample_bc, 1, 15), substr(key, 1, 15))]
  if (mean(is.na(out)) > 0.5) message("WARNING: CPE purity found for <50% of samples; check the Tumor.purity ID column (names: ", paste(names(p), collapse = ", "), ")")
  out
}

# 3g. Molecular subtype (PanCancerAtlas "Subtype_Selected"; covariate for sensitivity only)
get_subtype <- function(cancer, patients) {
  st <- tryCatch(TCGAbiolinks::PanCancerAtlas_subtypes(), error = function(e) NULL)
  if (is.null(st)) return(rep(NA_character_, length(patients)))
  st <- st[st$cancer.type == cancer, ]
  as.character(st$Subtype_Selected[match(patients, substr(st$pan.samplesID, 1, 12))])
}

# 3h. 450K probe annotation
get_anno <- function() {
  suppressPackageStartupMessages({
    library(minfi)
    library(IlluminaHumanMethylation450kanno.ilmn12.hg19)
  })
  a <- minfi::getAnnotation(IlluminaHumanMethylation450kanno.ilmn12.hg19)
  gr <- GRanges(a$chr, IRanges(a$pos, width = 1), probe = rownames(a), island = a$Relation_to_Island)
  names(gr) <- rownames(a); gr[!grepl("chrM|^chr$", as.character(seqnames(gr)))]
}

# 3i. Build everything for one cohort (cached + auto-sanitised if loaded from an older cache)
build_cohort <- function(cancer) {
  co <- cached(paste0(cancer, "_cohort"), function() {
    msg(cancer, ": loading expression")
    expr_dir <- resolve_dir(paste0(cancer, "_Expression"), "data")
    ef <- list_files(expr_dir, "\\.tsv(\\.gz)?$")
    em <- gdc_map(ef$uuid); ef <- merge(ef, em, by = "uuid")
    if (!nrow(ef)) stop(cancer, ": GDC UUID mapping returned 0 expression samples for ", expr_dir)
    cnt <- read_counts(ef); colnames(cnt) <- ef$barcode[match(colnames(cnt), ef$uuid)]
    s <- sample_info(colnames(cnt)); s$uuid <- ef$uuid[match(s$barcode, ef$barcode)]
    dup <- duplicated(colnames(cnt)); cnt <- cnt[, !dup, drop = FALSE]; s <- s[!dup, ]
    s <- s[s$type != "Other", ]; cnt <- cnt[, s$barcode, drop = FALSE]
    msg(cancer, ": loading methylation file list")
    meth_dir <- resolve_dir(paste0(cancer, "_Methylation"), "data")
    mf <- list_files(meth_dir, "\\.txt(\\.gz)?$")
    mm <- gdc_map(mf$uuid); mf <- merge(mf, mm, by = "uuid")
    if (!nrow(mf)) stop(cancer, ": GDC UUID mapping returned 0 methylation samples for ", meth_dir)
    mf$patient <- substr(mf$barcode, 1, 12); mf$code <- substr(mf$barcode, 14, 15)
    mf <- mf[mf$code == "01", ]; mf <- mf[!duplicated(mf$patient), ]
    et <- s[s$type == "Tumour", ]; et <- et[!duplicated(et$patient), ]
    matched <- merge(et[, c("patient", "barcode")], mf[, c("patient", "barcode", "file")], by = "patient", suffixes = c("_expr", "_meth"))
    msg(cancer, ": ", nrow(matched), " matched patients; reading beta values")
    fl <- data.frame(file = matched$file, id = matched$patient, stringsAsFactors = FALSE)
    beta <- read_beta(fl)
    list(cancer = cancer, counts = cnt, samples = s, matched = matched[, c("patient", "barcode_expr", "barcode_meth")], beta = beta,
         n_files = c(expression = nrow(ef), methylation = nrow(mf)))
  })
  needs_resave <- !is.numeric(co$counts) || !is.numeric(co$beta) ||
    any(grepl("^Composite|^probe$|^gene_id$", rownames(co$beta), ignore.case = TRUE))
  if (needs_resave) {
    msg(cancer, ": converting cached matrices to numeric and updating cohort cache")
    co$counts <- ensure_numeric_matrix(co$counts)
    co$beta   <- ensure_numeric_matrix(co$beta)
    saveRDS(co, file.path(CFG$cache_dir, paste0(cancer, "_cohort.rds")), compress = FALSE)
  }
  co
}

# --- 4. EXPRESSION: scores, stratification, differential expression ----------
get_msigdb <- function(collection, subcollection = NULL) {
  tryCatch({
    m <- tryCatch(msigdbr::msigdbr(species = "Homo sapiens", collection = collection, subcollection = subcollection),
                  error = function(e) msigdbr::msigdbr(species = "Homo sapiens", category = collection, subcategory = subcollection))
    split(m$gene_symbol, m$gs_name)
  }, error = function(e) { msg("MSigDB '", collection, "' unavailable: ", conditionMessage(e)); NULL })
}
ssgsea <- function(expr, sets) {                      # GSVA >= 1.50 and older API
  sets <- lapply(sets, function(g) intersect(g, rownames(expr)))
  if (exists("ssgseaParam", asNamespace("GSVA"))) GSVA::gsva(GSVA::ssgseaParam(expr, sets), verbose = FALSE)
  else GSVA::gsva(expr, sets, method = "ssgsea", verbose = FALSE)
}
prolif_scores <- function(lcpm, hallmark = NULL) {
  g <- intersect(PROLIF26, rownames(lcpm))
  Z <- t(scale(t(lcpm[g, , drop = FALSE])))               # per-gene z-score across tumours
  zmean <- colMeans(Z)
  pc1 <- stats::prcomp(t(Z))$x[, 1]; if (stats::cor(pc1, zmean) < 0) pc1 <- -pc1
  gs <- rep(NA_real_, ncol(lcpm)); myct <- gs
  need <- c("HALLMARK_E2F_TARGETS", "HALLMARK_G2M_CHECKPOINT", "HALLMARK_MYC_TARGETS_V1", "HALLMARK_MYC_TARGETS_V2")
  if (!is.null(hallmark) && all(need %in% names(hallmark))) {
    s <- t(scale(t(ssgsea(lcpm, hallmark[need]))))                   # ssGSEA, z-scored across tumours
    gs <- colMeans(s[need[1:2], ]); myct <- colMeans(s[need[3:4], ])  # E2F+G2M ; MYC targets V1+V2
  }
  data.frame(zmean = zmean, pc1 = pc1, gsva = gs, myc_targets = myct, row.names = colnames(lcpm))
}

make_ctx <- function(cancer, hallmark) {
  co <- build_cohort(cancer); cl <- load_clinical(cancer)
  tum <- co$samples$barcode[co$samples$type == "Tumour"]
  y <- norm_lib_sizes(edgeR::DGEList(co$counts[, tum]), method = "TMM")
  lcpm <- edgeR::cpm(y, log = TRUE, prior.count = 2)
  sc <- prolif_scores(lcpm, hallmark)
  m <- co$matched; anno <- get_anno()
  pur <- get_purity(m$barcode_expr); sub <- get_subtype(cancer, m$patient)
  cn <- tryCatch(cached(paste0(cancer, "_CN"), function() load_cn(cancer, m$patient)), error = function(e) { msg("copy number unavailable: ", conditionMessage(e)); NULL })
  if (!is.null(cn)) {
    cn <- ensure_numeric_matrix(cn)
    cn <- cn[, match(m$patient, colnames(cn)), drop = FALSE]
    colnames(cn) <- m$patient
  }
  mk_meta <- function(basis) {
    v <- if (basis == "raw") co$counts["MYC", m$barcode_expr] else lcpm["MYC", m$barcode_expr]
    hi <- v >= stats::quantile(v, 1 - CFG$myc_q, na.rm = TRUE); lo <- v <= stats::quantile(v, CFG$myc_q, na.rm = TRUE) & !hi
    d <- data.frame(patient = m$patient, barcode_expr = m$barcode_expr, myc = v, group = factor(ifelse(hi, "hi", "lo"), levels = c("lo", "hi")),
                    purity = pur, subtype = sub, stringsAsFactors = FALSE)[hi | lo, ]
    d$purity_imputed <- is.na(d$purity); d$purity[is.na(d$purity)] <- stats::median(d$purity, na.rm = TRUE)
    for (s in c("zmean", "pc1", "gsva")) d[[paste0("prolif_", s)]] <- sc[[s]][match(d$barcode_expr, rownames(sc))]
    pg <- intersect(PROLIF26, rownames(co$counts))
    d$prolif_raw <- colMeans(co$counts[pg, d$barcode_expr, drop = FALSE], na.rm = TRUE)
    d$subtype[is.na(d$subtype)] <- "Unknown"
    tb <- table(d$subtype); d$subtype[d$subtype %in% names(tb)[tb < 10]] <- "Other"
    d
  }
  meta_v2 <- mk_meta("norm"); meta_legacy <- mk_meta("raw")
  keep_v2 <- edgeR::filterByExpr(edgeR::DGEList(co$counts[, meta_v2$barcode_expr]), group = meta_v2$group)
  pur_all <- ifelse(is.na(pur), stats::median(pur, na.rm = TRUE), pur)
  list(cancer = cancer, co = co, clin = cl, purity_all = setNames(pur_all, m$patient), counts = co$counts, lcpm = lcpm, scores = sc, anno = anno, cn = cn,
       beta = co$beta, meta_v2 = meta_v2, meta_legacy = meta_legacy, keep_v2 = keep_v2, env = new.env())
}

build_design <- function(meta, spec) {
  df <- data.frame(group = meta$group)
  if (!is.na(spec$prolif)) df$prolif <- as.numeric(scale(meta[[paste0("prolif_", spec$prolif)]]))
  if (spec$purity) df$purity <- meta$purity
  if (spec$subtype && nlevels(droplevels(factor(meta$subtype))) >= 2) df$subtype <- droplevels(factor(meta$subtype))
  stats::model.matrix(~ ., df)                             # col 1 intercept, col 2 = MYC-high vs low
}
de_legacy <- function(counts, design) {                     # v1: log2(count+1), mean count > 1, no normalisation
  counts <- ensure_numeric_matrix(counts)
  e <- log2(counts[rowMeans(counts, na.rm = TRUE) > 1, , drop = FALSE] + 1)
  tt <- limma::topTable(limma::eBayes(limma::lmFit(e, design)), coef = 2, number = Inf, sort.by = "none")
  tt$gene <- rownames(tt); tt$cn_adjusted <- FALSE; tt
}
de_voom <- function(counts, design, keep) {                 # v2: filterByExpr + TMM + voom (precision weights)
  counts <- ensure_numeric_matrix(counts)
  y <- norm_lib_sizes(edgeR::DGEList(counts[keep, , drop = FALSE]), method = "TMM")
  v <- limma::voom(y, design, plot = FALSE)
  tt <- limma::topTable(limma::eBayes(limma::lmFit(v, design)), coef = 2, number = Inf, sort.by = "none")
  tt$gene <- rownames(tt); tt$cn_adjusted <- FALSE; list(tt = tt, v = v)
}
de_cn <- function(v, design, cn, base) {
  base$cn_adjusted <- FALSE
  genes <- intersect(rownames(v$E), rownames(cn)); X0 <- design
  if (!length(genes)) return(base)
  W <- v$weights; dimnames(W) <- dimnames(v$E)
  res <- t(vapply(genes, function(g) {
    c_g <- pmin(cn[g, ], 6); ok <- !is.na(c_g); X <- X0[ok, , drop = FALSE]
    if (sum(ok) < 20 || stats::sd(c_g[ok]) == 0) return(c(NA_real_, NA_real_, NA_real_, NA_real_, 0))
    X <- cbind(X, CN = c_g[ok]); f <- stats::lm.wfit(X, v$E[g, ok], W[g, ok])
    if (f$rank < ncol(X)) return(c(NA_real_, NA_real_, NA_real_, NA_real_, 0))
    df <- sum(ok) - f$rank; s2 <- sum(W[g, ok] * f$residuals^2) / df
    R <- chol2inv(f$qr$qr[seq_len(f$rank), seq_len(f$rank), drop = FALSE])
    c(f$coefficients[2], sqrt(R[2, 2]), s2, df, 1)
  }, numeric(5)))
  ok <- !is.na(res[, 1])
  if (sum(ok) < 10) return(base)
  sv <- limma::squeezeVar(res[ok, 3], res[ok, 4])
  t_mod <- res[ok, 1] / (sqrt(sv$var.post) * res[ok, 2]); p <- 2 * stats::pt(-abs(t_mod), res[ok, 4] + sv$df.prior)
  out <- base; i <- match(genes[ok], out$gene)
  out$logFC[i] <- res[ok, 1]; out$t[i] <- t_mod; out$P.Value[i] <- p
  out$adj.P.Val <- bh(out$P.Value); out$cn_adjusted[i] <- TRUE
  out
}

# --- 5. METHYLATION: QC, DMR calling, gene assignment -------------------------
Mval <- function(b) {
  b <- ensure_numeric_matrix(b)
  b <- pmin(pmax(b, 0), 1)
  log2((b + 1e-5) / (1 - b + 1e-5))                         # same offset as v1
}
prep_meth <- function(beta_all, patients, strategy, qc, anno) {
  b <- ensure_numeric_matrix(beta_all[, patients, drop = FALSE]); n0 <- nrow(b)
  b <- b[rownames(b) %in% names(anno), , drop = FALSE]; n1 <- nrow(b)
  if (qc) b <- DMRcate::rmSNPandCH(b, dist = 2, mafcut = 0.05, and = TRUE, rmcrosshyb = TRUE, rmXY = TRUE)
  b <- ensure_numeric_matrix(b)
  n2 <- nrow(b); nf <- rowMeans(is.na(b))
  keep <- switch(strategy, mean20 = !is.na(nf) & nf < 0.20, mean5 = !is.na(nf) & nf < CFG$max_na_primary, complete = !is.na(nf) & nf == 0)
  b <- b[keep, , drop = FALSE]; n3 <- nrow(b); fi <- mean(is.na(b))
  if (anyNA(b)) { k <- which(is.na(b), arr.ind = TRUE); b[k] <- rowMeans(b, na.rm = TRUE)[k[, 1]] }
  list(beta = b, qc = data.frame(probes_in = n0, annotated = n1, after_snp_cr_xy = n2, after_missing_filter = n3, imputed_fraction = fi))
}
dm_to_gr <- function(dm) {                                  # DMResults -> GRanges
  if (is.null(dm) || !length(dm@coord)) return(GenomicRanges::GRanges())
  gr <- GenomicRanges::GRanges(dm@coord)
  avail <- intersect(c("no.cpgs", "min_smoothed_fdr", "Stouffer", "HMFDR", "Fisher", "maxdiff", "meandiff"), methods::slotNames(dm))
  for (s in avail) mcols(gr)[[s]] <- methods::slot(dm, s)
  gr$dmr_id <- seq_along(gr); gr
}
call_dmrs <- function(M, design) {
  suppressPackageStartupMessages({
    library(minfi); library(DMRcate)
    library(IlluminaHumanMethylation450kanno.ilmn12.hg19)
  })
  M <- ensure_numeric_matrix(M)
  cpg <- tryCatch(DMRcate::cpg.annotate(datatype = "array", object = M, what = "M", arraytype = "450K", analysis.type = "differential",
                                        design = design, coef = 2, fdr = CFG$meth_fdr),
                  error = function(e) { msg("cpg.annotate: ", conditionMessage(e)); NULL })
  if (is.null(cpg)) return(list(dmr = NULL, n_sig_cpg = 0L, cpg = NULL))
  cr <- as.data.frame(cpg@ranges)
  probe_ids <- names(cpg@ranges)
  if (is.null(probe_ids) && "ID" %in% names(cr)) probe_ids <- as.character(cr$ID)
  if (is.null(probe_ids) && !is.null(rownames(cr)) && any(grepl("^cg|^ch", rownames(cr)))) probe_ids <- rownames(cr)
  if (is.null(probe_ids) && nrow(cr) == nrow(M)) probe_ids <- rownames(M)
  if (is.null(probe_ids)) probe_ids <- paste0("probe_", seq_len(nrow(cr)))
  cr$probe <- as.character(probe_ids)
  if (!"rawpval" %in% names(cr)) cr$rawpval <- 2 * stats::pnorm(-abs(cr$stat))
  cr <- cr[, c("probe", "seqnames", "start", "diff", "rawpval", "ind.fdr")]
  n_sig <- sum(cr$ind.fdr < CFG$meth_fdr, na.rm = TRUE)
  dm <- if (n_sig > 0L) tryCatch(DMRcate::dmrcate(cpg, lambda = 1000, C = 2), error = function(e) { msg("dmrcate: ", conditionMessage(e)); NULL }) else NULL
  list(dmr = if (is.null(dm)) NULL else dm_to_gr(dm), n_sig_cpg = n_sig, cpg = cr)
}
filter_dmrs <- function(gr, filt = "none", dir = "hypo", min_cpgs = CFG$primary_min_cpgs, min_delta = CFG$primary_min_delta,
                        metric = "meandiff", region_fdr = CFG$region_fdr) {
  if (is.null(gr) || !length(gr)) return(gr)
  keep <- if (dir == "hypo") gr$meandiff < 0 else gr$meandiff > 0
  if (filt == "primary") keep <- keep & gr$no.cpgs >= min_cpgs & abs(mcols(gr)[[metric]]) >= min_delta & gr$Stouffer < region_fdr
  gr[keep]
}
build_gene_anno <- function(anno) cached("gene_anno_hg19", function() {
  suppressPackageStartupMessages({
    library(TxDb.Hsapiens.UCSC.hg19.knownGene)
    library(org.Hs.eg.db); library(AnnotationDbi); library(GenomicFeatures); library(GenomeInfoDb)
  })
  txdb <- TxDb.Hsapiens.UCSC.hg19.knownGene::TxDb.Hsapiens.UCSC.hg19.knownGene
  g <- GenomicFeatures::genes(txdb)
  g$symbol <- unname(AnnotationDbi::mapIds(org.Hs.eg.db::org.Hs.eg.db, g$gene_id, "SYMBOL", "ENTREZID", multiVals = "first"))
  g <- GenomeInfoDb::keepStandardChromosomes(g, pruning.mode = "coarse"); g <- g[!is.na(g$symbol) & !duplicated(g$symbol)]
  tx <- unlist(GenomicFeatures::transcriptsBy(txdb, "gene")); tx$gene_id <- names(tx)
  prom <- trim(GenomicRanges::promoters(tx, upstream = CFG$prom_up, downstream = CFG$prom_down))
  prom$symbol <- g$symbol[match(prom$gene_id, g$gene_id)]
  fl <- trim(resize(g, width(g) + 2 * CFG$gene_window, fix = "center"))
  g$n_probes_window <- countOverlaps(fl, anno); g$length <- width(g)
  list(genes = g, prom = prom[!is.na(prom$symbol)])
})
assign_genes <- function(dmr, GA) {
  if (is.null(dmr) || !length(dmr)) return(data.frame())
  ex <- trim(resize(dmr, width(dmr) + 2 * CFG$gene_window, fix = "center"))
  ov <- findOverlaps(ex, GA$genes); q <- queryHits(ov); s <- subjectHits(ov)
  if (!length(q)) return(data.frame())
  sym <- GA$genes$symbol[s]; key <- paste(q, sym)
  po <- findOverlaps(dmr, GA$prom); pk <- paste(queryHits(po), GA$prom$symbol[subjectHits(po)])
  bo <- findOverlaps(dmr, GA$genes); bk <- paste(queryHits(bo), GA$genes$symbol[subjectHits(bo)])
  cls <- ifelse(key %in% pk, "promoter", ifelse(key %in% bk, "gene_body", "flank"))
  data.frame(dmr_id = dmr$dmr_id[q], symbol = sym, region_class = cls,
             distance_bp = as.integer(GenomicRanges::distance(dmr[q], GA$genes[s])),
             chr = as.character(seqnames(dmr))[q], start = start(dmr)[q], end = end(dmr)[q], no.cpgs = dmr$no.cpgs[q],
             meandiff = dmr$meandiff[q], maxdiff = dmr$maxdiff[q], min_smoothed_fdr = dmr$min_smoothed_fdr[q], Stouffer = dmr$Stouffer[q],
             stringsAsFactors = FALSE)
}

# --- 6. RUN ONE SPECIFICATION FOR ONE COHORT ---------------------------------
get_prepped <- function(ctx, patients, strategy, qc) {      # keep only the last prepared matrix in memory
  key <- paste(strategy, qc, length(patients), patients[1], patients[length(patients)])
  if (!identical(ctx$env$key, key)) { ctx$env$val <- NULL; gc(); ctx$env$val <- prep_meth(ctx$beta, patients, strategy, qc, ctx$anno); ctx$env$key <- key }
  ctx$env$val
}
run_spec <- function(id, spec, ctx, GA) cached(paste0("spec_", ctx$cancer, "_", id, "_", cfg_tag()), function() {
  msg(ctx$cancer, " | spec ", id)
  meta <- if (spec$expr == "legacy") ctx$meta_legacy else ctx$meta_v2
  design <- build_design(meta, spec); cnt <- ctx$counts[, meta$barcode_expr]
  if (spec$expr == "legacy") de <- de_legacy(cnt, design) else {
    r <- de_voom(cnt, design, ctx$keep_v2); de <- r$tt
    if (spec$cn && !is.null(ctx$cn)) { cn <- ctx$cn[, match(meta$patient, colnames(ctx$cn)), drop = FALSE]; colnames(cn) <- meta$barcode_expr; de <- de_cn(r$v, design, cn, de) }
  }
  dkey <- paste("dmr", ctx$cancer, spec$expr == "legacy", spec$prolif, spec$purity, spec$subtype, spec$meth, spec$qc, CFG$meth_fdr, CFG$max_na_primary, CFG$myc_q, sep = "_")
  dm <- cached(dkey, function() {
    pm <- get_prepped(ctx, meta$patient, spec$meth, spec$qc)
    r <- call_dmrs(Mval(pm$beta), design); r$qc <- pm$qc; r$n_probes_tested <- nrow(pm$beta); r })
  hy <- filter_dmrs(dm$dmr, spec$filt, "hypo"); hr <- filter_dmrs(dm$dmr, spec$filt, "hyper")
  ph <- assign_genes(hy, GA); pr <- assign_genes(hr, GA)
  lf <- CFG$de_lfc; fdr <- CFG$de_fdr
  up <- de$gene[de$logFC >= lf & de$adj.P.Val < fdr]; dn <- de$gene[de$logFC <= -lf & de$adj.P.Val < fdr]
  list(id = id, spec = spec, cancer = ctx$cancer, n_samples = c(high = sum(meta$group == "hi"), low = sum(meta$group == "lo")),
       de = de, up = up, down = dn, dmr_all = dm$dmr, n_sig_cpg = dm$n_sig_cpg, cpg = dm$cpg, qc = dm$qc, n_probes_tested = dm$n_probes_tested,
       hypo = hy, hyper = hr, pairs_hypo = ph, pairs_hyper = pr,
       genes_hypo = unique(ph$symbol), genes_hyper = unique(pr$symbol),
       cand = intersect(up, ph$symbol), quad = list(up_hypo = intersect(up, ph$symbol), up_hyper = intersect(up, pr$symbol),
                                                    down_hypo = intersect(dn, ph$symbol), down_hyper = intersect(dn, pr$symbol)))
})

# --- 7. COMPARISON OF SPECIFICATIONS (v1 -> v2, with / without proliferation) --
jacc <- function(a, b) if (!length(union(a, b))) NA_real_ else length(intersect(a, b)) / length(union(a, b))
summarise_specs <- function(R) {
  long <- do.call(rbind, lapply(names(SPECS), function(id) do.call(rbind, lapply(CFG$cancers, function(cn) {
    r <- R[[cn]][[id]]
    data.frame(spec = id, cancer = cn, n_high = r$n_samples[["high"]], n_low = r$n_samples[["low"]], genes_tested = nrow(r$de),
               up = length(r$up), down = length(r$down), probes_tested = r$n_probes_tested, sig_cpgs = r$n_sig_cpg,
               hypo_DMRs_used = length(r$hypo), hyper_DMRs_used = length(r$hyper), genes_near_hypo = length(r$genes_hypo),
               candidates = length(r$cand), up_hypo = length(r$quad$up_hypo), up_hyper = length(r$quad$up_hyper),
               down_hypo = length(r$quad$down_hypo), down_hyper = length(r$quad$down_hyper), stringsAsFactors = FALSE) }))))
  tri <- lapply(names(SPECS), function(id) Reduce(intersect, lapply(CFG$cancers, function(cn) R[[cn]][[id]]$cand)))
  names(tri) <- names(SPECS)
  sig <- do.call(rbind, lapply(names(SPECS), function(id) { t3 <- tri[[id]]
  data.frame(spec = id, three_way_n = length(t3), three_way_excl_MYC = length(setdiff(t3, "MYC")), retained_of_15 = length(intersect(t3, SIG15)),
             retained = paste(intersect(SIG15, t3), collapse = ";"), lost = paste(setdiff(SIG15, t3), collapse = ";"),
             gained = paste(setdiff(t3, SIG15), collapse = ";"),
             jaccard_vs_L0 = if ("L0_legacy" %in% names(tri)) jacc(t3, tri$L0_legacy) else NA, jaccard_vs_primary = jacc(t3, tri[[PRIMARY_ID]]), stringsAsFactors = FALSE) }))
  list(long = long, signature = sig, tri = tri)
}
sig_gene_status <- function(R) {
  do.call(rbind, lapply(names(SPECS), function(id) do.call(rbind, lapply(CFG$cancers, function(cn) { r <- R[[cn]][[id]]; d <- r$de[match(SIG15, r$de$gene), ]
  data.frame(spec = id, cancer = cn, gene = SIG15, tested = !is.na(d$logFC), logFC = d$logFC, adj_P = d$adj.P.Val,
             up = SIG15 %in% r$up, near_hypoDMR = SIG15 %in% r$genes_hypo, candidate = SIG15 %in% r$cand, stringsAsFactors = FALSE) }))))
}
logfc_concordance <- function(R) {
  do.call(rbind, lapply(CFG$cancers, function(cn) { a <- R[[cn]][[PRIMARY_ID]]$de; do.call(rbind, lapply(setdiff(names(SPECS), PRIMARY_ID), function(id) {
    b <- R[[cn]][[id]]$de; k <- intersect(a$gene, b$gene)
    data.frame(cancer = cn, spec = id, n_genes = length(k), spearman_logFC = stats::cor(a$logFC[match(k, a$gene)], b$logFC[match(k, b$gene)], method = "spearman"),
               jaccard_up = jacc(R[[cn]][[PRIMARY_ID]]$up, R[[cn]][[id]]$up), jaccard_candidates = jacc(R[[cn]][[PRIMARY_ID]]$cand, R[[cn]][[id]]$cand)) })) }))
}

# --- 8. OVERLAP STATISTICS WITH A CORRECT UNIVERSE + MATCHED NULL --------------
eligible_universe <- function(r, GA) intersect(r$de$gene, GA$genes$symbol[GA$genes$n_probes_window > 0])
overlap_tests <- function(R, GA, id = PRIMARY_ID) {
  per <- do.call(rbind, lapply(CFG$cancers, function(cn) { r <- R[[cn]][[id]]; U <- eligible_universe(r, GA)
  u <- intersect(r$up, U); d <- intersect(r$genes_hypo, U); k <- length(intersect(u, d)); N <- length(U)
  data.frame(cancer = cn, universe = N, upregulated = length(u), dmr_proximal = length(d), overlap = k, expected = length(u) * length(d) / N,
             fold = k / (length(u) * length(d) / N), hypergeom_p = stats::phyper(k - 1, length(u), N - length(u), length(d), lower.tail = FALSE)) }))
  U3 <- Reduce(intersect, lapply(CFG$cancers, function(cn) eligible_universe(R[[cn]][[id]], GA)))
  cl <- lapply(CFG$cancers, function(cn) intersect(R[[cn]][[id]]$cand, U3)); names(cl) <- CFG$cancers
  pw <- do.call(rbind, lapply(combn(CFG$cancers, 2, simplify = FALSE), function(p) { a <- cl[[p[1]]]; b <- cl[[p[2]]]; k <- length(intersect(a, b)); N <- length(U3)
  data.frame(pair = paste(p, collapse = "-"), universe = N, overlap = k, expected = length(a) * length(b) / N,
             hypergeom_p = stats::phyper(k - 1, length(a), N - length(a), length(b), lower.tail = FALSE)) }))
  list(per_cancer = per, pairwise = pw, universe3 = U3)
}
matched_null <- function(R, GA, id = PRIMARY_ID, nperm = CFG$n_perm, drop = character(0), label = "matched") {
  set.seed(CFG$seed)
  U <- Reduce(intersect, lapply(CFG$cancers, function(cn) eligible_universe(R[[cn]][[id]], GA))); U <- setdiff(U, drop)
  gi <- match(U, GA$genes$symbol)
  ave <- rowMeans(sapply(CFG$cancers, function(cn) R[[cn]][[id]]$de$AveExpr[match(U, R[[cn]][[id]]$de$gene)]))
  tert <- function(x) as.integer(cut(rank(x, ties.method = "first"), 3, labels = FALSE))
  strat <- paste(tert(GA$genes$n_probes_window[gi]), tert(GA$genes$length[gi]), tert(ave))
  idx <- split(seq_along(U), strat)
  obs_l <- lapply(CFG$cancers, function(cn) intersect(setdiff(R[[cn]][[id]]$cand, "MYC"), U))
  obs <- length(Reduce(intersect, obs_l))
  need <- lapply(obs_l, function(l) table(factor(strat[match(l, U)], levels = names(idx))))
  draw_m <- function(nd) unlist(lapply(names(idx), function(s) if (nd[[s]] > 0) idx[[s]][sample.int(length(idx[[s]]), nd[[s]])]))
  null_m <- replicate(nperm, length(Reduce(intersect, lapply(need, draw_m))))
  null_u <- replicate(nperm, length(Reduce(intersect, lapply(obs_l, function(l) sample.int(length(U), length(l))))))
  data.frame(null = c("uniform", label), universe = length(U), observed_overlap_excl_MYC = obs,
             null_mean = c(mean(null_u), mean(null_m)), null_max = c(max(null_u), max(null_m)),
             empirical_p = c((1 + sum(null_u >= obs)) / (nperm + 1), (1 + sum(null_m >= obs)) / (nperm + 1)))
}

# --- 9. DMR DIAGNOSTICS: effect sizes, thresholds, LIHC disparity -------------
dmr_distribution <- function(R, id = PRIMARY_ID) {
  do.call(rbind, lapply(CFG$cancers, function(cn) { g <- R[[cn]][[id]]$dmr_all; if (is.null(g) || !length(g)) return(NULL); h <- g[g$meandiff < 0]
  if (!length(h)) return(NULL)
  q <- function(x) unname(stats::quantile(x, c(.5, .9), na.rm = TRUE))
  data.frame(cancer = cn, n_DMR_all = length(g), n_hypo = length(h), n_hypo_filtered = length(R[[cn]][[id]]$hypo),
             median_abs_meandiff = q(abs(h$meandiff))[1], q90_abs_meandiff = q(abs(h$meandiff))[2],
             frac_ge_0.05 = mean(abs(h$meandiff) >= .05), frac_ge_0.10 = mean(abs(h$meandiff) >= .10), frac_ge_0.20 = mean(abs(h$meandiff) >= .20),
             median_maxdiff_abs = stats::median(abs(h$maxdiff)), median_cpgs = stats::median(h$no.cpgs), frac_exactly_2_cpgs = mean(h$no.cpgs == 2),
             median_width_bp = stats::median(width(h)), median_min_smoothed_fdr = stats::median(h$min_smoothed_fdr), max_min_smoothed_fdr = max(h$min_smoothed_fdr),
             median_Stouffer = stats::median(h$Stouffer)) }))
}
threshold_grid <- function(R, GA, id = PRIMARY_ID) {
  grid <- expand.grid(metric = c("meandiff", "maxdiff"), min_delta = c(0, .025, .05, .10, .20), min_cpgs = c(2, 3, 5), stringsAsFactors = FALSE)
  rows <- lapply(seq_len(nrow(grid)), function(i) { gp <- grid[i, ]
  per <- lapply(CFG$cancers, function(cn) { r <- R[[cn]][[id]]
  h <- filter_dmrs(r$dmr_all, "primary", "hypo", gp$min_cpgs, gp$min_delta, gp$metric); gs <- unique(assign_genes(h, GA)$symbol)
  list(n = length(h), genes = length(gs), cand = intersect(r$up, gs)) })
  t3 <- Reduce(intersect, lapply(per, `[[`, "cand"))
  data.frame(gp, n_DMR_BRCA = per[[1]]$n, n_DMR_LIHC = per[[2]]$n, n_DMR_COAD = per[[3]]$n,
             cand_BRCA = length(per[[1]]$cand), cand_LIHC = length(per[[2]]$cand), cand_COAD = length(per[[3]]$cand),
             three_way = length(t3), retained_of_15 = length(intersect(t3, SIG15)), retained = paste(intersect(SIG15, t3), collapse = ";")) })
  do.call(rbind, rows)
}
meth_variability <- function(ctx) {
  pm <- get_prepped(ctx, ctx$meta_v2$patient, "mean5", TRUE)$beta; g <- ctx$meta_v2$group
  sd_p <- matrixStats::rowSds(pm, na.rm = TRUE); d <- rowMeans(pm[, g == "hi"], na.rm = TRUE) - rowMeans(pm[, g == "lo"], na.rm = TRUE)
  data.frame(cancer = ctx$cancer, n_samples = ncol(pm), n_probes = nrow(pm), median_probe_sd = stats::median(sd_p, na.rm = TRUE), q90_probe_sd = unname(stats::quantile(sd_p, .9, na.rm = TRUE)),
             mean_beta_low = mean(pm[, g == "lo"], na.rm = TRUE), mean_beta_high = mean(pm[, g == "hi"], na.rm = TRUE),
             frac_probes_abs_delta_ge_0.05 = mean(abs(d) >= .05, na.rm = TRUE), median_abs_delta = stats::median(abs(d), na.rm = TRUE),
             median_purity = stats::median(ctx$meta_v2$purity), sd_purity = stats::sd(ctx$meta_v2$purity),
             sd_prolif_z = stats::sd(ctx$meta_v2$prolif_zmean), stringsAsFactors = FALSE)
}
inflation_lambda <- function(R, id = PRIMARY_ID) do.call(rbind, lapply(CFG$cancers, function(cn) { p <- R[[cn]][[id]]$cpg$rawpval
data.frame(cancer = cn, n_cpg = length(p), lambda_gc = stats::median(stats::qchisq(1 - p, 1), na.rm = TRUE) / stats::qchisq(.5, 1)) }))
downsample_dmrs <- function(ctx, n_per_group, draws) {
  meta <- ctx$meta_v2; pm <- get_prepped(ctx, meta$patient, "mean5", TRUE)$beta
  do.call(rbind, lapply(seq_len(draws), function(d) cached(paste0("down_", ctx$cancer, "_", n_per_group, "_", d, "_", cfg_tag()), function() {
    set.seed(CFG$seed + d); i <- c(sample(which(meta$group == "hi"), n_per_group), sample(which(meta$group == "lo"), n_per_group))
    mm <- meta[i, ]; r <- call_dmrs(Mval(pm[, mm$patient]), build_design(mm, SPECS[[PRIMARY_ID]]))
    h <- filter_dmrs(r$dmr, "primary", "hypo")
    data.frame(cancer = ctx$cancer, draw = d, n_per_group = n_per_group, sig_cpgs = r$n_sig_cpg, hypo_DMRs_filtered = length(h),
               hypo_DMRs_unfiltered = length(filter_dmrs(r$dmr, "none", "hypo"))) })))
}

# --- 10. METHYLATION <-> EXPRESSION IN MATCHED TUMOURS (R1.5 / R2.5) ----------
rowz <- function(Y) {
  s <- matrixStats::rowSds(Y)
  s[s == 0 | is.na(s)] <- 1
  (Y - rowMeans(Y)) / s
}
resid_rows <- function(Y, X) {
  out <- Y - (Y %*% X) %*% solve(crossprod(X)) %*% t(X)
  dimnames(out) <- dimnames(Y)
  out
}
dmr_mean_beta <- function(ctx, hy) {
  if (is.null(hy) || !length(hy)) return(matrix(numeric(0), 0, ncol(ctx$beta), dimnames = list(character(0), colnames(ctx$beta))))
  ov <- findOverlaps(ctx$anno, hy); pn <- names(ctx$anno)[queryHits(ov)]; di <- as.character(hy$dmr_id[subjectHits(ov)])
  ok <- pn %in% rownames(ctx$beta); pn <- pn[ok]; di <- di[ok]; B <- ctx$beta[pn, , drop = FALSE]
  S <- rowsum(replace(B, is.na(B), 0), di); N <- rowsum(1 * !is.na(B), di); S / N
}
meth_expr_cor <- function(ctx, r) {
  pr <- r$pairs_hypo; pr <- pr[pr$symbol %in% rownames(ctx$lcpm), ]; if (!nrow(pr)) return(NULL)
  m <- ctx$co$matched; n <- nrow(m)
  Dm <- dmr_mean_beta(ctx, r$hypo); pr <- pr[as.character(pr$dmr_id) %in% rownames(Dm), ]
  if (!nrow(pr)) return(NULL)
  E <- ctx$lcpm[unique(pr$symbol), m$barcode_expr, drop = FALSE]
  rk <- function(Y) {
    out <- t(apply(Y, 1, rank, ties.method = "average"))
    if (nrow(Y) == 1) out <- matrix(out, nrow = 1)
    dimnames(out) <- dimnames(Y)
    out
  }
  Rb <- rk(Dm[unique(as.character(pr$dmr_id)), , drop = FALSE]); Re <- rk(E)
  X1 <- cbind(1, as.numeric(scale(ctx$scores$zmean[match(m$barcode_expr, rownames(ctx$scores))])), as.numeric(scale(ctx$purity_all[m$patient])))
  X2 <- cbind(X1, as.numeric(scale(ctx$lcpm["MYC", m$barcode_expr])))
  cor_pairs <- function(A, B, df) {
    rho <- rowSums(rowz(A)[as.character(pr$dmr_id), , drop = FALSE] * rowz(B)[pr$symbol, , drop = FALSE]) / (n - 1)
    rho <- pmin(pmax(rho, -0.999999), 0.999999)
    tt <- rho * sqrt(df / (1 - rho^2))
    list(rho = rho, p = 2 * stats::pt(-abs(tt), df))
  }
  a0 <- cor_pairs(Rb, Re, n - 2)
  a1 <- cor_pairs(resid_rows(Rb, X1), resid_rows(Re, X1), n - 2 - 2)
  a2 <- cor_pairs(resid_rows(Rb, X2), resid_rows(Re, X2), n - 2 - 3)
  pr$n <- n; pr$rho_raw <- a0$rho; pr$p_raw <- a0$p; pr$rho_adj_prolif_purity <- a1$rho; pr$p_adj <- a1$p
  pr$rho_adj_prolif_purity_MYC <- a2$rho; pr$p_adj_MYC <- a2$p
  pr$q_raw <- bh(pr$p_raw); pr$q_adj <- bh(pr$p_adj); pr$q_adj_MYC <- bh(pr$p_adj_MYC)
  pr$supports_hypo_activation <- pr$rho_adj_prolif_purity < 0 & pr$q_adj < 0.05
  pr$cancer <- ctx$cancer
  pr$rho_adj_CN <- NA_real_; pr$p_adj_CN <- NA_real_
  if (!is.null(ctx$cn)) for (i in which(pr$symbol %in% rownames(ctx$cn))) {
    cn <- ctx$cn[pr$symbol[i], ]; ok <- !is.na(cn) & is.finite(cn); if (sum(ok) < 50 || stats::sd(cn[ok]) == 0) next
    Xc <- cbind(X1[ok, ], pmin(cn[ok], 6)); b <- rank(Dm[as.character(pr$dmr_id[i]), ok]); e <- rank(E[pr$symbol[i], ok])
    rb <- b - Xc %*% solve(crossprod(Xc), crossprod(Xc, b)); re <- e - Xc %*% solve(crossprod(Xc), crossprod(Xc, e))
    ct <- stats::cor.test(as.numeric(rb), as.numeric(re)); pr$rho_adj_CN[i] <- unname(ct$estimate); pr$p_adj_CN[i] <- ct$p.value
  }
  pr
}
meth_expr_summaries <- function(mc) {
  sig <- mc[mc$symbol %in% SIG15, ]
  gene_level <- do.call(rbind, lapply(split(sig, list(sig$cancer, sig$symbol), drop = TRUE), function(d)
    data.frame(cancer = d$cancer[1], gene = d$symbol[1], n_DMRs = nrow(d), mean_rho_raw = mean(d$rho_raw), mean_rho_adj = mean(d$rho_adj_prolif_purity),
               mean_rho_adj_MYC = mean(d$rho_adj_prolif_purity_MYC), n_supporting = sum(d$supports_hypo_activation),
               classes = paste(sort(unique(d$region_class)), collapse = ";"), best_rho_adj = min(d$rho_adj_prolif_purity))))
  by_class <- do.call(rbind, lapply(split(mc, list(mc$cancer, mc$region_class), drop = TRUE), function(d)
    data.frame(cancer = d$cancer[1], region_class = d$region_class[1], n_pairs = nrow(d), median_rho_adj = stats::median(d$rho_adj_prolif_purity),
               frac_supporting = mean(d$supports_hypo_activation), frac_positive_sig = mean(d$rho_adj_prolif_purity > 0 & d$q_adj < .05))))
  list(gene_level = gene_level, by_class = by_class)
}

# --- 11. COPY NUMBER (R1.6 / R2.6) --------------------------------------------
cn_module <- function(ctx, r_primary, r_cn) {
  if (is.null(ctx$cn)) return(NULL)
  m <- ctx$co$matched; meta <- ctx$meta_v2; genes <- intersect(SIG15, rownames(ctx$cn))
  if (!length(genes)) return(NULL)
  cn <- ctx$cn[genes, , drop = FALSE]; grp <- meta$group[match(m$patient, meta$patient)]
  X1 <- cbind(1, as.numeric(scale(ctx$scores$zmean[match(m$barcode_expr, rownames(ctx$scores))])), as.numeric(scale(ctx$purity_all[m$patient])))
  status <- do.call(rbind, lapply(genes, function(g) { c_g <- cn[g, ]; ok <- !is.na(c_g)
  hi <- c_g[ok & grp %in% "hi"]; lo <- c_g[ok & grp %in% "lo"]
  e <- ctx$lcpm[g, m$barcode_expr]; sp <- suppressWarnings(stats::cor(c_g, e, method = "spearman", use = "pair"))
  pe <- resid_rows(rbind(rank(e[ok])), X1[ok, ]); pc <- resid_rows(rbind(rank(c_g[ok])), X1[ok, ])
  data.frame(cancer = ctx$cancer, gene = g, n_with_CN = sum(ok), median_CN = stats::median(c_g, na.rm = TRUE),
             pct_gain_CN_ge3 = 100 * mean(c_g[ok] >= 3), pct_high_gain_CN_ge5 = 100 * mean(c_g[ok] >= 5),
             pct_gain_MYChigh = 100 * mean(hi >= 3), pct_gain_MYClow = 100 * mean(lo >= 3),
             p_gain_high_vs_low = tryCatch(stats::fisher.test(table(c(hi, lo) >= 3, rep(c("hi", "lo"), c(length(hi), length(lo)))))$p.value, error = function(e) NA),
             rho_CN_expression = sp, rho_CN_expression_adj = suppressWarnings(stats::cor(as.numeric(pe), as.numeric(pc)))) }))
  eff <- merge(r_primary$de[r_primary$de$gene %in% SIG15, c("gene", "logFC", "adj.P.Val")], r_cn$de[r_cn$de$gene %in% SIG15, c("gene", "logFC", "adj.P.Val", "cn_adjusted")],
               by = "gene", suffixes = c("_noCN", "_CNadj")); eff$cancer <- ctx$cancer; eff$logFC_change_pct <- 100 * (eff$logFC_CNadj - eff$logFC_noCN) / abs(eff$logFC_noCN)
  cn8 <- intersect(GENES_8Q24, rownames(ctx$cn)); cor8 <- stats::cor(t(ctx$cn[cn8, , drop = FALSE]), use = "pair", method = "spearman")
  ph <- r_primary$pairs_hypo; ph <- ph[ph$symbol %in% genes, ]; cm <- NULL
  if (nrow(ph)) {
    Dm <- dmr_mean_beta(ctx, r_primary$hypo); ph <- ph[as.character(ph$dmr_id) %in% rownames(Dm), ]
    if (nrow(ph)) {
      cm <- do.call(rbind, lapply(seq_len(nrow(ph)), function(i) {
        b <- Dm[as.character(ph$dmr_id[i]), ]; c_g <- pmin(ctx$cn[ph$symbol[i], ], 6); my <- ctx$lcpm["MYC", m$barcode_expr]; ok <- !is.na(c_g) & !is.na(b)
        if (sum(ok) < 10) return(NULL)
        ct <- suppressWarnings(tryCatch(stats::cor.test(b[ok], c_g[ok], method = "spearman"), error = function(e) list(estimate = NA, p.value = NA)))
        f <- stats::lm(b[ok] ~ as.numeric(scale(my[ok])) + c_g[ok])
        sm_c <- summary(f)$coefficients
        data.frame(cancer = ctx$cancer, gene = ph$symbol[i], dmr_id = ph$dmr_id[i], region_class = ph$region_class[i], rho_beta_CN = unname(ct$estimate), p_beta_CN = ct$p.value,
                   beta_per_SD_MYC_adj_CN = if (nrow(sm_c) >= 2) unname(sm_c[2, 1]) else NA_real_,
                   p_MYC_adj_CN = if (nrow(sm_c) >= 2) unname(sm_c[2, 4]) else NA_real_, row.names = NULL)
      }))
    }
  }
  list(status = status, effect = eff, cn_cor_8q24 = data.frame(cancer = ctx$cancer, gene = rownames(cor8), cor8), cn_vs_meth = cm)
}
signature_excluding <- function(R, GA) {
  chr8q <- GA$genes$symbol[as.character(seqnames(GA$genes)) == "chr8" & start(GA$genes) > 43e6]
  vars <- list(none = character(0), drop_8q24_cluster = GENES_8Q24, drop_all_chr8q = chr8q)
  do.call(rbind, lapply(c(PRIMARY_ID, if ("P_CNadj" %in% names(SPECS)) "P_CNadj"), function(id) do.call(rbind, lapply(names(vars), function(v) {
    cl <- lapply(CFG$cancers, function(cn) setdiff(R[[cn]][[id]]$cand, vars[[v]])); t3 <- Reduce(intersect, cl)
    data.frame(spec = id, excluded = v, n_excluded_genes = length(vars[[v]]), cand_BRCA = length(cl[[1]]), cand_LIHC = length(cl[[2]]), cand_COAD = length(cl[[3]]),
               three_way = length(t3), genes = paste(t3, collapse = ";"), stringsAsFactors = FALSE) }))))
}

# --- 12. MSigDB MYC SIGNATURES + INDEPENDENCE FROM MYC-TARGET SCORE (R1.7) ----
msig_overlap <- function(sets, sig_genes, U) {
  if (is.null(sets)) return(NULL)
  do.call(rbind, lapply(names(sets), function(s) { g <- intersect(sets[[s]], U); k <- length(intersect(sig_genes, g))
  data.frame(gene_set = s, set_size_in_universe = length(g), n_signature_genes_in_set = k, signature_genes_in_set = paste(intersect(sig_genes, g), collapse = ";"),
             hypergeom_p = stats::phyper(k - 1, length(g), length(U) - length(g), length(sig_genes), lower.tail = FALSE)) }))
}
signature_independence <- function(ctx) {
  m <- ctx$co$matched; g <- setdiff(SIG15, "MYC"); g <- intersect(g, rownames(ctx$lcpm))
  d <- data.frame(score = colMeans(t(scale(t(ctx$lcpm[g, m$barcode_expr])))), myc = ctx$lcpm["MYC", m$barcode_expr],
                  prolif = ctx$scores$zmean[match(m$barcode_expr, rownames(ctx$scores))], purity = ctx$purity_all[m$patient],
                  myc_targets = ctx$scores$myc_targets[match(m$barcode_expr, rownames(ctx$scores))],
                  cn_myc = if (!is.null(ctx$cn) && "MYC" %in% rownames(ctx$cn)) pmin(ctx$cn["MYC", ], 6) else NA_real_)
  d[] <- lapply(d, function(x) as.numeric(scale(x)))
  fs <- c("score ~ myc", "score ~ prolif", "score ~ myc_targets", "score ~ myc + prolif + purity", "score ~ myc + prolif + purity + myc_targets", "score ~ myc + prolif + purity + myc_targets + cn_myc")
  do.call(rbind, lapply(fs, function(f) { vars <- all.vars(stats::as.formula(f))[-1]; dd <- d[stats::complete.cases(d[, c("score", vars)]), ]
  if (nrow(dd) < 30 || any(vapply(vars, function(v) all(is.na(dd[[v]])), TRUE))) return(NULL)
  fit <- stats::lm(stats::as.formula(f), dd); sm <- summary(fit)
  data.frame(cancer = ctx$cancer, model = f, n = nrow(dd), adj_R2 = sm$adj.r.squared, beta_MYC_per_SD = if ("myc" %in% vars) stats::coef(fit)["myc"] else NA,
             p_MYC = if ("myc" %in% vars) sm$coefficients["myc", 4] else NA, row.names = NULL) }))
}

# --- 13. SURVIVAL: univariate + multivariable Cox, PH test, MYC interaction ----
survival_module <- function(ctx) {
  cl <- ctx$clin; s <- ctx$co$samples; s <- s[s$type == "Tumour" & !duplicated(s$patient), ]
  d <- merge(data.frame(patient = s$patient, barcode = s$barcode), cl[, c("patient", "os_time", "os_event", "age", "sex", "stage_grp", "grade_grp")], by = "patient")
  d <- d[!is.na(d$os_time) & d$os_time > 0 & !is.na(d$os_event), ]; d$age10 <- d$age / 10
  genes <- intersect(SIG15, rownames(ctx$lcpm)); d$myc <- ctx$lcpm["MYC", d$barcode]
  d$myc_bin <- factor(ifelse(d$myc >= stats::median(d$myc), "high", "low"), levels = c("low", "high"))
  covs <- c("age10", "stage_grp", "grade_grp", "sex"); covs <- covs[vapply(covs, function(v) mean(!is.na(d[[v]])) >= .75 && length(unique(stats::na.omit(d[[v]]))) >= 2, TRUE)]
  q <- stats::quantile(d$myc, c(.25, .75)); S <- survival::Surv(d$os_time, d$os_event)
  hr <- function(f, data, term = "g") { s <- summary(f)$coefficients[term, ]; ci <- exp(stats::confint(f)[term, ]); c(HR = unname(exp(s[1])), lo = ci[[1]], hi = ci[[2]], p = unname(s[length(s)])) }
  res <- lapply(genes, function(gn) {
    x <- ctx$lcpm[gn, d$barcode]; dd <- d; dd$g <- as.numeric(scale(x)); dd$hi <- dd$g >= stats::median(dd$g); dd$S <- S
    lr <- survival::survdiff(S ~ hi, data = dd); lrp <- 1 - stats::pchisq(lr$chisq, 1)
    u <- hr(survival::coxph(S ~ g, data = dd), dd)
    fa <- stats::as.formula(paste("S ~ g +", paste(covs, collapse = "+"))); cc <- dd[stats::complete.cases(dd[, c("g", covs)]), ]
    fit <- tryCatch(survival::coxph(fa, data = cc), error = function(e) NULL); a <- rep(NA_real_, 4); zp <- c(NA_real_, NA_real_); full <- NULL
    if (!is.null(fit)) { a <- hr(fit, cc); z <- tryCatch(survival::cox.zph(fit)$table, error = function(e) NULL); if (!is.null(z)) zp <- c(z["g", "p"], z["GLOBAL", "p"])
    sm <- summary(fit)$coefficients; ci <- exp(stats::confint(fit)); full <- data.frame(cancer = ctx$cancer, gene = gn, term = rownames(sm), HR = exp(sm[, 1]), lo = ci[, 1], hi = ci[, 2], p = sm[, ncol(sm)], row.names = NULL) }
    sub <- function(msk) tryCatch(hr(survival::coxph(S[msk] ~ g, data = dd[msk, ]), dd[msk, ])[c("HR", "p")], error = function(e) c(HR = NA, p = NA))
    sh <- sub(dd$myc >= q[2]); sl <- sub(dd$myc <= q[1])
    pint <- tryCatch({ f1 <- survival::coxph(S ~ g * myc_bin, data = dd); f0 <- survival::coxph(S ~ g + myc_bin, data = dd); stats::anova(f0, f1)[2, "Pr(>|Chi|)"] }, error = function(e) NA)
    list(row = data.frame(cancer = ctx$cancer, gene = gn, N = nrow(dd), events = sum(dd$os_event), logrank_p = lrp, HR_uni_perSD = u[["HR"]], HR_uni_lo = u[["lo"]], HR_uni_hi = u[["hi"]], cox_p = u[["p"]],
                          N_adj = nrow(cc), events_adj = sum(cc$os_event), covariates = paste(covs, collapse = "+"), HR_adj_perSD = a[["HR"]], HR_adj_lo = a[["lo"]], HR_adj_hi = a[["hi"]], p_adj = a[["p"]],
                          PH_p_gene = zp[1], PH_p_global = zp[2], HR_MYChigh = sh[["HR"]], p_MYChigh = sh[["p"]], HR_MYClow = sl[["HR"]], p_MYClow = sl[["p"]], p_interaction = pint), full = full) })
  list(table = do.call(rbind, lapply(res, `[[`, "row")), full = do.call(rbind, lapply(res, `[[`, "full")),
       n = data.frame(cancer = ctx$cancer, primary_with_OS = nrow(d), events = sum(d$os_event), complete_case_covariates = sum(stats::complete.cases(d[, covs])), covariates = paste(covs, collapse = "+")), data = d)
}
km_plot <- function(d, gene_expr, gene, cancer, p) {
  d$grp <- factor(ifelse(gene_expr >= stats::median(gene_expr), "High", "Low"), levels = c("Low", "High"))
  f <- survival::survfit(survival::Surv(os_time, os_event) ~ grp, data = d); s <- summary(f, censored = TRUE)
  df <- data.frame(time = s$time, surv = s$surv, grp = sub("grp=", "", s$strata)); df <- rbind(data.frame(time = 0, surv = 1, grp = c("Low", "High")), df)
  ggplot2::ggplot(df, ggplot2::aes(time / 365.25, surv, colour = grp)) + ggplot2::geom_step(linewidth = .8) +
    ggplot2::scale_colour_manual(values = c(Low = "#1F78B4", High = "#E31A1C")) + ggplot2::labs(title = paste(cancer, gene), subtitle = paste("log-rank P =", fmt_p(p)), x = "Years", y = "Overall survival", colour = NULL) + ggplot2::theme_bw()
}

# --- 14. ROC: fixed direction, paired subset, cross-validation (R1.14 / R2.11) -
auc_fast <- function(x, lab) { r <- rank(x); n1 <- sum(lab == 1); n0 <- sum(lab == 0); (sum(r[lab == 1]) - n1 * (n1 + 1) / 2) / (n1 * n0) }
cv_auc <- function(X, y, folds, reps, lambda = 0.01) {
  vapply(seq_len(reps), function(r) { fid <- integer(length(y)); for (cl in unique(y)) fid[y == cl] <- sample(rep_len(seq_len(folds), sum(y == cl)))
  pred <- numeric(length(y)); for (k in seq_len(folds)) { tr <- fid != k
  if (ncol(X) == 1) { fit <- suppressWarnings(stats::glm(y[tr] ~ X[tr, 1], family = stats::binomial())); pred[!tr] <- stats::coef(fit)[[2]] * X[!tr, 1] }
  else { fit <- glmnet::glmnet(X[tr, , drop = FALSE], y[tr], family = "binomial", alpha = 0, lambda = lambda); pred[!tr] <- as.numeric(stats::predict(fit, X[!tr, , drop = FALSE], s = lambda, type = "link")) } }
  auc_fast(pred, y) }, numeric(1))
}
roc_module <- function(ctx) {
  set.seed(CFG$seed); s <- ctx$co$samples; s <- s[s$type %in% c("Tumour", "Normal"), ]; cnt <- ctx$counts[, s$barcode]
  keep <- rowSums(edgeR::cpm(cnt) > 1) >= 10; y <- norm_lib_sizes(edgeR::DGEList(cnt[keep, ]), method = "TMM"); L <- edgeR::cpm(y, log = TRUE, prior.count = 2)
  lab <- as.integer(s$type == "Tumour"); fixed <- apply(L, 1, auc_fast, lab = lab); g <- intersect(SIG15, rownames(L))
  tn <- s[s$type == "Tumour", ]; nn <- s[s$type == "Normal", ]; pp <- intersect(tn$patient, nn$patient)
  tb <- tn$barcode[match(pp, tn$patient)]; nb <- nn$barcode[match(pp, nn$patient)]
  single <- do.call(rbind, lapply(g, function(gn) { ro <- pROC::roc(lab, L[gn, ], levels = c(0, 1), direction = "<", quiet = TRUE); ci <- as.numeric(pROC::ci.auc(ro))
  dif <- L[gn, tb] - L[gn, nb]; pa <- auc_fast(c(L[gn, tb], L[gn, nb]), rep(1:0, each = length(pp)))
  data.frame(cancer = ctx$cancer, gene = gn, n_tumour = sum(lab), n_normal = sum(1 - lab), AUC_fixed = ci[2], lo = ci[1], hi = ci[3], AUC_auto_direction = max(ci[2], 1 - ci[2]),
             n_pairs = length(pp), AUC_paired_subset = pa, median_log2_diff_paired = stats::median(dif), wilcoxon_signed_rank_p = stats::wilcox.test(dif)$p.value) }))
  perm <- vapply(seq_len(CFG$n_random_sets), function(i) mean(sample(fixed, 15)), numeric(1)); obs <- mean(fixed[g])
  permtab <- data.frame(cancer = ctx$cancer, observed_mean_AUC_fixed = obs, random_mean = mean(perm), random_sd = stats::sd(perm), empirical_p = (1 + sum(perm >= obs)) / (1 + length(perm)),
                        observed_mean_AUC_auto = mean(pmax(fixed[g], 1 - fixed[g])))
  X <- t(L[g, ]); Xn <- t(L[setdiff(g, GENES_8Q24), ])
  pg <- intersect(PROLIF26, rownames(L)); sc <- if (length(pg) >= 10) colMeans(t(scale(t(L[pg, ])))) else rep(NA_real_, ncol(L))
  mk <- function(nm, aucs) data.frame(cancer = ctx$cancer, model = nm, cv_auc_mean = mean(aucs), cv_auc_min = min(aucs), cv_auc_max = max(aucs))
  cvt <- rbind(mk("15-gene panel", cv_auc(X, lab, CFG$cv_folds, CFG$cv_repeats)), mk("panel without 8q24 genes", cv_auc(Xn, lab, CFG$cv_folds, CFG$cv_repeats)),
               mk("MYC only", cv_auc(X[, "MYC", drop = FALSE], lab, CFG$cv_folds, CFG$cv_repeats)))
  if (!all(is.na(sc))) cvt <- rbind(cvt, mk("proliferation score only", cv_auc(cbind(sc)[!is.na(sc), , drop = FALSE], lab[!is.na(sc)], CFG$cv_folds, CFG$cv_repeats)))
  rnd <- vapply(seq_len(100), function(i) mean(cv_auc(t(L[sample(rownames(L), 15), ]), lab, CFG$cv_folds, 1)), numeric(1))
  cvt$random_sets_mean_cv_auc <- mean(rnd); cvt$random_sets_q95_cv_auc <- stats::quantile(rnd, .95); cvt$p_vs_random_sets <- vapply(cvt$cv_auc_mean, function(a) (1 + sum(rnd >= a)) / 101, numeric(1))
  list(single = single, perm = permtab, cv = cvt, counts = data.frame(cancer = ctx$cancer, n_tumour = sum(lab), n_normal = sum(1 - lab), n_paired_patients = length(pp)), fixed_all = fixed)
}

# --- 15. DepMap: lineage-adjusted dependency models (R1.9 / R2.8 / R2.9) -------
read_depmap_wide <- function(path, symbols) {
  hdr <- names(data.table::fread(path, nrows = 0)); k <- min(8, length(hdr))
  head8 <- data.table::fread(path, nrows = 20, select = seq_len(k), data.table = FALSE)
  id_i <- which(vapply(head8, function(x) all(grepl("^ACH-", as.character(x))), TRUE))[1]
  if (is.na(id_i)) stop("no ModelID (ACH-) column found in ", basename(path))
  def_i <- which(hdr == "IsDefaultEntryForModel"); sym <- sub(" \\(.*\\)$", "", hdr)
  gi <- which(sym %in% symbols & !duplicated(sym)); sel <- sort(unique(c(id_i, def_i, gi)))
  x <- data.table::fread(path, select = sel, data.table = FALSE)
  if (length(def_i)) x <- x[x[[match(def_i, sel)]] %in% c("Yes", "TRUE", "True", TRUE), , drop = FALSE]
  ids <- as.character(x[[match(id_i, sel)]]); gcols <- match(gi, sel); m <- as.matrix(x[, gcols, drop = FALSE]); rownames(m) <- ids
  colnames(m) <- sym[gi]; m[!duplicated(ids), , drop = FALSE]
}
depmap_module <- function(hallmark) {
  d <- CFG$depmap_dir; if (is.null(d) || !file.exists(file.path(d, "CRISPRGeneEffect.csv"))) { msg("DepMap files not found; skipping DepMap module"); return(NULL) }
  model <- data.table::fread(file.path(d, "Model.csv"), data.table = FALSE)
  ge <- read_depmap_wide(file.path(d, "CRISPRGeneEffect.csv"), c("MYC", "BYSL", "BOP1", "SLC7A1", "FOXK1", "FOXK2", "CHD7", "MLLT10", "ZBTB10", "PRKAR1B", "FCHSD1"))
  myc_set <- if (!is.null(hallmark)) hallmark[["HALLMARK_MYC_TARGETS_V1"]] else character(0)
  ex <- read_depmap_wide(file.path(d, "OmicsExpressionTPMLogp1HumanAllGenes.csv"), c("MYC", "FOXK2", myc_set))
  mt <- if (length(myc_set) > 10) rowMeans(scale(ex[, intersect(myc_set, colnames(ex)), drop = FALSE])) else setNames(rep(NA_real_, nrow(ex)), rownames(ex))
  cnf <- file.path(d, "OmicsCNGene.csv"); cnv <- NULL
  if (file.exists(cnf)) { cm <- tryCatch(read_depmap_wide(cnf, "MYC"), error = function(e) NULL); if (!is.null(cm) && "MYC" %in% colnames(cm)) cnv <- setNames(cm[, "MYC"], rownames(cm)) }
  common <- Reduce(intersect, list(rownames(ge), rownames(ex), model$ModelID)); md <- model[match(common, model$ModelID), ]
  df <- data.frame(ModelID = common, lineage = md$OncotreeLineage, medium = md$OnboardedMedia, myc_mrna = ex[common, "MYC"], myc_targets = mt[common],
                   myc_cn = if (!is.null(cnv)) cnv[common] else NA_real_, foxk2_expr = ex[common, "FOXK2"], stringsAsFactors = FALSE)
  genes <- intersect(c("MYC", "BYSL", "BOP1", "SLC7A1", "FOXK1", "CHD7", "MLLT10", "ZBTB10", "PRKAR1B", "FCHSD1"), colnames(ge))
  big <- names(which(table(df$lineage) >= 20)); preds <- c(myc_mrna = "MYC mRNA", myc_targets = "MYC target score", myc_cn = "MYC copy number")
  rows <- list()
  for (g in genes) { df$y <- ge[common, g]
  for (pn in names(preds)) { if (all(is.na(df[[pn]]))) next; dd <- df[stats::complete.cases(df[, c("y", pn, "lineage")]), ]
  ct <- stats::cor.test(dd$y, dd[[pn]], method = "spearman", exact = FALSE)
  rows[[length(rows) + 1]] <- data.frame(gene = g, predictor = preds[[pn]], model = "pooled Spearman", lineage = "all", estimate = unname(ct$estimate), p = ct$p.value, n = nrow(dd))
  dl <- dd[dd$lineage %in% big, ]; f <- stats::lm(stats::as.formula(paste("y ~", pn, "+ lineage")), dl)
  rows[[length(rows) + 1]] <- data.frame(gene = g, predictor = preds[[pn]], model = "lm: Chronos ~ predictor + lineage", lineage = "all (lineages >= 20 lines)", estimate = stats::coef(f)[[2]], p = summary(f)$coefficients[2, 4], n = nrow(dl))
  for (ln in c("Breast", "Bowel", "Liver", setdiff(big, c("Breast", "Bowel", "Liver")))) { dx <- dd[dd$lineage == ln, ]; if (nrow(dx) < 15) next
  ctl <- stats::cor.test(dx$y, dx[[pn]], method = "spearman", exact = FALSE)
  rows[[length(rows) + 1]] <- data.frame(gene = g, predictor = preds[[pn]], model = "within-lineage Spearman", lineage = ln, estimate = unname(ctl$estimate), p = ctl$p.value, n = nrow(dx)) } } }
  lin <- do.call(rbind, rows); lin$BH_q <- bh(lin$p)
  floor_tab <- data.frame(gene = genes, frac_lines_Chronos_lt_minus0.5 = vapply(genes, function(g) mean(ge[common, g] < -0.5, na.rm = TRUE), numeric(1)),
                          sd_chronos = vapply(genes, function(g) stats::sd(ge[common, g], na.rm = TRUE), numeric(1)))
  fx <- NULL; if ("FOXK1" %in% genes && "FOXK2" %in% colnames(ge)) { df$y <- ge[common, "FOXK1"]; df$foxk2_chronos <- ge[common, "FOXK2"]; dd <- df[df$lineage %in% big, ]
  fit <- stats::lm(y ~ scale(myc_mrna) + scale(foxk2_expr) + scale(foxk2_chronos) + lineage, dd); sm <- as.data.frame(summary(fit)$coefficients)[1:4, ]; fx <- data.frame(term = rownames(sm), sm, row.names = NULL) }
  sm_t <- NULL; if ("SLC7A1" %in% genes) { df$y <- ge[common, "SLC7A1"]; mm <- names(which(table(df$medium) >= 5)); dd <- df[df$medium %in% mm & df$lineage %in% big, ]
  fit <- stats::lm(y ~ medium + lineage, dd); s2 <- as.data.frame(summary(fit)$coefficients); sm_t <- data.frame(term = rownames(s2), s2, kruskal_p_medium = stats::kruskal.test(y ~ medium, dd)$p.value, row.names = NULL) }
  list(lineage = lin, floor = floor_tab, foxk2 = fx, slc7a1_medium = sm_t)
}

# --- 16. PROLIFERATION vs MYC, SAMPLE FLOW ------------------------------------
prolif_group_table <- function(ctx) {
  do.call(rbind, lapply(c("raw", "zmean", "pc1", "gsva"), function(sn) { meta <- if (sn == "raw") ctx$meta_legacy else ctx$meta_v2; v <- meta[[paste0("prolif_", sn)]]
  if (all(is.na(v))) return(NULL); all_t <- if (sn == "raw") NA else stats::cor(ctx$lcpm["MYC", rownames(ctx$scores)], ctx$scores[[sn]], method = "spearman", use = "pair")
  data.frame(cancer = ctx$cancer, score = sn, median_low = stats::median(v[meta$group == "lo"]), median_high = stats::median(v[meta$group == "hi"]),
             wilcoxon_p = stats::wilcox.test(v[meta$group == "hi"], v[meta$group == "lo"])$p.value, spearman_MYC_vs_score_all_tumours = all_t) }))
}
sample_flow <- function(ctx, sv_n) {
  s <- ctx$co$samples; m <- ctx$co$matched; a <- ctx$meta_v2; b <- ctx$meta_legacy
  data.frame(cancer = ctx$cancer, expression_files = unname(ctx$co$n_files["expression"]), expression_primary_tumours = sum(s$type == "Tumour"), expression_solid_normals = sum(s$type == "Normal"),
             methylation_files = unname(ctx$co$n_files["methylation"]), matched_expr_meth_patients = nrow(m), MYC_high_v2 = sum(a$group == "hi"), MYC_low_v2 = sum(a$group == "lo"),
             stratified_v1 = nrow(b), stratified_overlap_v1_v2 = length(intersect(a$patient, b$patient)), with_CPE_purity = sum(!a$purity_imputed), CPE_imputed = sum(a$purity_imputed),
             with_copy_number = if (is.null(ctx$cn)) NA else sum(colSums(!is.na(ctx$cn)) > 0), survival_primary_with_OS = sv_n$primary_with_OS, survival_events = sv_n$events,
             survival_complete_case_covariates = sv_n$complete_case_covariates, survival_covariates = sv_n$covariates)
}

# --- 17. FIGURES ---------------------------------------------------------------
COL_C <- c(BRCA = "#E31A1C", LIHC = "#33A02C", COAD = "#1F78B4")
fig_all <- function(R, ctxs, S, tg, dd, mc, cnm, sv, ro, down, dep) {
  th <- ggplot2::theme_bw(base_size = 10); sp_order <- names(SPECS)
  long <- S$long; long$spec <- factor(long$spec, sp_order)
  p1 <- ggplot2::ggplot(long, ggplot2::aes(spec, candidates, fill = cancer)) + ggplot2::geom_col(position = "dodge") + ggplot2::scale_fill_manual(values = COL_C) +
    ggplot2::labs(x = NULL, y = "Candidate genes per cohort", fill = NULL) + th + ggplot2::theme(axis.text.x = ggplot2::element_text(angle = 45, hjust = 1))
  allg <- unique(c(SIG15, unlist(S$tri))); mem <- do.call(rbind, lapply(sp_order, function(id) data.frame(spec = id, gene = allg, n_cohorts = vapply(allg, function(g) sum(vapply(CFG$cancers, function(cn) g %in% R[[cn]][[id]]$cand, TRUE)), 1))))
  mem$gene <- factor(mem$gene, rev(c(SIG15, setdiff(allg, SIG15)))); mem$spec <- factor(mem$spec, sp_order); mem <- mem[mem$gene %in% allg, ]
  p2 <- ggplot2::ggplot(mem, ggplot2::aes(spec, gene, fill = factor(n_cohorts))) + ggplot2::geom_tile(colour = "white") + ggplot2::scale_fill_manual(values = c("0" = "grey92", "1" = "#C6DBEF", "2" = "#6BAED6", "3" = "#08519C"), name = "Cohorts in which\ngene is a candidate") +
    ggplot2::labs(x = NULL, y = NULL) + th + ggplot2::theme(axis.text.x = ggplot2::element_text(angle = 45, hjust = 1))
  save_fig(p1 / p2 + patchwork::plot_layout(heights = c(1, 2)), "Fig_pipeline_comparison_by_specification", 9, 11)
  
  vol <- do.call(rbind, lapply(CFG$cancers, function(cn) do.call(rbind, lapply(intersect(c(PRIMARY_ID, "S_noProlif", "L0_legacy"), sp_order), function(id) { d <- R[[cn]][[id]]$de
  data.frame(cancer = cn, spec = id, gene = d$gene, logFC = d$logFC, nlp = -log10(pmax(d$adj.P.Val, 1e-300)), sig = factor(d$logFC >= CFG$de_lfc & d$adj.P.Val < CFG$de_fdr, levels = c(FALSE, TRUE))) }))))
  vol$spec <- factor(vol$spec, c("L0_legacy", PRIMARY_ID, "S_noProlif")); sg <- vol[vol$gene %in% SIG15, ]
  p3 <- ggplot2::ggplot(vol, ggplot2::aes(logFC, nlp)) + ggplot2::geom_point(ggplot2::aes(colour = sig), size = .3, alpha = .4) + ggplot2::scale_colour_manual(values = c("FALSE" = "grey70", "TRUE" = "#E31A1C"), guide = "none") +
    ggplot2::geom_point(data = sg, colour = "black", size = 1) + ggrepel::geom_text_repel(data = sg, ggplot2::aes(label = gene), size = 2.2, max.overlaps = 30) +
    ggplot2::geom_vline(xintercept = c(-CFG$de_lfc, CFG$de_lfc), linetype = 2) + ggplot2::geom_hline(yintercept = -log10(CFG$de_fdr), linetype = 2) + ggplot2::facet_grid(cancer ~ spec, scales = "free") +
    ggplot2::labs(x = "log2 fold change (MYC-high vs low)", y = "-log10 adjusted P") + th
  save_fig(p3, "Fig_volcano_v1_vs_v2_vs_noProlif", 12, 9)
  
  sc <- do.call(rbind, lapply(CFG$cancers, function(cn) { a <- R[[cn]][[PRIMARY_ID]]$de; b <- R[[cn]][["S_noProlif"]]$de; k <- intersect(a$gene, b$gene)
  data.frame(cancer = cn, gene = k, with_prolif = a$logFC[match(k, a$gene)], without_prolif = b$logFC[match(k, b$gene)]) }))
  p4 <- ggplot2::ggplot(sc, ggplot2::aes(without_prolif, with_prolif)) + ggplot2::geom_point(size = .3, alpha = .3, colour = "grey60") + ggplot2::geom_abline(linetype = 2) +
    ggplot2::geom_point(data = sc[sc$gene %in% SIG15, ], colour = "#E31A1C", size = 1.2) + ggrepel::geom_text_repel(data = sc[sc$gene %in% SIG15, ], ggplot2::aes(label = gene), size = 2.2, max.overlaps = 30) +
    ggplot2::facet_wrap(~cancer) + ggplot2::labs(x = "log2FC without proliferation adjustment", y = "log2FC with proliferation adjustment") + th
  save_fig(p4, "Fig_logFC_with_vs_without_proliferation", 11, 4.5)
  
  pl <- do.call(rbind, lapply(CFG$cancers, function(cn) { m <- ctxs[[cn]]$meta_v2; do.call(rbind, lapply(c("zmean", "pc1", "gsva"), function(sn) if (all(is.na(m[[paste0("prolif_", sn)]]))) NULL else
    data.frame(cancer = cn, score = sn, group = m$group, value = as.numeric(scale(m[[paste0("prolif_", sn)]]))))) }))
  p5 <- ggplot2::ggplot(pl, ggplot2::aes(group, value, fill = group)) + ggplot2::geom_boxplot(outlier.size = .4) + ggplot2::scale_fill_manual(values = c(lo = "#9ECAE1", hi = "#EF6548"), guide = "none") +
    ggplot2::facet_grid(score ~ cancer) + ggplot2::labs(x = "MYC group", y = "proliferation score (z)") + th
  save_fig(p5, "Fig_proliferation_scores_by_MYC_group", 7, 6)
  
  dm <- do.call(rbind, lapply(CFG$cancers, function(cn) { g <- R[[cn]][[PRIMARY_ID]]$dmr_all; if (is.null(g) || !length(g)) return(NULL); g <- g[g$meandiff < 0]
  if (!length(g)) return(NULL)
  data.frame(cancer = cn, abs_meandiff = abs(g$meandiff), cpgs = g$no.cpgs, width = width(g)) }))
  if (!is.null(dm) && nrow(dm)) {
    q1 <- ggplot2::ggplot(dm, ggplot2::aes(abs_meandiff, fill = cancer)) + ggplot2::geom_histogram(bins = 50) + ggplot2::geom_vline(xintercept = CFG$primary_min_delta, linetype = 2) + ggplot2::facet_wrap(~cancer, scales = "free_y") +
      ggplot2::scale_fill_manual(values = COL_C, guide = "none") + ggplot2::labs(x = "|mean delta-beta| per hypomethylated DMR", y = "DMRs") + th
    q2 <- ggplot2::ggplot(dm, ggplot2::aes(pmin(cpgs, 30), fill = cancer)) + ggplot2::geom_histogram(binwidth = 1) + ggplot2::facet_wrap(~cancer, scales = "free_y") + ggplot2::scale_fill_manual(values = COL_C, guide = "none") + ggplot2::labs(x = "CpGs per DMR (capped at 30)", y = "DMRs") + th
    q3 <- ggplot2::ggplot(dm, ggplot2::aes(log10(width), fill = cancer)) + ggplot2::geom_histogram(bins = 40) + ggplot2::facet_wrap(~cancer, scales = "free_y") + ggplot2::scale_fill_manual(values = COL_C, guide = "none") + ggplot2::labs(x = "log10 DMR width (bp)", y = "DMRs") + th
    save_fig(q1 / q2 / q3, "Fig_DMR_effect_size_CpG_width_distributions", 8, 10)
  }
  tgl <- tidyr::pivot_longer(tg, c(cand_BRCA, cand_LIHC, cand_COAD, three_way), names_to = "what", values_to = "n")
  q4 <- ggplot2::ggplot(tgl, ggplot2::aes(min_delta, n, colour = factor(min_cpgs))) + ggplot2::geom_line() + ggplot2::geom_point() + ggplot2::facet_grid(what ~ metric, scales = "free_y") +
    ggplot2::labs(x = "minimum |delta-beta|", y = "genes", colour = "min CpGs") + th
  save_fig(q4, "Fig_DMR_threshold_sensitivity", 8, 9)
  
  if (!is.null(down) && nrow(down)) { full <- S$long[S$long$spec == PRIMARY_ID, c("cancer", "hypo_DMRs_used")]
  p6 <- ggplot2::ggplot(down, ggplot2::aes(cancer, hypo_DMRs_filtered)) + ggplot2::geom_point(ggplot2::aes(colour = "down-sampled to smallest cohort (COAD, 74 per group)"), position = ggplot2::position_jitter(width = .1), size = 2.5) +
    ggplot2::geom_point(data = full, ggplot2::aes(cancer, hypo_DMRs_used, colour = "full cohort"), shape = 4, size = 4, stroke = 1.2) + ggplot2::labs(x = NULL, y = "hypomethylated DMRs (primary filters)", colour = NULL) + th
  save_fig(p6, "Fig_DMR_counts_downsampling_power", 6, 4.5) }
  
  if (!is.null(mc) && nrow(mc)) { sg <- mc[mc$symbol %in% SIG15, ]; if (nrow(sg)) { sg$sig <- ifelse(sg$q_adj < .05, "q<0.05", "n.s.")
  p7 <- ggplot2::ggplot(sg, ggplot2::aes(rho_adj_prolif_purity, symbol, colour = region_class, shape = sig)) + ggplot2::geom_vline(xintercept = 0, linetype = 2) + ggplot2::geom_point(size = 2, alpha = .8) +
    ggplot2::facet_wrap(~cancer) + ggplot2::labs(x = "partial Spearman rho: DMR methylation vs expression (adj. proliferation + purity)", y = NULL) + th
  save_fig(p7, "Fig_methylation_expression_correlation_signature", 11, 6) } }
  
  if (!is.null(cnm) && length(cnm)) { st <- do.call(rbind, lapply(cnm, `[[`, "status")); ef <- do.call(rbind, lapply(cnm, `[[`, "effect"))
  ef <- ef[ef$gene %in% SIG15, ]; el <- tidyr::pivot_longer(ef, c(logFC_noCN, logFC_CNadj), names_to = "model", values_to = "logFC")
  p8 <- ggplot2::ggplot(el, ggplot2::aes(gene, logFC, fill = model)) + ggplot2::geom_col(position = "dodge") + ggplot2::facet_wrap(~cancer, ncol = 1) + ggplot2::scale_fill_manual(values = c(logFC_noCN = "grey60", logFC_CNadj = "#E31A1C")) +
    ggplot2::labs(x = NULL, y = "log2FC MYC-high vs low", fill = NULL) + th + ggplot2::theme(axis.text.x = ggplot2::element_text(angle = 45, hjust = 1))
  save_fig(p8, "Fig_copy_number_adjusted_logFC", 9, 9)
  cnl <- do.call(rbind, lapply(CFG$cancers, function(cn) { x <- ctxs[[cn]]; if (is.null(x$cn)) return(NULL); m <- x$co$matched; grp <- x$meta_v2$group[match(m$patient, x$meta_v2$patient)]
  do.call(rbind, lapply(intersect(GENES_8Q24, rownames(x$cn)), function(g) data.frame(cancer = cn, gene = g, CN = pmin(x$cn[g, ], 6), group = grp))) }))
  if (!is.null(cnl) && nrow(cnl)) {
    cnl <- cnl[!is.na(cnl$group) & !is.na(cnl$CN), ]
    p9 <- ggplot2::ggplot(cnl, ggplot2::aes(group, CN, fill = group)) + ggplot2::geom_violin() + ggplot2::geom_boxplot(width = .12, fill = "white", outlier.size = .3) + ggplot2::facet_grid(cancer ~ gene) +
      ggplot2::scale_fill_manual(values = c(lo = "#9ECAE1", hi = "#EF6548"), guide = "none") + ggplot2::labs(x = "MYC group", y = "absolute copy number (clipped at 6)") + th
    save_fig(p9, "Fig_8q24_copy_number_by_MYC_group", 10, 7)
  } }
  
  ex <- do.call(rbind, lapply(CFG$cancers, function(cn) { x <- ctxs[[cn]]; m <- x$meta_v2; g <- intersect(SIG15, rownames(x$lcpm))
  data.frame(cancer = cn, group = rep(m$group, each = length(g)), gene = rep(g, nrow(m)), expr = as.numeric(x$lcpm[g, m$barcode_expr])) }))
  ex$gene <- factor(ex$gene, SIG15); ex$x <- interaction(ex$cancer, ex$group, sep = " ")
  p10 <- ggplot2::ggplot(ex, ggplot2::aes(x, expr, fill = cancer)) + ggplot2::geom_violin(scale = "width", alpha = .6) + ggplot2::geom_jitter(width = .12, size = .2, alpha = .3) + ggplot2::geom_boxplot(width = .15, outlier.shape = NA, fill = "white") +
    ggplot2::facet_wrap(~gene, scales = "free_y", ncol = 5) + ggplot2::scale_fill_manual(values = COL_C) + ggplot2::labs(x = NULL, y = "observed log2 CPM (TMM) per tumour", fill = NULL) + th + ggplot2::theme(axis.text.x = ggplot2::element_text(angle = 60, hjust = 1, size = 6))
  save_fig(p10, "Fig_tumour_level_expression_by_MYC_group", 14, 9)
  
  if (!is.null(sv)) { sd_ <- sv$table; sd_$gene <- factor(sd_$gene, rev(SIG15)); sd_$sig_q <- factor(!is.na(sd_$BH_q_adj) & sd_$BH_q_adj < .05, levels = c(FALSE, TRUE))
  p11 <- ggplot2::ggplot(sd_, ggplot2::aes(HR_adj_perSD, gene)) + ggplot2::geom_vline(xintercept = 1, linetype = 2) + ggplot2::geom_pointrange(ggplot2::aes(xmin = HR_adj_lo, xmax = HR_adj_hi, colour = sig_q)) +
    ggplot2::scale_colour_manual(values = c("FALSE" = "grey40", "TRUE" = "#E31A1C"), name = "BH q < 0.05") + ggplot2::scale_x_log10() + ggplot2::facet_wrap(~cancer) + ggplot2::labs(x = "adjusted HR per SD of log2 CPM (age, stage, grade/sex where available)", y = NULL) + th
  save_fig(p11, "Fig_survival_multivariable_forest", 11, 6)
  top <- sv$table[sv$table$cancer == "LIHC", ]; top <- top[order(top$logrank_p), ][1:min(4, nrow(top)), ]
  if (nrow(top) && !is.null(sv$data$LIHC)) { d <- sv$data$LIHC; kp <- lapply(seq_len(nrow(top)), function(i) km_plot(d, ctxs$LIHC$lcpm[top$gene[i], d$barcode], top$gene[i], "LIHC", top$logrank_p[i])); save_fig(patchwork::wrap_plots(kp, ncol = 2), "Fig_LIHC_KM_top_genes", 9, 7) } }
  
  if (!is.null(ro) && length(ro)) { sg <- do.call(rbind, lapply(ro, `[[`, "single")); sg$gene <- factor(sg$gene, SIG15)
  p12 <- ggplot2::ggplot(sg, ggplot2::aes(gene, AUC_fixed, colour = cancer)) + ggplot2::geom_hline(yintercept = .5, linetype = 2) + ggplot2::geom_pointrange(ggplot2::aes(ymin = lo, ymax = hi), position = ggplot2::position_dodge(.6)) +
    ggplot2::scale_colour_manual(values = COL_C) + ggplot2::labs(x = NULL, y = "AUC, direction fixed (tumour > normal), unpaired", colour = NULL) + th + ggplot2::theme(axis.text.x = ggplot2::element_text(angle = 45, hjust = 1))
  save_fig(p12, "Fig_ROC_fixed_direction_AUC", 10, 5) }
  
  if (!is.null(dep)) { l <- dep$lineage[dep$lineage$model == "within-lineage Spearman" & dep$lineage$predictor == "MYC mRNA" & dep$lineage$lineage %in% c("Breast", "Bowel", "Liver"), ]
  if (nrow(l)) { l$sig_q <- factor(!is.na(l$BH_q) & l$BH_q < .05, levels = c(FALSE, TRUE))
  p13 <- ggplot2::ggplot(l, ggplot2::aes(estimate, gene, colour = lineage, shape = sig_q)) + ggplot2::geom_vline(xintercept = 0, linetype = 2) + ggplot2::geom_point(size = 2.5) + ggplot2::labs(x = "within-lineage Spearman rho (Chronos vs MYC mRNA)", y = NULL, shape = "BH q < 0.05") + th
  save_fig(p13, "Fig_DepMap_within_lineage_MYC_association", 7, 5) } }
  invisible(TRUE)
}

# --- 18. SUPPLEMENTARY DATA EXPORT (R1.10, R2 minor 6) -------------------------
LADDER <- c(L0_legacy = "v1 pipeline re-run: log2(count+1), mean raw-count proliferation, no purity, 20% missingness imputation, no DMR filters",
            L1_voom = "+ TMM/voom expression model and z-scored normalised proliferation score",
            L2_purity = "+ tumour purity (CPE, matched correctly) in expression and methylation models",
            L3_methQC = "+ methylation QC (SNP / cross-reactive / sex-chromosome probes removed; probes <5% missing)",
            P_primary = "+ DMR filters (>=3 CpGs, |mean delta-beta| >= 0.05, region FDR < 0.05) = REVISED PRIMARY (v2)",
            P_CNadj = "+ gene-specific copy-number covariate in the expression model")
export_supplement <- function(ctxs, R) {
  sd <- file.path(CFG$out_dir, "supplement")
  for (cn in CFG$cancers) { ctx <- ctxs[[cn]]; meta <- ctx$meta_v2; r <- R[[cn]][[PRIMARY_ID]]; msg(cn, ": exporting supplementary matrices")
  ann <- meta[, setdiff(names(meta), "myc")]; ann$myc_logCPM <- meta$myc; data.table::fwrite(ann, file.path(sd, paste0("sample_annotation_", cn, ".csv")))
  cnt <- ctx$counts[, meta$barcode_expr]; colnames(cnt) <- meta$patient
  y <- norm_lib_sizes(edgeR::DGEList(cnt), method = "TMM"); lc <- edgeR::cpm(y, log = TRUE, prior.count = 2)
  data.table::fwrite(data.table::data.table(gene = rownames(cnt), cnt), file.path(sd, paste0("expression_raw_counts_analysed_", cn, ".csv.gz")))
  data.table::fwrite(data.table::data.table(gene = rownames(lc), round(lc, 4)), file.path(sd, paste0("expression_log2CPM_TMM_analysed_", cn, ".csv.gz")))
  saveRDS(SummarizedExperiment(assays = list(counts = cnt, log2CPM_TMM = lc), colData = S4Vectors::DataFrame(ann, row.names = meta$patient)),
          file.path(CFG$out_dir, "objects", paste0("SE_expression_", cn, ".rds")))
  d <- r$dmr_all; if (!is.null(d) && length(d)) { df <- as.data.frame(d); df$direction <- ifelse(d$meandiff < 0, "hypo", "hyper")
  df$passes_primary_filter <- d$dmr_id %in% c(r$hypo$dmr_id, r$hyper$dmr_id); data.table::fwrite(df, file.path(sd, paste0("DMRs_all_", cn, ".csv.gz"))) }
  g2d <- rbind(if (nrow(r$pairs_hypo)) cbind(direction = "hypo", r$pairs_hypo), if (nrow(r$pairs_hyper)) cbind(direction = "hyper", r$pairs_hyper))
  if (!is.null(g2d) && nrow(g2d)) data.table::fwrite(g2d, file.path(sd, paste0("gene_to_DMR_assignments_", cn, ".csv.gz")))
  if (!is.null(r$cpg)) data.table::fwrite(r$cpg, file.path(sd, paste0("CpG_level_statistics_", cn, ".csv.gz")))
  if (CFG$export_full_methylation) { pm <- get_prepped(ctx, meta$patient, "mean5", TRUE); b <- ctx$beta[rownames(pm$beta), meta$patient]
  data.table::fwrite(data.table::data.table(probe = rownames(b), round(b, 4)), file.path(sd, paste0("methylation_beta_QCpassed_analysed_", cn, ".csv.gz")))
  saveRDS(SummarizedExperiment(assays = list(beta = b), rowRanges = ctx$anno[rownames(b)], colData = S4Vectors::DataFrame(ann, row.names = meta$patient)), file.path(CFG$out_dir, "objects", paste0("SE_methylation_", cn, ".rds"))); rm(pm, b); gc() }
  sg <- r$pairs_hypo[r$pairs_hypo$symbol %in% SIG15, ]; if (nrow(sg)) { Dm <- dmr_mean_beta(ctx, r$hypo); Dm <- Dm[rownames(Dm) %in% as.character(sg$dmr_id), , drop = FALSE]
  data.table::fwrite(data.table::data.table(dmr_id = rownames(Dm), round(Dm, 4)), file.path(sd, paste0("signature_DMR_mean_beta_all_matched_", cn, ".csv"))) }
  for (id in names(SPECS)) data.table::fwrite(R[[cn]][[id]]$de, file.path(sd, paste0("DE_full_", cn, "_", id, ".csv.gz")))
  }
}

# --- 19. ORCHESTRATION OF ALL ANALYSES ----------------------------------------
run_analyses <- function(ctxs, R, GA, hallmark, cgp) {
  err <- list(); safely <- function(name, expr) tryCatch(expr, error = function(e) { msg("!! ", name, " FAILED: ", conditionMessage(e)); err[[name]] <<- conditionMessage(e); NULL })
  S <- safely("spec_summary", summarise_specs(R)); write_tbl(S$long, "specs_by_cancer"); write_tbl(S$signature, "specs_signature_threeway")
  lad <- S$signature[S$signature$spec %in% names(LADDER), ]; lad$what_changed <- LADDER[lad$spec]; write_tbl(lad, "Pipeline_v1_to_v2_ladder")
  write_tbl(sig_gene_status(R), "signature_gene_status_by_spec"); write_tbl(logfc_concordance(R), "logFC_concordance_vs_primary")
  write_tbl(S$long[, c("spec", "cancer", "up", "down", "up_hypo", "up_hyper", "down_hypo", "down_hyper")], "four_quadrant_counts")
  write_tbl(do.call(rbind, lapply(CFG$cancers, function(cn) do.call(rbind, lapply(names(SPECS), function(id) cbind(cancer = cn, spec = id, R[[cn]][[id]]$qc))))), "methylation_QC_by_spec")
  write_tbl(do.call(rbind, lapply(ctxs, prolif_group_table)), "proliferation_score_by_MYC_group")
  ot <- safely("overlap", overlap_tests(R, GA)); if (!is.null(ot)) { write_tbl(ot$per_cancer, "overlap_tests_per_cancer"); write_tbl(ot$pairwise, "overlap_tests_pairwise") }
  chr8q <- GA$genes$symbol[as.character(seqnames(GA$genes)) == "chr8" & start(GA$genes) > 43e6]
  mn <- safely("matched_null", rbind(cbind(set = "all genes", matched_null(R, GA)), cbind(set = "chr8q genes removed from universe", matched_null(R, GA, drop = chr8q, label = "matched (chr8q removed)"))))
  if (!is.null(mn)) write_tbl(mn, "overlap_matched_null_models")
  dd <- safely("dmr_dist", dmr_distribution(R)); write_tbl(dd, "DMR_distribution_audit"); tg <- safely("thr_grid", threshold_grid(R, GA)); write_tbl(tg, "DMR_threshold_sensitivity")
  write_tbl(inflation_lambda(R), "CpG_inflation_lambda"); write_tbl(do.call(rbind, lapply(ctxs, meth_variability)), "methylation_variability_by_cohort")
  down <- NULL; if (CFG$mode == "full" && CFG$n_downsample > 0) { n0 <- min(vapply(ctxs, function(x) sum(x$meta_v2$group == "hi"), 1))
  down <- safely("downsample", do.call(rbind, lapply(ctxs, function(x) if (sum(x$meta_v2$group == "hi") > n0) downsample_dmrs(x, n0, CFG$n_downsample)))); if (!is.null(down)) write_tbl(down, "DMR_counts_downsampled_to_smallest_cohort") }
  mcl <- lapply(CFG$cancers, function(cn) safely(paste("meth_expr", cn), meth_expr_cor(ctxs[[cn]], R[[cn]][[PRIMARY_ID]]))); mc <- do.call(rbind, mcl)
  if (!is.null(mc)) { write_tbl(mc, "DMR_expression_correlations", gz = TRUE, supp = FALSE); ms <- meth_expr_summaries(mc); write_tbl(ms$gene_level, "DMR_expression_gene_level_summary"); write_tbl(ms$by_class, "DMR_expression_by_region_class")
  write_tbl(mc[mc$symbol %in% SIG15, ], "DMR_expression_correlations_signature") }
  cnm <- NULL; if ("P_CNadj" %in% names(SPECS)) { cnm <- lapply(CFG$cancers, function(cn) safely(paste("cn", cn), cn_module(ctxs[[cn]], R[[cn]][[PRIMARY_ID]], R[[cn]][["P_CNadj"]]))); names(cnm) <- CFG$cancers; cnm <- Filter(Negate(is.null), cnm)
  if (length(cnm)) { write_tbl(do.call(rbind, lapply(cnm, `[[`, "status")), "CN_status_and_expression_signature_genes"); write_tbl(do.call(rbind, lapply(cnm, `[[`, "effect")), "logFC_with_vs_without_CN_adjustment")
    write_tbl(do.call(rbind, lapply(cnm, `[[`, "cn_cor_8q24")), "CN_correlation_8q24_genes"); write_tbl(do.call(rbind, lapply(cnm, `[[`, "cn_vs_meth")), "CN_vs_DMR_methylation_signature") } }
  write_tbl(signature_excluding(R, GA), "signature_without_8q24_and_chr8q")
  if (!is.null(hallmark) || !is.null(cgp)) { sets <- c(hallmark, cgp[grepl("MYC", names(cgp))]); U3 <- if (!is.null(ot)) ot$universe3 else GA$genes$symbol
  write_tbl(msig_overlap(sets, SIG15, U3), "signature_overlap_with_msigdb")
  cand_enr <- do.call(rbind, lapply(CFG$cancers, function(cn) { cl <- intersect(R[[cn]][[PRIMARY_ID]]$cand, U3); o <- msig_overlap(sets[grepl("MYC", names(sets))], cl, U3); if (!is.null(o)) cbind(cancer = cn, n_candidates = length(cl), o) })); write_tbl(cand_enr, "candidate_lists_overlap_MYC_signatures") }
  write_tbl(do.call(rbind, lapply(ctxs, signature_independence)), "signature_independence_from_MYC_targets_proliferation_CN")
  svl <- lapply(CFG$cancers, function(cn) safely(paste("survival", cn), survival_module(ctxs[[cn]]))); names(svl) <- CFG$cancers; sv <- NULL
  if (any(!vapply(svl, is.null, TRUE))) { tb <- do.call(rbind, lapply(svl, `[[`, "table")); tb$BH_q_logrank_45 <- bh(tb$logrank_p); tb$BH_q_cox_45 <- bh(tb$cox_p); tb$BH_q_adj <- bh(tb$p_adj)
  sv <- list(table = tb, data = lapply(svl, `[[`, "data")); write_tbl(tb, "survival_univariate_multivariable_all"); write_tbl(do.call(rbind, lapply(svl, `[[`, "full")), "survival_multivariable_all_terms", gz = TRUE, supp = FALSE)
  write_tbl(tb[tb$cancer == "LIHC", ], "LIHC_survival_models") }
  rol <- lapply(CFG$cancers, function(cn) safely(paste("roc", cn), roc_module(ctxs[[cn]]))); names(rol) <- CFG$cancers; rol <- Filter(Negate(is.null), rol)
  if (length(rol)) { write_tbl(do.call(rbind, lapply(rol, `[[`, "single")), "ROC_fixed_direction_paired"); write_tbl(do.call(rbind, lapply(rol, `[[`, "perm")), "ROC_permutation_fixed_direction")
    write_tbl(do.call(rbind, lapply(rol, `[[`, "cv")), "ROC_cross_validation"); write_tbl(do.call(rbind, lapply(rol, `[[`, "counts")), "ROC_sample_counts") }
  dep <- safely("depmap", depmap_module(hallmark)); if (!is.null(dep)) { write_tbl(dep$lineage, "depmap_lineage_models"); write_tbl(dep$floor, "depmap_floor_effect"); write_tbl(dep$foxk2, "depmap_foxk1_paralog_foxk2"); write_tbl(dep$slc7a1_medium, "depmap_slc7a1_medium") }
  sn <- do.call(rbind, lapply(CFG$cancers, function(cn) if (!is.null(svl[[cn]])) sample_flow(ctxs[[cn]], svl[[cn]]$n) else NULL)); write_tbl(sn, "sample_flow_by_analysis")
  safely("figures", fig_all(R, ctxs, S, tg, dd, mc, cnm, sv, rol, down, dep))
  safely("export", export_supplement(ctxs, R))
  err
}

# --- 20. MAIN -------------------------------------------------------------------
main <- function() {
  t0 <- Sys.time(); preflight(); dirs(); clean_broken_cache(); set.seed(CFG$seed)
  msg("Project root : ", CFG$base_dir)
  msg("Data dir     : ", CFG$data_dir)
  msg("Clinical dir : ", CFG$clinical_dir)
  hallmark <- get_msigdb("H"); cgp <- get_msigdb("C2", "CGP")
  ctxs <- list(); for (cn in CFG$cancers) ctxs[[cn]] <- make_ctx(cn, hallmark)
  GA <- build_gene_anno(ctxs[[1]]$anno)
  if (all(vapply(ctxs, function(x) all(is.na(x$scores$gsva)), TRUE))) { msg("MSigDB Hallmark unavailable: dropping S_ssGSEA"); SPECS <<- SPECS[setdiff(names(SPECS), "S_ssGSEA")] }
  if (all(vapply(ctxs, function(x) is.null(x$cn), TRUE))) { msg("No copy-number data: dropping P_CNadj"); SPECS <<- SPECS[setdiff(names(SPECS), "P_CNadj")] }
  ord <- names(SPECS)[order(vapply(SPECS, function(s) paste(s$meth, s$qc, s$expr), ""))]
  R <- lapply(CFG$cancers, function(cn) { r <- lapply(ord, function(id) run_spec(id, SPECS[[id]], ctxs[[cn]], GA)); names(r) <- ord; r[names(SPECS)] }); names(R) <- CFG$cancers
  err <- run_analyses(ctxs, R, GA, hallmark, cgp)
  pk <- c("limma", "edgeR", "DMRcate", "minfi", "GenomicRanges", "survival", "pROC", "glmnet", "GSVA", "msigdbr", "TCGAbiolinks")
  man <- data.frame(item = c("run_date", "R", "mode", "seed", "primary_spec", names(CFG)[vapply(CFG, function(x) length(x) == 1 && !is.list(x), TRUE)], paste0("pkg_", pk)),
                    value = c(format(Sys.time()), R.version.string, CFG$mode, CFG$seed, PRIMARY_ID, unlist(CFG[vapply(CFG, function(x) length(x) == 1 && !is.list(x), TRUE)]),
                              vapply(pk, function(p) tryCatch(as.character(utils::packageVersion(p)), error = function(e) NA_character_), "")))
  write_tbl(man, "run_manifest", supp = FALSE)
  if (length(err)) write_tbl(data.frame(module = names(err), error = unlist(err)), "run_errors", supp = FALSE)
  nm <- ls(SUPP); nm <- nm[order(nm)]; sheets <- make.unique(substr(nm, 1, 28), sep = "_")
  wb <- openxlsx::createWorkbook(); idx <- data.frame(sheet = sheets, table = nm)
  openxlsx::addWorksheet(wb, "INDEX"); openxlsx::writeData(wb, "INDEX", idx)
  for (i in seq_along(nm)) { openxlsx::addWorksheet(wb, sheets[i]); openxlsx::writeData(wb, sheets[i], get(nm[i], envir = SUPP)) }
  openxlsx::saveWorkbook(wb, file.path(CFG$out_dir, "tables", "Supplementary_Tables.xlsx"), overwrite = TRUE)
  writeLines(capture.output(sessionInfo()), file.path(CFG$out_dir, "objects", "sessionInfo.txt"))
  msg("DONE in ", round(difftime(Sys.time(), t0, units = "mins"), 1), " min. Results: ", CFG$out_dir)
  print(sessionInfo()); invisible(list(R = R, ctxs = ctxs))
}

# Set MYC_NO_RUN <- TRUE before source() to load the functions without running the analysis.
if (!exists("MYC_NO_RUN")) res <- main()