# SPDX-License-Identifier: MIT
# Copyright (c) 2026 Mohammed A H Alsaedi
# ==============================================================================
# Script  : 07_final_genes_promoter_and_coexpression.R
# Purpose : Side-by-side checks of the two final genes, PVT1 and VPS9D1-AS1, from
#           the tables and matrices exported by MYC_revised_pipeline_v2.R.
#           Part 0  differential expression in four core specifications (L0_legacy,
#                   P_primary, S_noProlif, P_CNadj) and the DMR coupling rows
#           Part 1  co-expression with MYC, each other and module genes (Pearson and
#                   Spearman), and the genome-wide rank of each gene's Spearman
#                   correlation with MYC
#           Part 2  methylation of the exact TSS-promoter CpGs, irrespective of DMR
#                   calling (PVT1: cg00780520, cg11201447, cg25247520; VPS9D1-AS1:
#                   cg07420163, cg01286935, cg09685682, cg22660447; hg19)
# Samples : Parts 1 and 2 use the tumours in the exported matrices
#           (expression_log2CPM_TMM_analysed_<cohort>, methylation_beta_QCpassed_
#           analysed_<cohort>), i.e. the MYC-high and MYC-low stratified tumours
#           (392, 186 and 148 in BRCA, LIHC and COAD); expression in these files is
#           TMM-normalised within the stratified tumours. In Part 2 the median and
#           mean beta and the Wilcoxon test compare the lowest and highest quarters
#           of MYC expression WITHIN these stratified tumours (98, 47 and 37
#           tumours per group, barring ties), while the correlations (raw Spearman; partial
#           Spearman adjusted for the 26-gene proliferation z-score, then also for
#           MYC expression) use all stratified tumours with valid values.
# Inputs  : <project>/results_v2/ from MYC_revised_pipeline_v2.R:
#             supplement/DE_full_<cohort>_<spec>.csv.gz
#             supplement/expression_log2CPM_TMM_analysed_<cohort>.csv.gz
#             supplement/methylation_beta_QCpassed_analysed_<cohort>.csv.gz
#             tables/DMR_expression_correlations.csv.gz
#           The project folder is the working directory if it holds results_v2/,
#           otherwise the environment variable MYC_PROJECT_ROOT.
# Outputs : results_v2/final_two_genes_extraction/
#             BOTH_DE_summary.csv            (Supplementary Table S9)
#             BOTH_DMR_coupling.csv          (Supplementary Table S10)
#             BOTH_coexpression.csv          (Supplementary Table S2)
#             BOTH_MYC_correlation_rank.csv  (Supplementary Table S2)
#             BOTH_exact_promoter_check.csv  (Supplementary Table S10; Table 4)
#             sessionInfo_07.txt
# Notes   : no random steps. Reading the methylation matrix uses the shell
#           (gzip -dc | grep) when available and falls back to fread otherwise;
#           both give the same rows.
# ==============================================================================

suppressPackageStartupMessages({
  library(data.table)
  library(IlluminaHumanMethylation450kanno.ilmn12.hg19)
})
set.seed(123)   # no random step in this script; set for consistency with the pipeline

# ---- Paths & Targets --------------------------------------------------------
ENV_ROOT     <- Sys.getenv("MYC_PROJECT_ROOT")            # optional override
project_dir  <- if (dir.exists(file.path(getwd(), "results_v2"))) getwd() else if (nzchar(ENV_ROOT)) path.expand(ENV_ROOT) else
  stop("Run from the project folder that holds results_v2/, or set MYC_PROJECT_ROOT.", call. = FALSE)
results_dir  <- file.path(project_dir, "results_v2")
out_dir      <- file.path(results_dir, "final_two_genes_extraction")
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

cohorts      <- c("BRCA", "LIHC", "COAD")
target_genes <- c("PVT1", "VPS9D1-AS1")
module_genes <- c("MYC", "PVT1", "VPS9D1-AS1", "BOP1", "BYSL", "SNHG17", "PRKAR1B", "CASC11", "VPS9D1")

# Exact hg19 promoter DMR coordinates for both final genes
promoter_loci <- list(
  "PVT1"       = list(chr = "chr8",  start = 128808017L, end = 128808554L),
  "VPS9D1-AS1" = list(chr = "chr16", start = 89778247L,  end = 89778914L)
)

# The 26-gene proliferation set of the pipeline (PROLIF26 in MYC_revised_pipeline_v2.R)
prolif_26 <- c(
  "E2F1","E2F2","E2F3","E2F7","E2F8","CDC6","CDK1","CCNE1","CCNE2","CCNA2",
  "MCM2","MCM3","MCM4","MCM5","MCM6","MCM7","PCNA","RRM1","RRM2","TK1",
  "TYMS","CDC25A","CDC25C","DHFR","POLA1","POLE"
)

# ---- Helpers ----------------------------------------------------------------
read_expr_mat <- function(path) {
  dt <- fread(path, showProgress = FALSE)
  genes <- as.character(dt[[1]])
  mat <- as.matrix(dt[, -1, with = FALSE])
  rownames(mat) <- genes
  colnames(mat) <- substr(colnames(mat), 1, 12)
  mat
}

read_probes_fast <- function(gz_path, probe_ids) {
  tmp_p <- tempfile()
  on.exit(unlink(tmp_p), add = TRUE)
  writeLines(probe_ids, tmp_p)
  
  txt <- tryCatch({
    hdr <- system(sprintf("gzip -dc %s | head -n 1", shQuote(gz_path)), intern = TRUE)
    hit <- system(sprintf("gzip -dc %s | grep -F -f %s", shQuote(gz_path), shQuote(tmp_p)), intern = TRUE)
    c(hdr, hit)
  }, error = function(e) NULL)
  
  if (!is.null(txt) && length(txt) > 1L) {
    dt <- fread(text = paste(txt, collapse = "\n"), showProgress = FALSE)
  } else {
    dt <- fread(gz_path, showProgress = FALSE)
  }
  dt <- dt[dt[[1]] %in% probe_ids]
  probes <- as.character(dt[[1]])
  mat <- as.matrix(dt[, -1, with = FALSE])
  rownames(mat) <- probes
  colnames(mat) <- substr(colnames(mat), 1, 12)
  mat
}

partial_spearman <- function(x, y, covars_df) {
  df <- cbind(data.frame(x = x, y = y), covars_df)
  df <- df[complete.cases(df), , drop = FALSE]
  df$x <- rank(df$x)
  df$y <- rank(df$y)
  cov_cols <- setdiff(names(df), c("x", "y"))
  rx <- resid(lm(x ~ ., data = df[, c("x", cov_cols), drop = FALSE]))
  ry <- resid(lm(y ~ ., data = df[, c("y", cov_cols), drop = FALSE]))
  ct <- cor.test(rx, ry, method = "pearson")
  c(rho = unname(ct$estimate), p = ct$p.value, n = nrow(df))
}

# =============================================================================
# PART 0: Side-by-Side DE & DMR Coupling from Existing Pipeline Tables
# =============================================================================
specs_to_pull <- c("L0_legacy", "P_primary", "S_noProlif", "P_CNadj")
de_rows <- list()

for (ca in cohorts) {
  for (sp in specs_to_pull) {
    f <- file.path(results_dir, "supplement", sprintf("DE_full_%s_%s.csv.gz", ca, sp))
    if (!file.exists(f)) next
    dt <- fread(f, showProgress = FALSE)
    gcol <- intersect(c("gene", "symbol", "Gene"), names(dt))[1]
    sub_dt <- dt[get(gcol) %in% target_genes]
    if (nrow(sub_dt) > 0L) {
      sub_dt[, `:=`(cancer = ca, spec = sp)]
      de_rows[[length(de_rows) + 1L]] <- sub_dt
    }
  }
}
de_both <- rbindlist(de_rows, fill = TRUE)
fwrite(de_both, file.path(out_dir, "BOTH_DE_summary.csv"))

cor_file <- file.path(results_dir, "tables", "DMR_expression_correlations.csv.gz")
if (file.exists(cor_file)) {
  cor_dt   <- fread(cor_file, showProgress = FALSE)
  cor_both <- cor_dt[symbol %in% target_genes]
  fwrite(cor_both, file.path(out_dir, "BOTH_DMR_coupling.csv"))
} else {
  cor_both <- data.table()
}

cat("\n=== PART 0A: Side-by-Side Differential Expression (PVT1 vs VPS9D1-AS1) ===\n")
print(de_both[, .(cancer, spec, gene, logFC = round(logFC, 4), adj.P.Val)])

cat("\n=== PART 0B: Side-by-Side DMR Coupling from Pipeline Table ===\n")
if (nrow(cor_both) > 0L) {
  print(cor_both[, .(cancer, symbol, region_class, chr, start, end, no.cpgs,
                     meandiff = round(meandiff, 4), rho_adj = round(rho_adj_prolif_purity, 4),
                     q_adj, rho_adj_MYC = round(rho_adj_prolif_purity_MYC, 4),
                     rho_adj_CN = round(rho_adj_CN, 4))])
}

# =============================================================================
# PART 1: Co-expression & Genome-Wide MYC Rank for BOTH PVT1 and VPS9D1-AS1
# =============================================================================
coexpr_rows <- list()
rank_rows   <- list()

for (ca in cohorts) {
  expr_path <- file.path(results_dir, "supplement",
                         sprintf("expression_log2CPM_TMM_analysed_%s.csv.gz", ca))
  mat <- read_expr_mat(expr_path)
  myc <- as.numeric(mat["MYC", ])
  
  # Pairwise correlations for both target genes against MYC, each other, and core module
  for (tg in target_genes) {
    v <- as.numeric(mat[tg, ])
    for (g in setdiff(intersect(module_genes, rownames(mat)), tg)) {
      x  <- as.numeric(mat[g, ])
      cp <- cor.test(v, x, method = "pearson")
      cs <- cor.test(v, x, method = "spearman", exact = FALSE)
      coexpr_rows[[length(coexpr_rows) + 1L]] <- data.table(
        cancer     = ca,
        n_tumours  = ncol(mat),
        target     = tg,
        partner    = g,
        pearson_r  = round(unname(cp$estimate), 4),
        pearson_p  = cp$p.value,
        spearman_r = round(unname(cs$estimate), 4),
        spearman_p = cs$p.value
      )
    }
  }
  
  # Genome-wide rank of correlation with MYC
  all_r_myc <- apply(mat, 1, function(z) suppressWarnings(cor(z, myc, method = "spearman", use = "complete.obs")))
  non_myc   <- all_r_myc[names(all_r_myc) != "MYC"]
  rk        <- rank(-non_myc, ties.method = "average")
  
  for (tg in target_genes) {
    rank_rows[[length(rank_rows) + 1L]] <- data.table(
      cancer             = ca,
      gene               = tg,
      n_genes_tested     = length(non_myc),
      spearman_with_MYC  = round(unname(non_myc[tg]), 4),
      rank_among_all     = round(unname(rk[tg]), 1),
      top_percentile     = round(100 * unname(rk[tg]) / length(non_myc), 2)
    )
  }
}

coexpr_dt <- rbindlist(coexpr_rows)
rank_dt   <- rbindlist(rank_rows)
fwrite(coexpr_dt, file.path(out_dir, "BOTH_coexpression.csv"))
fwrite(rank_dt,   file.path(out_dir, "BOTH_MYC_correlation_rank.csv"))

cat("\n=== PART 1A: Co-expression with MYC, Each Other & Core Module ===\n")
print(coexpr_dt)

cat("\n=== PART 1B: Genome-Wide MYC Correlation Rank (PVT1 vs VPS9D1-AS1) ===\n")
print(rank_dt)

# =============================================================================
# PART 2: Exact Promoter Methylation Check Across All 3 Cohorts for BOTH Genes
# =============================================================================
data(Locations, package = "IlluminaHumanMethylation450kanno.ilmn12.hg19")
loc <- as.data.frame(Locations)
loc$probe <- rownames(loc)

probes_by_gene <- lapply(promoter_loci, function(rg) {
  loc$probe[loc$chr == rg$chr & loc$pos >= rg$start & loc$pos <= rg$end]
})
all_target_probes <- unique(unlist(probes_by_gene))

cat("\n450K probes mapped to target promoter DMRs:\n")
for (tg in target_genes) {
  cat(sprintf("  %s (%s:%d-%d): %s\n", tg, promoter_loci[[tg]]$chr,
              promoter_loci[[tg]]$start, promoter_loci[[tg]]$end,
              paste(probes_by_gene[[tg]], collapse = ", ")))
}

prom_rows <- list()

for (ca in cohorts) {
  expr_path <- file.path(results_dir, "supplement",
                         sprintf("expression_log2CPM_TMM_analysed_%s.csv.gz", ca))
  meth_path <- file.path(results_dir, "supplement",
                         sprintf("methylation_beta_QCpassed_analysed_%s.csv.gz", ca))
  
  emat <- read_expr_mat(expr_path)
  mmat <- read_probes_fast(meth_path, all_target_probes)
  
  common_pts <- intersect(colnames(emat), colnames(mmat))
  emat <- emat[, common_pts, drop = FALSE]
  mmat <- mmat[, common_pts, drop = FALSE]
  
  myc_expr <- as.numeric(emat["MYC", ])
  p_genes  <- intersect(prolif_26, rownames(emat))
  p_z      <- colMeans(t(scale(t(emat[p_genes, , drop = FALSE]))), na.rm = TRUE)
  
  qs <- quantile(myc_expr, probs = c(0.25, 0.75), na.rm = TRUE)
  lo <- myc_expr <= qs[1]
  hi <- myc_expr >= qs[2]
  
  for (tg in target_genes) {
    gp <- intersect(probes_by_gene[[tg]], rownames(mmat))
    mean_beta <- colMeans(mmat[gp, , drop = FALSE], na.rm = TRUE)
    tg_expr   <- as.numeric(emat[tg, ])
    
    wt       <- wilcox.test(mean_beta[hi], mean_beta[lo])
    r_raw    <- cor.test(mean_beta, tg_expr, method = "spearman", exact = FALSE)
    r_prolif <- partial_spearman(mean_beta, tg_expr, data.frame(prolif = p_z))
    r_p_myc  <- partial_spearman(mean_beta, tg_expr, data.frame(prolif = p_z, myc = myc_expr))
    
    prom_rows[[length(prom_rows) + 1L]] <- data.table(
      cancer          = ca,
      gene            = tg,
      n_matched       = length(common_pts),
      n_probes_QC     = length(gp),
      probes_present  = paste(gp, collapse = ";"),
      median_beta_low = round(median(mean_beta[lo], na.rm = TRUE), 4),
      median_beta_hi  = round(median(mean_beta[hi], na.rm = TRUE), 4),
      mean_beta_low   = round(mean(mean_beta[lo], na.rm = TRUE), 4),
      mean_beta_hi    = round(mean(mean_beta[hi], na.rm = TRUE), 4),
      mean_delta_beta = round(mean(mean_beta[hi], na.rm = TRUE) - mean(mean_beta[lo], na.rm = TRUE), 4),
      wilcox_p        = wt$p.value,
      rho_raw         = round(unname(r_raw$estimate), 4),
      p_raw           = r_raw$p.value,
      rho_adj_prolif  = round(r_prolif["rho"], 4),
      p_adj_prolif    = r_prolif["p"],
      rho_adj_p_MYC   = round(r_p_myc["rho"], 4),
      p_adj_p_MYC     = r_p_myc["p"]
    )
  }
}

prom_dt <- rbindlist(prom_rows)
fwrite(prom_dt, file.path(out_dir, "BOTH_exact_promoter_check.csv"))

cat("\n=== PART 2: Exact Promoter Methylation Check (PVT1 vs VPS9D1-AS1) ===\n")
print(prom_dt[, .(cancer, gene, n_probes_QC, median_beta_low, median_beta_hi,
                  mean_delta_beta, wilcox_p, rho_raw, rho_adj_prolif, rho_adj_p_MYC)])

writeLines(capture.output(sessionInfo()), file.path(out_dir, "sessionInfo_07.txt"))
print(sessionInfo())
