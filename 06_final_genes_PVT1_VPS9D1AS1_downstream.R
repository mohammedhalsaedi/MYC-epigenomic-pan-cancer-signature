# SPDX-License-Identifier: MIT
# Copyright (c) 2026 Mohammed A H Alsaedi
# ==============================================================================
# Script  : 06_final_genes_PVT1_VPS9D1AS1_downstream.R
# Study   : MYC-associated gene expression and promoter hypomethylation in TCGA
#           BRCA, LIHC and COAD (+ DepMap)
#
# PURPOSE
#   Compute, for the two final genes (PVT1 and VPS9D1-AS1) and the sense gene
#   VPS9D1, the downstream metrics reported in article Section 3.11, Table 4 and
#   Figure 11, re-using the functions and cache (cache_v2/) of
#   MYC_revised_pipeline_v2.R:
#     1  status in every specification          6  overall survival (Cox, PH test,
#     2  retention over the 30 DMR thresholds      median-split interaction LRT,
#     3  methylation of the three DMR regions      stratum HRs; BH q over 48 tests
#     4  copy number: gain, CN-expression rho      for VPS9D1-AS1)
#        and CN vs DMR methylation             7  tumour-vs-normal ROC (direction
#     5  co-expression in all primary tumours      fixed: tumour > normal)
#        (Pearson, percentile among tested     8  DepMap: CRISPR library check and
#        genes, partial Spearman adjusted for      cell-line expression vs MYC
#        proliferation, purity and copy number) 9  evidence figure for each gene
#
# HOW TO RUN
#   From the project folder (holding cache_v2/ and MYC_revised_pipeline_v2.R),
#   after MYC_revised_pipeline_v2.R has been run once:
#     Rscript 06_final_genes_PVT1_VPS9D1AS1_downstream.R
#   Set the environment variable MYC_PROJECT_ROOT to run from elsewhere.
#
# PARAMETERS
#   GOI (PVT1, VPS9D1-AS1), PARTNER (VPS9D1), REG (hg19 DMR coordinates, Section 3);
#   every other setting (seed 123, thresholds, DepMap folder) comes from CFG in
#   MYC_revised_pipeline_v2.R.
#
# INPUTS
#   cache_v2/ and results_v2/tables/ written by MYC_revised_pipeline_v2.R
#   (survival_univariate_multivariable_all.csv for the 48-test BH correction;
#   DMR_expression_correlations.csv.gz for the evidence figure); DepMap 26Q1
#   CRISPRGeneEffect.csv, Model.csv, OmicsExpressionTPMLogp1HumanAllGenes.csv (optional)
#
# OUTPUTS  (results_v2/tables/final_genes/)
#   01_status_by_spec.csv, 02_threshold_grid_retention.csv, 03_region_methylation.csv,
#   04_copy_number_status.csv, 05_copy_number_vs_methylation.csv, 06_coexpression.csv,
#   06b_coexpression_matrix.csv, 07_survival_all_genes_corrected_strata.csv,
#   07_survival_VPS9D1AS1_with_q48.csv, 08_roc.csv, 09_depmap_library_check.csv,
#   09b_depmap_cell_line_expression.csv, 09c_depmap_lncRNA_vs_MYC_expression.csv,
#   sessionInfo_06.txt; figures Fig_final_genes_KM and Fig_final_genes_<gene>_evidence
#   (results_v2/figures/). A console summary is printed at the end.
# ==============================================================================

# --- 0. SETUP & SAFE-LOAD OF MAIN PIPELINE FUNCTIONS --------------------------
ENV_ROOT <- Sys.getenv("MYC_PROJECT_ROOT")             # optional override
PROJECT_ROOT <- if (dir.exists(file.path(getwd(), "cache_v2"))) {
  getwd()
} else if (nzchar(ENV_ROOT) && dir.exists(file.path(ENV_ROOT, "cache_v2"))) {
  path.expand(ENV_ROOT)
} else {
  stop("Cannot locate 'cache_v2/'. Run from the project folder or set MYC_PROJECT_ROOT.", call. = FALSE)
}
setwd(PROJECT_ROOT)
message("Working directory: ", getwd())

# Optional: set MAIN_SCRIPT manually if you have multiple copies, e.g.:
# MAIN_SCRIPT <- "MYC_revised_pipeline_v2.R"
MAIN_SCRIPT <- NULL

if (is.null(MAIN_SCRIPT)) {
  exact_hits <- c("MYC_revised_pipeline_v2.R", "Myc full project.R", "Myc_full_project.R")   # deposit name first; earlier local names kept
  exact_hits <- exact_hits[file.exists(exact_hits)]
  if (length(exact_hits)) {
    MAIN_SCRIPT <- exact_hits[1L]
  } else {
    r_files <- list.files(".", pattern = "\\.R$", recursive = TRUE, full.names = TRUE)
    r_files <- r_files[!grepl("06_final_genes|06_VPS9D1AS1|extraction", r_files, ignore.case = TRUE)]
    pat_hits <- r_files[grepl("(myc.*(full|project|revised|pipeline))", basename(r_files), ignore.case = TRUE)]
    if (length(pat_hits)) {
      MAIN_SCRIPT <- pat_hits[1L]
    } else {
      # Fallback: find the script that defines make_ctx() and run_spec()
      def_hits <- Filter(function(f) {
        txt <- paste(readLines(f, warn = FALSE), collapse = "\n")
        grepl("make_ctx\\s*<-\\s*function", txt) && grepl("run_spec\\s*<-\\s*function", txt)
      }, r_files)
      if (length(def_hits)) {
        MAIN_SCRIPT <- def_hits[1L]
      } else {
        stop("Main pipeline script not found under ", getwd(),
             ".\n.R files found:\n  ", paste(r_files, collapse = "\n  "),
             "\nSet MAIN_SCRIPT manually at the top of Section 0.", call. = FALSE)
      }
    }
  }
}
message("Using MAIN_SCRIPT: ", MAIN_SCRIPT)

# Load functions from MAIN_SCRIPT without executing top-level main()
load_main_functions <- function(path) {
  lines <- readLines(path, warn = FALSE)
  if (any(grepl("MYC_NO_RUN", lines, fixed = TRUE))) {
    assign("MYC_NO_RUN", TRUE, envir = .GlobalEnv)
    source(path, local = .GlobalEnv)
  } else {
    message("MAIN_SCRIPT has no MYC_NO_RUN guard; loading functions only and skipping top-level main().")
    exprs <- parse(file = path)
    for (i in seq_along(exprs)) {
      e <- exprs[[i]]
      txt <- paste(deparse(e), collapse = " ")
      is_def <- is.call(e) && as.character(e[[1L]])[1L] %in% c("<-", "=") &&
        length(e) >= 3L && is.call(e[[3L]]) && identical(e[[3L]][[1L]], as.name("function"))
      is_main_exec <- !is_def && grepl("(^|[^A-Za-z0-9_.])main\\s*\\(", txt)
      if (is_main_exec) {
        message("  Skipped top-level call: ", txt)
        next
      }
      eval(e, envir = .GlobalEnv)
    }
  }
}
load_main_functions(MAIN_SCRIPT)

preflight(); dirs(); set.seed(CFG$seed)
suppressPackageStartupMessages({
  library(data.table); library(edgeR); library(limma); library(DMRcate)
  library(survival); library(pROC); library(ggplot2); library(patchwork)
})

GOI     <- c("PVT1", "VPS9D1-AS1")
PARTNER <- "VPS9D1"                # sense gene sharing the VPS9D1-AS1 promoter DMR
OUT     <- file.path(CFG$out_dir, "tables", "final_genes")
dir.create(OUT, recursive = TRUE, showWarnings = FALSE)
wt   <- function(x, name) { if (!is.null(x) && NROW(x)) data.table::fwrite(as.data.frame(x), file.path(OUT, paste0(name, ".csv"))); invisible(x) }
cols <- c(BRCA = "#E41A1C", LIHC = "#33A02C", COAD = "#1F78B4")
th   <- function() theme_bw(base_size = 10) + theme(panel.grid.minor = element_blank(), legend.position = "bottom")

# Rebuild cohort contexts and every specification from cache (as in main())
hallmark <- get_msigdb("H")
ctxs <- lapply(CFG$cancers, make_ctx, hallmark = hallmark); names(ctxs) <- CFG$cancers
GA   <- build_gene_anno(ctxs[[1]]$anno)
if (all(vapply(ctxs, function(x) all(is.na(x$scores$gsva)), TRUE))) SPECS <- SPECS[setdiff(names(SPECS), "S_ssGSEA")]
if (all(vapply(ctxs, function(x) is.null(x$cn), TRUE)))             SPECS <- SPECS[setdiff(names(SPECS), "P_CNadj")]
R <- lapply(CFG$cancers, function(cn) {
  r <- lapply(names(SPECS), function(id) run_spec(id, SPECS[[id]], ctxs[[cn]], GA))
  names(r) <- names(SPECS); r
})
names(R) <- CFG$cancers

# --- 1. STATUS OF BOTH GENES (AND THE SENSE PARTNER) IN EVERY SPECIFICATION ----
status <- rbindlist(lapply(names(SPECS), function(id) rbindlist(lapply(CFG$cancers, function(cn) {
  r <- R[[cn]][[id]]; d <- r$de
  rbindlist(lapply(c(GOI, PARTNER), function(g) {
    i  <- match(g, d$gene); ph <- r$pairs_hypo[r$pairs_hypo$symbol == g, ]
    data.table(spec = id, cancer = cn, gene = g, tested = !is.na(i), logFC = d$logFC[i], AveExpr = d$AveExpr[i], adj_P = d$adj.P.Val[i],
               up = g %in% r$up, near_hypoDMR = g %in% r$genes_hypo, candidate = g %in% r$cand,
               dmr_ids = paste(unique(ph$dmr_id), collapse = ";"), region_classes = paste(unique(ph$region_class), collapse = ";"))
  }))
}))))
wt(status, "01_status_by_spec")

# --- 2. RETENTION ACROSS THE 30-COMBINATION DMR THRESHOLD GRID ------------------
grid <- expand.grid(metric = c("meandiff", "maxdiff"), min_delta = c(0, .025, .05, .10, .20), min_cpgs = c(2, 3, 5), stringsAsFactors = FALSE)
grid_ret <- rbindlist(lapply(seq_len(nrow(grid)), function(i) {
  gp  <- grid[i, ]
  per <- lapply(CFG$cancers, function(cn) {
    r  <- R[[cn]][[PRIMARY_ID]]
    h  <- filter_dmrs(r$dmr_all, "primary", "hypo", gp$min_cpgs, gp$min_delta, gp$metric)
    ag <- assign_genes(h, GA); gs <- if (NROW(ag)) unique(ag$symbol) else character(0)
    intersect(r$up, gs)
  })
  t3 <- Reduce(intersect, per)
  data.table(gp, three_way = length(t3),
             PVT1_three_way = "PVT1" %in% t3, PVT1_cohorts = sum(vapply(per, function(x) "PVT1" %in% x, TRUE)),
             VPS9D1AS1_three_way = "VPS9D1-AS1" %in% t3, VPS9D1AS1_cohorts = sum(vapply(per, function(x) "VPS9D1-AS1" %in% x, TRUE)),
             three_way_genes = paste(t3, collapse = ";"))
}))
wt(grid_ret, "02_threshold_grid_retention")

# --- 3. METHYLATION AT THE DMR REGIONS IRRESPECTIVE OF DMR CALLING --------------
REG <- data.table(
  region = c("VPS9D1-AS1 promoter DMR (BRCA, LIHC)", "VPS9D1-AS1 flank DMR (COAD)", "PVT1 promoter DMR (all cohorts)"),
  chr    = c("chr16", "chr16", "chr8"),
  start  = c(89778247L, 89774890L, 128808017L),
  end    = c(89778914L, 89775683L, 128808554L)
)
region_beta <- function(ctx, chr, s, e) {
  gr <- GenomicRanges::GRanges(chr, IRanges::IRanges(s, e))
  ov <- GenomicRanges::findOverlaps(ctx$anno, gr)
  pn <- intersect(names(ctx$anno)[S4Vectors::queryHits(ov)], rownames(ctx$beta))
  if (!length(pn)) return(NULL)
  list(probes = pn, beta = colMeans(ctx$beta[pn, , drop = FALSE], na.rm = TRUE))
}
reg_tab <- rbindlist(lapply(CFG$cancers, function(cn) {
  ctx <- ctxs[[cn]]; meta <- ctx$meta_v2
  rbindlist(lapply(seq_len(nrow(REG)), function(k) {
    rb <- region_beta(ctx, REG$chr[k], REG$start[k], REG$end[k])
    if (is.null(rb)) return(data.table(cancer = cn, region = REG$region[k], n_probes = 0L))
    b <- if (all(meta$patient %in% names(rb$beta))) {
      rb$beta[meta$patient]
    } else if ("barcode_meth" %in% names(meta) && all(meta$barcode_meth %in% names(rb$beta))) {
      rb$beta[meta$barcode_meth]
    } else {
      rb$beta[match(meta$patient, substr(names(rb$beta), 1, 12))]
    }
    hi <- b[meta$group == "hi"]; lo <- b[meta$group == "lo"]
    wp <- tryCatch(wilcox.test(hi, lo)$p.value, error = function(e) NA_real_)
    data.table(cancer = cn, region = REG$region[k], n_probes = length(rb$probes),
               median_beta_low = median(lo, na.rm = TRUE), median_beta_high = median(hi, na.rm = TRUE),
               mean_delta_beta_high_minus_low = mean(hi, na.rm = TRUE) - mean(lo, na.rm = TRUE), wilcoxon_p = wp)
  }))
}))
wt(reg_tab, "03_region_methylation")

# --- 4. COPY NUMBER: GAIN FREQUENCY AND CN-EXPRESSION CORRELATION --------------
X1_of <- function(ctx) {
  m <- ctx$co$matched
  cbind(1, as.numeric(scale(ctx$scores$zmean[match(m$barcode_expr, rownames(ctx$scores))])),
        as.numeric(scale(ctx$purity_all[m$patient])))
}
cn_status_gene <- function(ctx, g) {
  m <- ctx$co$matched; meta <- ctx$meta_v2
  if (is.null(ctx$cn) || !g %in% rownames(ctx$cn)) {
    return(data.table(cancer = ctx$cancer, gene = g, note = "gene not found in the copy-number matrix"))
  }
  c_g <- ctx$cn[g, ]; grp <- meta$group[match(m$patient, meta$patient)]; ok <- !is.na(c_g)
  hi <- c_g[ok & grp %in% "hi"]; lo <- c_g[ok & grp %in% "lo"]
  e  <- ctx$lcpm[g, m$barcode_expr]; X1 <- X1_of(ctx)
  ok_adj <- ok & !is.na(e) & complete.cases(X1)
  pe <- resid_rows(rbind(rank(e[ok_adj])), X1[ok_adj, , drop = FALSE])
  pc <- resid_rows(rbind(rank(c_g[ok_adj])), X1[ok_adj, , drop = FALSE])
  data.table(cancer = ctx$cancer, gene = g, n_with_CN = sum(ok), median_CN = median(c_g, na.rm = TRUE),
             pct_gain_CN_ge3 = 100 * mean(c_g[ok] >= 3), pct_high_gain_CN_ge5 = 100 * mean(c_g[ok] >= 5),
             pct_gain_MYChigh = 100 * mean(hi >= 3), pct_gain_MYClow = 100 * mean(lo >= 3),
             p_gain_high_vs_low = tryCatch(fisher.test(table(c(hi, lo) >= 3, rep(c("hi", "lo"), c(length(hi), length(lo)))))$p.value, error = function(e) NA_real_),
             rho_CN_expression = suppressWarnings(cor(c_g, e, method = "spearman", use = "pair")),
             rho_CN_expression_adj = suppressWarnings(cor(as.numeric(pe), as.numeric(pc))), note = "")
}
cn_tab <- rbindlist(lapply(CFG$cancers, function(cn) rbindlist(lapply(GOI, function(g) cn_status_gene(ctxs[[cn]], g)), fill = TRUE)), fill = TRUE)
wt(cn_tab, "04_copy_number_status")

cn_meth_gene <- function(ctx, g, r) {
  m <- ctx$co$matched
  if (is.null(ctx$cn) || !g %in% rownames(ctx$cn)) return(NULL)
  ph <- r$pairs_hypo[r$pairs_hypo$symbol == g, ]; if (!nrow(ph)) return(NULL)
  Dm <- dmr_mean_beta(ctx, r$hypo); ph <- ph[as.character(ph$dmr_id) %in% rownames(Dm), ]; if (!nrow(ph)) return(NULL)
  my <- ctx$lcpm["MYC", m$barcode_expr]
  rbindlist(lapply(seq_len(nrow(ph)), function(i) {
    b <- Dm[as.character(ph$dmr_id[i]), ]; c_g <- pmin(ctx$cn[g, ], 6); ok <- !is.na(c_g) & !is.na(b); if (sum(ok) < 10) return(NULL)
    ct <- suppressWarnings(cor.test(b[ok], c_g[ok], method = "spearman"))
    sm <- summary(lm(b[ok] ~ as.numeric(scale(my[ok])) + c_g[ok]))$coefficients
    data.table(cancer = ctx$cancer, gene = g, dmr_id = ph$dmr_id[i], region_class = ph$region_class[i],
               rho_beta_CN = unname(ct$estimate), p_beta_CN = ct$p.value,
               beta_per_SD_MYC_adj_CN = sm[2, 1], p_MYC_adj_CN = sm[2, 4])
  }))
}
cnm_tab <- rbindlist(lapply(CFG$cancers, function(cn) rbindlist(lapply(GOI, function(g) cn_meth_gene(ctxs[[cn]], g, R[[cn]][[PRIMARY_ID]])), fill = TRUE)), fill = TRUE)
wt(cnm_tab, "05_copy_number_vs_methylation")

# --- 5. CO-EXPRESSION IN ALL PRIMARY TUMOURS (TMM log2-CPM) ---------------------
partial_sp <- function(x, y, Z) {
  ok <- complete.cases(cbind(x, y, Z)); if (sum(ok) < 30) return(c(rho = NA_real_, p = NA_real_, n = sum(ok)))
  Zc <- cbind(1, Z[ok, , drop = FALSE])
  rx <- lm.fit(Zc, rank(x[ok]))$residuals; ry <- lm.fit(Zc, rank(y[ok]))$residuals
  r  <- cor(rx, ry); df <- sum(ok) - ncol(Zc) - 1; tt <- r * sqrt(df / (1 - r^2))
  c(rho = r, p = 2 * pt(-abs(tt), df), n = sum(ok))
}
coexpr_gene <- function(ctx, g) {
  L <- ctx$lcpm; tested <- intersect(rownames(ctx$counts)[ctx$keep_v2], rownames(L)); m <- ctx$co$matched
  r_all <- suppressWarnings(as.numeric(cor(t(L[tested, , drop = FALSE]), L["MYC", ]))); names(r_all) <- tested
  rg <- cor(L[g, ], L["MYC", ])
  pr <- as.numeric(scale(ctx$scores$zmean[match(m$barcode_expr, rownames(ctx$scores))]))
  pu <- as.numeric(scale(ctx$purity_all[m$patient]))
  Z  <- cbind(pr, pu)
  if (!is.null(ctx$cn) && g %in% rownames(ctx$cn) && "MYC" %in% rownames(ctx$cn)) {
    Z <- cbind(Z, pmin(ctx$cn[g, ], 6), pmin(ctx$cn["MYC", ], 6))
  }
  pp   <- partial_sp(L[g, m$barcode_expr], L["MYC", m$barcode_expr], Z)
  core <- intersect(c("MYC", "BOP1", "BYSL"), rownames(L))
  data.table(cancer = ctx$cancer, gene = g, n_tumours = ncol(L),
             pearson_MYC = rg, spearman_MYC = cor(L[g, ], L["MYC", ], method = "spearman"),
             percentile_rank_vs_all_tested_genes = 100 * mean(r_all < rg, na.rm = TRUE), n_tested_genes = length(r_all),
             pearson_BOP1 = cor(L[g, ], L["BOP1", ]), pearson_BYSL = cor(L[g, ], L["BYSL", ]),
             mean_pearson_MYC_BOP1_BYSL = mean(vapply(core, function(z) cor(L[g, ], L[z, ]), 1)),
             partial_rho_MYC_given_prolif_purity_CN = pp[["rho"]], partial_p = pp[["p"]], partial_n = pp[["n"]],
             covariates = if (ncol(Z) == 4) "proliferation + purity + CN(gene) + CN(MYC)" else "proliferation + purity (CN unavailable)")
}
coexp <- rbindlist(lapply(CFG$cancers, function(cn) rbindlist(lapply(GOI, function(g) coexpr_gene(ctxs[[cn]], g)))))
wt(coexp, "06_coexpression")

coexp_mat <- rbindlist(lapply(CFG$cancers, function(cn) {
  L  <- ctxs[[cn]]$lcpm
  gg <- intersect(c("MYC", "BOP1", "BYSL", GOI, PARTNER), rownames(L))
  cm <- cor(t(L[gg, ])); data.table(cancer = cn, gene = rownames(cm), as.data.frame(cm))
}))
wt(coexp_mat, "06b_coexpression_matrix")

# --- 6. SURVIVAL (corrected stratum-specific HRs aligned to median split) -------
surv_prep <- function(ctx) {
  cl <- ctx$clin; s <- ctx$co$samples; s <- s[s$type == "Tumour" & !duplicated(s$patient), ]
  d  <- merge(data.frame(patient = s$patient, barcode = s$barcode),
              cl[, c("patient", "os_time", "os_event", "age", "sex", "stage_grp", "grade_grp")], by = "patient")
  d  <- d[!is.na(d$os_time) & d$os_time > 0 & !is.na(d$os_event), ]; d$age10 <- d$age / 10
  d$myc     <- ctx$lcpm["MYC", d$barcode]
  d$myc_bin <- factor(ifelse(d$myc >= median(d$myc), "high", "low"), levels = c("low", "high"))
  covs <- c("age10", "stage_grp", "grade_grp", "sex")
  covs <- covs[vapply(covs, function(v) mean(!is.na(d[[v]])) >= .75 && length(unique(na.omit(d[[v]]))) >= 2, TRUE)]
  list(d = d, covs = covs)
}
cox_row <- function(f, term = "g") {
  sm <- summary(f)
  c(HR = unname(sm$conf.int[term, 1]), lo = unname(sm$conf.int[term, 3]),
    hi = unname(sm$conf.int[term, 4]), p  = unname(sm$coefficients[term, "Pr(>|z|)"]))
}
surv_gene <- function(ctx, sp, gn) {
  d <- sp$d; covs <- sp$covs
  d$g  <- as.numeric(scale(ctx$lcpm[gn, d$barcode]))
  d$hi <- d$g >= median(d$g)
  lrp  <- 1 - pchisq(survdiff(Surv(os_time, os_event) ~ hi, data = d)$chisq, 1)
  u    <- cox_row(coxph(Surv(os_time, os_event) ~ g, data = d))
  cc   <- d[complete.cases(d[, c("g", covs)]), ]
  fit  <- coxph(as.formula(paste("Surv(os_time, os_event) ~ g +", paste(covs, collapse = "+"))), data = cc)
  a    <- cox_row(fit); z <- tryCatch(cox.zph(fit)$table, error = function(e) NULL)
  strat <- function(msk) tryCatch({
    dd <- d[msk, ]
    c(cox_row(coxph(Surv(os_time, os_event) ~ g, data = dd)), n = nrow(dd), events = sum(dd$os_event))
  }, error = function(e) c(HR = NA, lo = NA, hi = NA, p = NA, n = sum(msk), events = NA))
  # Median-split strata (exact match to p_interaction below) + quartile strata for reference
  sh   <- strat(d$myc_bin == "high"); sl   <- strat(d$myc_bin == "low")
  q    <- quantile(d$myc, c(.25, .75))
  sh_q <- strat(d$myc >= q[2]);       sl_q <- strat(d$myc <= q[1])
  pint <- tryCatch(
    anova(coxph(Surv(os_time, os_event) ~ g + myc_bin, data = d),
          coxph(Surv(os_time, os_event) ~ g * myc_bin, data = d))[2, "Pr(>|Chi|)"],
    error = function(e) NA_real_
  )
  data.table(cancer = ctx$cancer, gene = gn, N = nrow(d), events = sum(d$os_event), logrank_p = lrp,
             HR_uni_perSD = u[["HR"]], HR_uni_lo = u[["lo"]], HR_uni_hi = u[["hi"]], cox_p = u[["p"]],
             N_adj = nrow(cc), events_adj = sum(cc$os_event), covariates = paste(covs, collapse = "+"),
             HR_adj_perSD = a[["HR"]], HR_adj_lo = a[["lo"]], HR_adj_hi = a[["hi"]], p_adj = a[["p"]],
             PH_p_gene = if (is.null(z)) NA_real_ else z["g", "p"],
             PH_p_global = if (is.null(z)) NA_real_ else z["GLOBAL", "p"],
             HR_MYChigh_med = sh[["HR"]], HR_MYChigh_med_lo = sh[["lo"]], HR_MYChigh_med_hi = sh[["hi"]],
             p_MYChigh_med = sh[["p"]], n_MYChigh_med = sh[["n"]], events_MYChigh_med = sh[["events"]],
             HR_MYClow_med = sl[["HR"]], HR_MYClow_med_lo = sl[["lo"]], HR_MYClow_med_hi = sl[["hi"]],
             p_MYClow_med = sl[["p"]], n_MYClow_med = sl[["n"]], events_MYClow_med = sl[["events"]],
             HR_MYC_Q4 = sh_q[["HR"]], p_MYC_Q4 = sh_q[["p"]],
             HR_MYC_Q1 = sl_q[["HR"]], p_MYC_Q1 = sl_q[["p"]],
             p_interaction = pint)
}
sps        <- lapply(ctxs, surv_prep)
genes_surv <- unique(c(GOI, SIG15))
sv_all     <- rbindlist(lapply(CFG$cancers, function(cn) rbindlist(lapply(genes_surv[genes_surv %in% rownames(ctxs[[cn]]$lcpm)], function(g) surv_gene(ctxs[[cn]], sps[[cn]], g)))))

# BH q for VPS9D1-AS1 across 48 tests = 45 existing tests + 3 new tests
f45 <- file.path(CFG$out_dir, "tables", "survival_univariate_multivariable_all.csv")
if (file.exists(f45)) {
  o  <- fread(f45); nw <- copy(sv_all[gene == "VPS9D1-AS1"])
  for (pc in c("logrank_p", "cox_p", "p_adj")) {
    qq <- p.adjust(c(o[[pc]], nw[[pc]]), "BH")
    set(nw, j = paste0("BH_q_48_", pc), value = tail(qq, nrow(nw)))
  }
  wt(nw, "07_survival_VPS9D1AS1_with_q48")
}
wt(sv_all, "07_survival_all_genes_corrected_strata")
sv_goi <- sv_all[gene %in% GOI]

# Kaplan-Meier curves for both genes in all cohorts (median split)
kms <- unlist(lapply(CFG$cancers, function(cn) lapply(GOI, function(g) {
  d <- sps[[cn]]$d
  km_plot(d, ctxs[[cn]]$lcpm[g, d$barcode], g, cn, sv_all[cancer == cn & gene == g]$logrank_p)
})), recursive = FALSE)
save_fig(patchwork::wrap_plots(kms, ncol = 2), "Fig_final_genes_KM", 8, 11)

# --- 7. TUMOUR-VERSUS-NORMAL DISCRIMINATION (direction fixed: tumour > normal) --
roc_genes <- function(ctx, genes) {
  s <- ctx$co$samples; s <- s[s$type %in% c("Tumour", "Normal"), ]; cnt <- ctx$counts[, s$barcode]
  keep <- rowSums(edgeR::cpm(cnt) > 1) >= 10; keep[rownames(cnt) %in% genes] <- TRUE
  y <- norm_lib_sizes(edgeR::DGEList(cnt[keep, ]), method = "TMM"); L <- edgeR::cpm(y, log = TRUE, prior.count = 2)
  lab <- as.integer(s$type == "Tumour"); fixed <- apply(L, 1, auc_fast, lab = lab)
  tn <- s[s$type == "Tumour", ]; nn <- s[s$type == "Normal", ]; pp <- intersect(tn$patient, nn$patient)
  tb <- tn$barcode[match(pp, tn$patient)]; nb <- nn$barcode[match(pp, nn$patient)]
  rbindlist(lapply(genes[genes %in% rownames(L)], function(gn) {
    ro <- pROC::roc(lab, L[gn, ], levels = c(0, 1), direction = "<", quiet = TRUE); ci <- as.numeric(pROC::ci.auc(ro))
    dif <- L[gn, tb] - L[gn, nb]
    data.table(cancer = ctx$cancer, gene = gn, n_tumour = sum(lab), n_normal = sum(1 - lab),
               AUC_fixed = ci[2], lo = ci[1], hi = ci[3],
               percentile_vs_all_genes = 100 * mean(fixed < fixed[[gn]]), n_pairs = length(pp),
               AUC_paired_subset = auc_fast(c(L[gn, tb], L[gn, nb]), rep(1:0, each = length(pp))),
               median_log2_diff_paired = median(dif),
               wilcoxon_signed_rank_p = suppressWarnings(wilcox.test(dif)$p.value))
  }))
}
roc_tab <- rbindlist(lapply(ctxs, roc_genes, genes = GOI)); wt(roc_tab, "08_roc")

# --- 8. DepMap: library check and cell-line expression context ------------------
dm_dir <- CFG$depmap_dir
if (!is.null(dm_dir) && file.exists(file.path(dm_dir, "CRISPRGeneEffect.csv"))) {
  hdr <- names(fread(file.path(dm_dir, "CRISPRGeneEffect.csv"), nrows = 0)); sym <- sub(" \\(.*\\)$", "", hdr)
  lib <- data.table(gene = c(GOI, PARTNER), column_in_CRISPRGeneEffect = c(GOI, PARTNER) %in% sym)
  wt(lib, "09_depmap_library_check")
  ef <- file.path(dm_dir, "OmicsExpressionTPMLogp1HumanAllGenes.csv")
  if (file.exists(ef) && file.exists(file.path(dm_dir, "Model.csv"))) {
    model <- fread(file.path(dm_dir, "Model.csv"), data.table = FALSE)
    ex    <- read_depmap_wide(ef, c("MYC", GOI, PARTNER))
    ids   <- intersect(rownames(ex), model$ModelID); md <- model[match(ids, model$ModelID), ]
    nm    <- if ("StrippedCellLineName" %in% names(md)) md$StrippedCellLineName else md$CellLineName
    ed    <- data.table(ModelID = ids, cell_line = nm, lineage = md$OncotreeLineage,
                        ex[ids, intersect(c("MYC", GOI, PARTNER), colnames(ex)), drop = FALSE], check.names = FALSE)
    ed    <- ed[lineage %in% c("Breast", "Bowel", "Liver")]
    wt(ed[order(lineage, -MYC)], "09b_depmap_cell_line_expression")
    rho <- rbindlist(lapply(c("Breast", "Bowel", "Liver"), function(ln) rbindlist(lapply(intersect(GOI, names(ed)), function(g) {
      x  <- ed[lineage == ln]
      ct <- suppressWarnings(cor.test(x$MYC, x[[g]], method = "spearman"))
      data.table(lineage = ln, gene = g, n = nrow(x), spearman_rho_vs_MYC = unname(ct$estimate), p = ct$p.value)
    }))))
    wt(rho, "09c_depmap_lncRNA_vs_MYC_expression")
  }
} else {
  message("DepMap files not found: set CFG$depmap_dir to run the library check (CRISPRGeneEffect.csv).")
}

# --- 9. EVIDENCE FIGURE FOR EACH GENE -------------------------------------------
mc_all <- fread(file.path(CFG$out_dir, "tables", "DMR_expression_correlations.csv.gz"))
evidence_fig <- function(gn) {
  a <- rbindlist(lapply(CFG$cancers, function(cn) {
    x <- ctxs[[cn]]; m <- x$meta_v2
    data.table(cancer = cn, group = ifelse(m$group == "hi", "MYC-high", "MYC-low"),
               log2CPM = as.numeric(x$lcpm[gn, m$barcode_expr]))
  }))
  a[, cancer := factor(cancer, CFG$cancers)][, group := factor(group, c("MYC-low", "MYC-high"))]
  pA <- ggplot(a, aes(group, log2CPM, fill = cancer)) +
    geom_violin(scale = "width", alpha = .5, colour = NA) +
    geom_boxplot(width = .15, outlier.shape = NA, fill = "white") +
    geom_jitter(width = .08, size = .4, alpha = .4) +
    facet_wrap(~cancer, nrow = 1, scales = "free_y") +
    scale_fill_manual(values = cols, guide = "none") +
    labs(x = NULL, y = paste(gn, "TMM log2-CPM")) + th()
  
  b <- melt(mc_all[symbol == gn], id.vars = c("cancer", "dmr_id", "region_class"),
            measure.vars = c("rho_adj_prolif_purity", "rho_adj_prolif_purity_MYC", "rho_adj_CN"),
            variable.name = "adjustment", value.name = "rho")
  b[, adjustment := factor(adjustment,
                           c("rho_adj_prolif_purity", "rho_adj_prolif_purity_MYC", "rho_adj_CN"),
                           c("proliferation + purity", "+ MYC expression", "+ copy number"))]
  b[, cancer := factor(cancer, CFG$cancers)][, dmr := paste(cancer, dmr_id, region_class)]
  pB <- ggplot(b, aes(adjustment, rho, colour = cancer, group = dmr, linetype = region_class)) +
    geom_hline(yintercept = 0, colour = "grey60") + geom_line() + geom_point(size = 2) +
    scale_colour_manual(values = cols) + coord_cartesian(ylim = c(-0.8, 0.3)) +
    labs(x = NULL, y = "partial Spearman rho (DMR vs expression)", colour = NULL, linetype = NULL) +
    th() + theme(axis.text.x = element_text(angle = 25, hjust = 1))
  
  cg <- cn_tab[gene == gn & !is.na(n_with_CN)]
  if (nrow(cg)) {
    c_long <- melt(cg, id.vars = "cancer", measure.vars = c("pct_gain_MYClow", "pct_gain_MYChigh"),
                   variable.name = "group", value.name = "pct")
    c_long[, group := factor(group, c("pct_gain_MYClow", "pct_gain_MYChigh"), c("MYC-low", "MYC-high"))]
    c_long[, cancer := factor(cancer, CFG$cancers)]
    pC <- ggplot(c_long, aes(cancer, pct, fill = group)) +
      geom_col(position = position_dodge(.75), width = .7, colour = "black", linewidth = .3) +
      scale_fill_manual(values = c("MYC-low" = "grey80", "MYC-high" = "grey30")) +
      labs(x = NULL, y = paste0("tumours with ", gn, " copy number >= 3 (%)"), fill = NULL) + th()
  } else {
    pC <- ggplot() + theme_void() + labs(title = paste(gn, "CN unavailable"))
  }
  
  d <- rbindlist(lapply(CFG$cancers, function(cn) rbindlist(lapply(intersect(c("P_primary", "P_CNadj"), names(R[[cn]])), function(id) {
    de <- R[[cn]][[id]]$de; i <- match(gn, de$gene)
    data.table(cancer = cn, model = ifelse(id == "P_primary", "primary", "copy-number adjusted"), log2FC = de$logFC[i])
  }))))
  d[, cancer := factor(cancer, CFG$cancers)][, model := factor(model, c("primary", "copy-number adjusted"))]
  pD <- ggplot(d, aes(cancer, log2FC, fill = model)) +
    geom_col(position = position_dodge(.75), width = .7, colour = "black", linewidth = .3) +
    geom_hline(yintercept = .5, linetype = 2, colour = "red") +
    scale_fill_manual(values = c("primary" = "grey30", "copy-number adjusted" = "#F4A582")) +
    labs(x = NULL, y = "log2FC, MYC-high vs MYC-low", fill = NULL, caption = "dashed line: log2FC = 0.5") + th()
  
  e <- status[gene == gn]; e[, spec := factor(spec, rev(names(SPECS)))][, cancer := factor(cancer, CFG$cancers)]
  pE <- ggplot(e, aes(cancer, spec, fill = candidate)) +
    geom_tile(colour = "white") +
    scale_fill_manual(values = c("TRUE" = "#08519C", "FALSE" = "grey90"), name = "candidate") +
    labs(x = NULL, y = NULL) + th()
  
  (pA | pB) / (pC | pD | pE) + plot_annotation(tag_levels = "A")
}
for (g in GOI) save_fig(evidence_fig(g), paste0("Fig_final_genes_", gsub("-", "", g), "_evidence"), 12, 10)

# --- 10. CONSOLE SUMMARY -------------------------------------------------------
options(width = 200, datatable.print.nrows = 120)
cat("\n\n========================= CONSOLE SUMMARY =========================\n")
cat("\n[01] specs in which each gene is a three-way candidate:\n")
print(status[gene %in% GOI & candidate, .(n_cohorts = .N), by = .(gene, spec)][n_cohorts == 3][order(gene, spec)])

cat("\n[02] grid combinations (of 30) retaining each gene in the three-way set:\n")
print(grid_ret[, .(PVT1 = sum(PVT1_three_way), VPS9D1AS1 = sum(VPS9D1AS1_three_way))])

cat("\n[03] methylation at DMR regions across all cohorts:\n")
print(reg_tab)

cat("\n[04] copy-number status:\n")
print(cn_tab, digits = 4)

cat("\n[05] copy number vs DMR methylation:\n")
print(cnm_tab, digits = 4)

cat("\n[06] co-expression (all primary tumours):\n")
print(coexp, digits = 4)

cat("\n[06b] co-expression matrix (Pearson, all primary tumours):\n")
print(coexp_mat, digits = 3)

cat("\n[07] survival (both final genes, median-split & quartile strata):\n")
print(sv_goi, digits = 4)
if (exists("nw")) {
  cat("\n[07b] VPS9D1-AS1 survival with 48-test BH q:\n")
  print(nw[, .(cancer, gene, logrank_p, BH_q_48_logrank_p, HR_uni_perSD, cox_p, BH_q_48_cox_p, HR_adj_perSD, p_adj, BH_q_48_p_adj, p_interaction)], digits = 4)
}

cat("\n[08] tumour-vs-normal ROC (direction fixed):\n")
print(roc_tab, digits = 4)

if (exists("lib")) {
  cat("\n[09] DepMap CRISPR library check:\n")
  print(lib)
}
if (exists("rho")) {
  cat("\n[09c] DepMap cell-line lncRNA vs MYC expression:\n")
  print(rho, digits = 4)
}
cat("========================= END OF SUMMARY ==========================\n")
writeLines(capture.output(sessionInfo()), file.path(OUT, "sessionInfo_06.txt"))