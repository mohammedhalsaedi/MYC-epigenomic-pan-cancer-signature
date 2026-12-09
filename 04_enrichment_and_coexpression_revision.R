# SPDX-License-Identifier: MIT
# Copyright (c) 2026 Mohammed A H Alsaedi
# ==============================================================================
# Script  : 04_enrichment_and_coexpression_revision.R
# Purpose : Co-expression and functional enrichment built on the gene sets that the
#           Stage 2 primary specification (P_primary) produces; nothing is
#           hard-coded from the Stage 1 run:
#             SET_15        the fifteen Stage 1 genes (SIG15)
#             SET_ROBUST    of these, the genes upregulated at FDR < 0.05 in every
#                           cohort under P_primary (recomputed here)
#             SET_THREEWAY  genes that are candidates (upregulated + near a filtered
#                           hypomethylated DMR) in all three cohorts under P_primary
#             SET_SHARED_UP genes upregulated (log2FC >= 0.5, FDR < 0.05) in all cohorts
#             CAND_<cohort> cohort-specific P_primary candidate lists
#           (1) Co-expression: SET_15 and SET_ROBUST on TMM log2-CPM across all
#               primary tumours (the scale and tumour set of article Section 3.3 and
#               Figure 3), with Spearman and raw-count values and an
#               expression-matched random-set benchmark.
#           (2) Enrichment (GO BP/MF, KEGG) of CAND_<cohort> and SET_SHARED_UP against
#               the tested-gene and the eligible-gene background. These Stage 2
#               enrichment results are not reported in the article.
# Parameters: N_RANDOM (random gene sets for the co-expression benchmark, 1000);
#           all other settings come from CFG in MYC_revised_pipeline_v2.R (seed 123).
# Inputs  : cache_v2/ written by MYC_revised_pipeline_v2.R (run that script first).
#           KEGG enrichment needs an internet connection.
# Usage   : from the project folder:  Rscript 04_enrichment_and_coexpression_revision.R
#           (the script loads the functions of MYC_revised_pipeline_v2.R itself)
# Outputs : results_v2/final_04/tables/
#             gene_sets_used.csv, coexpression_summary.csv,
#             coexpression_matrix_SET15_<cohort>.csv, enrichment_all_terms.csv.gz,
#             enrichment_summary.csv, shared_up_vs_hallmark.csv
#           results_v2/final_04/figures/
#             coexpression_heatmap_SET15_<cohort>.(pdf|png),
#             enrichment_dotplot_<list>_<ontology>.(pdf|png)
#           results_v2/final_04/sessionInfo_04.txt; a summary is printed at the end.
# ==============================================================================
if (!exists("run_spec", mode = "function")) {        # load pipeline functions without running main()
  if (!file.exists("MYC_revised_pipeline_v2.R")) stop("Run from the project folder that contains MYC_revised_pipeline_v2.R.")
  MYC_NO_RUN <- TRUE; source("MYC_revised_pipeline_v2.R")
}
preflight(); dirs()
suppressPackageStartupMessages({ library(pheatmap); library(clusterProfiler); library(enrichplot); library(ggplot2) })
set.seed(CFG$seed)
N_RANDOM <- 1000
OUT <- file.path(CFG$out_dir, "final_04")
for (s in c("tables", "figures")) dir.create(file.path(OUT, s), recursive = TRUE, showWarnings = FALSE)

# --- cohort contexts and primary-specification results (all cached) -------------
hallmark <- get_msigdb("H")                      # NULL if msigdbr is unavailable
ctxs <- sapply(CFG$cancers, function(cn) make_ctx(cn, hallmark), simplify = FALSE)
GA   <- build_gene_anno(ctxs[[1]]$anno)
R    <- sapply(CFG$cancers, function(cn) run_spec(PRIMARY_ID, SPECS[[PRIMARY_ID]], ctxs[[cn]], GA), simplify = FALSE)

# --- gene sets derived from the primary results ---------------------------------
status <- do.call(rbind, lapply(CFG$cancers, function(cn) {
  d <- R[[cn]]$de[match(SIG15, R[[cn]]$de$gene), ]
  data.frame(cancer = cn, gene = SIG15, tested = !is.na(d$logFC), logFC = d$logFC, adjP = d$adj.P.Val) }))
SET_15     <- SIG15
SET_ROBUST <- SIG15[vapply(SIG15, function(g) { x <- status[status$gene == g, ]; all(x$tested) && all(x$adjP < 0.05) }, logical(1))]
SET_THREEWAY  <- Reduce(intersect, lapply(R, function(r) r$cand))
SET_SHARED_UP <- Reduce(intersect, lapply(R, function(r) r$up))
TESTED_ALL    <- Reduce(intersect, lapply(R, function(r) r$de$gene))
sets_used <- rbind(data.frame(set = "SET_15", gene = SET_15), data.frame(set = "SET_ROBUST", gene = SET_ROBUST),
                   data.frame(set = "SET_THREEWAY", gene = if (length(SET_THREEWAY)) SET_THREEWAY else NA),
                   data.frame(set = "SET_SHARED_UP", gene = if (length(SET_SHARED_UP)) SET_SHARED_UP else NA))
write.csv(sets_used, file.path(OUT, "tables", "gene_sets_used.csv"), row.names = FALSE)
cat("\nSET_ROBUST (", length(SET_ROBUST), "): ", paste(SET_ROBUST, collapse = ", "), "\n", sep = "")
cat("SET_THREEWAY (", length(SET_THREEWAY), "): ", paste(SET_THREEWAY, collapse = ", "), "\n", sep = "")
cat("SET_SHARED_UP: ", length(SET_SHARED_UP), " genes; candidates per cohort: ", paste(sapply(R, function(r) length(r$cand)), collapse = " / "), "\n", sep = "")

# ==============================================================================
# 1. CO-EXPRESSION
# ==============================================================================
tumour_lcpm <- function(ctx) { tum <- ctx$co$samples$barcode[ctx$co$samples$type == "Tumour"]; ctx$lcpm[, tum, drop = FALSE] }
mean_abs_r  <- function(X, method = "pearson") { C <- stats::cor(t(X), method = method, use = "pairwise.complete.obs"); mean(abs(C[upper.tri(C)])) }
random_benchmark <- function(L, genes, universe, n = N_RANDOM) {
  gm <- rowMeans(L[universe, , drop = FALSE]); br <- stats::quantile(gm, probs = seq(0, 1, 0.1))
  dec <- function(x) pmin(10, pmax(1, findInterval(x, br, rightmost.closed = TRUE)))
  pool <- split(names(gm), dec(gm)); gd <- dec(rowMeans(L[genes, , drop = FALSE])); names(gd) <- genes
  replicate(n, { pick <- unlist(lapply(split(genes, gd), function(gs) sample(setdiff(pool[[as.character(gd[gs[1]])]], genes), length(gs))))
                 mean_abs_r(L[pick, , drop = FALSE]) })
}
coexp <- list()
for (cn in CFG$cancers) {
  L <- tumour_lcpm(ctxs[[cn]]); univ <- intersect(R[[cn]]$de$gene, rownames(L))
  for (nm in c("SET_15", "SET_ROBUST")) {
    g <- intersect(get(nm), rownames(L)); if (length(g) < 3) next
    obs <- mean_abs_r(L[g, , drop = FALSE]); null <- random_benchmark(L, g, univ)
    C <- stats::cor(t(L[g, , drop = FALSE]), use = "pairwise.complete.obs"); rm <- if ("MYC" %in% g) C["MYC", setdiff(g, "MYC")] else NA
    coexp[[length(coexp) + 1]] <- data.frame(cancer = cn, set = nm, n_genes = length(g), n_tumours = ncol(L), mean_abs_r = obs,
      spearman_mean_abs_r = mean_abs_r(L[g, , drop = FALSE], "spearman"),
      raw_count_mean_abs_r = mean_abs_r(ctxs[[cn]]$counts[g, colnames(L), drop = FALSE]),
      random_mean = mean(null), random_sd = sd(null), empirical_p = (1 + sum(null >= obs)) / (1 + length(null)),
      MYC_r_min = min(rm), MYC_r_median = median(rm), MYC_r_max = max(rm))
    if (nm == "SET_15") {
      write.csv(C, file.path(OUT, "tables", paste0("coexpression_matrix_SET15_", cn, ".csv")))
      ann <- data.frame(expression_robust = factor(ifelse(g %in% SET_ROBUST, "yes", "no"), levels = c("no", "yes")), row.names = g)
      for (ext in c("pdf", "png")) { f <- file.path(OUT, "figures", paste0("coexpression_heatmap_SET15_", cn, ".", ext))
        if (ext == "pdf") pdf(f, width = 7.5, height = 6.5) else png(f, width = 2250, height = 1950, res = 300)
        pheatmap(C, color = colorRampPalette(rev(RColorBrewer::brewer.pal(11, "RdBu")))(100), breaks = seq(-1, 1, length.out = 101),
                 display_numbers = TRUE, number_format = "%.2f", fontsize_number = 6, annotation_row = ann, annotation_col = ann,
                 main = paste(cn, "- Pearson correlation, TMM log2-CPM")); dev.off() } }
  }
}
coexp <- do.call(rbind, coexp); write.csv(coexp, file.path(OUT, "tables", "coexpression_summary.csv"), row.names = FALSE)

# ==============================================================================
# 2. ENRICHMENT (background = genes tested in the expression analysis)
# ==============================================================================
to_entrez <- function(sym) { x <- suppressMessages(AnnotationDbi::select(org.Hs.eg.db, keys = unique(sym), columns = "ENTREZID", keytype = "SYMBOL")); unique(na.omit(x$ENTREZID)) }
run_enrich <- function(label, genes, universe, tag) {
  cand <- to_entrez(genes); uni <- to_entrez(universe); cand <- intersect(cand, uni)
  if (length(cand) < 5) return(list(tab = NULL, n_in = length(cand), n_uni = length(uni)))
  res <- list(
    BP   = tryCatch(enrichGO(cand, universe = uni, OrgDb = org.Hs.eg.db, ont = "BP", pAdjustMethod = "BH", pvalueCutoff = .05, qvalueCutoff = .05, readable = TRUE), error = function(e) NULL),
    MF   = tryCatch(enrichGO(cand, universe = uni, OrgDb = org.Hs.eg.db, ont = "MF", pAdjustMethod = "BH", pvalueCutoff = .05, qvalueCutoff = .05, readable = TRUE), error = function(e) NULL),
    KEGG = tryCatch({ k <- enrichKEGG(cand, universe = uni, organism = "hsa", pAdjustMethod = "BH", pvalueCutoff = .05, qvalueCutoff = .05); if (!is.null(k) && nrow(k@result)) setReadable(k, org.Hs.eg.db, "ENTREZID") else k },
                    error = function(e) { message("KEGG unavailable (needs internet): ", conditionMessage(e)); NULL }))
  out <- list()
  for (o in names(res)) { r <- res[[o]]; if (is.null(r) || !nrow(r@result)) next
    df <- r@result; df$list <- label; df$ontology <- o; df$background <- tag
    ratio <- function(z) sapply(strsplit(z, "/"), function(v) as.numeric(v[1]) / as.numeric(v[2]))
    df$fold_enrichment <- ratio(df$GeneRatio) / ratio(df$BgRatio); out[[o]] <- df
    sig <- r; sig@result <- r@result[r@result$p.adjust < 0.05, ]
    if (nrow(sig@result) > 0 && tag == "tested") for (ext in c("pdf", "png")) {
      f <- file.path(OUT, "figures", paste0("enrichment_dotplot_", label, "_", o, ".", ext))
      if (ext == "pdf") pdf(f, width = 8, height = 6) else png(f, width = 2400, height = 1800, res = 300)
      print(dotplot(sig, showCategory = 15) + ggtitle(paste(label, o, "(background: tested genes)"))); dev.off() } }
  list(tab = if (length(out)) do.call(rbind, out) else NULL, n_in = length(cand), n_uni = length(uni))
}
lists <- c(setNames(lapply(CFG$cancers, function(cn) list(genes = R[[cn]]$cand, tested = R[[cn]]$de$gene, elig = eligible_universe(R[[cn]], GA))), paste0("CAND_", CFG$cancers)),
           list(SHARED_UP = list(genes = SET_SHARED_UP, tested = TESTED_ALL, elig = TESTED_ALL)))
allt <- list(); sumry <- list()
for (lab in names(lists)) for (tag in c("tested", "eligible")) {
  e <- run_enrich(lab, lists[[lab]]$genes, if (tag == "tested") lists[[lab]]$tested else lists[[lab]]$elig, tag)
  if (!is.null(e$tab)) allt[[length(allt) + 1]] <- e$tab
  nsig <- function(o) if (is.null(e$tab)) 0L else sum(e$tab$ontology == o & e$tab$p.adjust < 0.05)
  lead <- if (is.null(e$tab)) "" else { t <- e$tab[e$tab$p.adjust < 0.05, ]; t <- t[order(t$p.adjust), ]; paste(head(t$Description, 5), collapse = "; ") }
  sumry[[length(sumry) + 1]] <- data.frame(list = lab, background = tag, genes_in_input = e$n_in, universe_size = e$n_uni, sig_BP = nsig("BP"), sig_MF = nsig("MF"), sig_KEGG = nsig("KEGG"), leading_terms = lead)
}
if (length(allt)) data.table::fwrite(do.call(rbind, allt), file.path(OUT, "tables", "enrichment_all_terms.csv.gz"))
S <- do.call(rbind, sumry); write.csv(S, file.path(OUT, "tables", "enrichment_summary.csv"), row.names = FALSE)
hm <- NULL
if (!is.null(hallmark) && length(SET_SHARED_UP) >= 5) {
  hm <- msig_overlap(hallmark, SET_SHARED_UP, TESTED_ALL); hm$q <- bh(hm$hypergeom_p); hm <- hm[order(hm$hypergeom_p), ]
  write.csv(hm, file.path(OUT, "tables", "shared_up_vs_hallmark.csv"), row.names = FALSE) }
writeLines(capture.output(sessionInfo()), file.path(OUT, "sessionInfo_04.txt"))

# ==============================================================================
# CONSOLE SUMMARY
# ==============================================================================
cat("\n===== Co-expression (TMM log2-CPM, Pearson, all primary tumours) =====\n"); print(coexp, row.names = FALSE, digits = 3)
cat("\n===== Enrichment (tested-gene and eligible-gene backgrounds) =====\n"); print(S, row.names = FALSE)
if (!is.null(hm)) { cat("\n===== SHARED UPREGULATED SET vs HALLMARK (top 8) =====\n"); print(head(hm[, c("gene_set", "n_signature_genes_in_set", "hypergeom_p", "q")], 8), row.names = FALSE) }
cat("\nSize of the shared upregulated set: ", length(SET_SHARED_UP), "\nOutputs in: ", OUT, "\n", sep = "")
