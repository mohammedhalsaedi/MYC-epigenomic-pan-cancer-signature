# SPDX-License-Identifier: MIT
# Copyright (c) 2026 Mohammed A H Alsaedi
# ==============================================================================
# Script  : 05_figures_PVT1_evidence.R
# Purpose : Draw a five-panel evidence summary for PVT1 from the result tables
#           written by MYC_revised_pipeline_v2.R. PVT1 is the only one of the
#           fifteen Stage 1 genes that remains a candidate in all three cohorts
#           under the primary specification, so the figure collects its layers in
#           one place. This summary is not a figure of the article; article
#           Figure 11 shows these layers for PVT1 and VPS9D1-AS1 together.
#             A  expression in MYC-low and MYC-high tumours (TMM log2-CPM)
#             B  promoter-DMR methylation vs expression, partial Spearman rho
#                after successive adjustment (proliferation + purity; + MYC;
#                + copy number)
#             C  tumours with copy number >= 3 at PVT1, MYC-low vs MYC-high
#             D  log2FC with and without copy-number adjustment
#             E  number of DMR-threshold combinations (of 30) in which each of the
#                fifteen genes stays in the three-way overlap
# Parameters (edit CFG)
#   root         project root (cache_v2/ and results_v2/ from MYC_revised_pipeline_v2.R):
#                the working directory if it holds cache_v2/, otherwise the
#                environment variable MYC_PROJECT_ROOT; tables are located by file
#                name anywhere under root
#   gene         anchor gene (default PVT1)
#   with_panel_A TRUE needs cache_v2/<CANCER>_cohort.rds and the
#                sample_annotation_<CANCER>.csv tables; set FALSE to skip
# Inputs (names as written by the main script)
#   DMR_expression_correlations_signature.csv    region_class, rho_adj_* columns
#   CN_status_and_expression_signature_genes.csv pct_gain_MYChigh / pct_gain_MYClow
#   logFC_with_vs_without_CN_adjustment.csv      logFC_noCN, logFC_CNadj
#   DMR_threshold_sensitivity.csv                retained (genes kept in the 3-way overlap)
#   sample_annotation_<CANCER>.csv, <CANCER>_cohort.rds   (panel A only)
# Outputs (<root>/results_v2/figures/)
#   PVT1_evidence_summary.(pdf|png), PVT1_evidence_summary_panel_data.csv,
#   sessionInfo_05.txt
# ==============================================================================

suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
  library(patchwork)
})

CFG <- list(
  root = if (dir.exists(file.path(getwd(), "cache_v2"))) getwd() else Sys.getenv("MYC_PROJECT_ROOT", getwd()),
  cancers = c("BRCA", "LIHC", "COAD"),
  gene = "PVT1",
  with_panel_A = TRUE,
  seed = 123
)
set.seed(CFG$seed)
out_dir <- file.path(CFG$root, "results_v2", "figures")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
cols <- c(BRCA = "#E41A1C", LIHC = "#33A02C", COAD = "#1F78B4")

find_table <- function(name) {
  hit <- list.files(CFG$root, pattern = paste0("^", gsub("\\.", "\\\\.", name), "$"), recursive = TRUE, full.names = TRUE)
  if (!length(hit)) stop("Table not found under ", CFG$root, ": ", name)
  data.table::fread(hit[1])
}
theme_fig <- function() theme_bw(base_size = 10) + theme(panel.grid.minor = element_blank(), legend.position = "bottom")

# --- B: methylation-expression coupling of the PVT1 promoter DMR --------------
cor_tab <- find_table("DMR_expression_correlations_signature.csv")[symbol == CFG$gene & region_class == "promoter"]
b_long <- melt(cor_tab, id.vars = c("cancer", "dmr_id", "distance_bp"),
               measure.vars = c("rho_adj_prolif_purity", "rho_adj_prolif_purity_MYC", "rho_adj_CN"),
               variable.name = "adjustment", value.name = "rho")
b_long[, adjustment := factor(adjustment,
        levels = c("rho_adj_prolif_purity", "rho_adj_prolif_purity_MYC", "rho_adj_CN"),
        labels = c("proliferation + purity", "+ MYC expression", "+ copy number"))]
b_long[, cancer := factor(cancer, CFG$cancers)]
b_long[, dmr := paste0(cancer, " DMR ", dmr_id, " (", distance_bp, " bp)")]
pB <- ggplot(b_long, aes(adjustment, rho, colour = cancer, group = dmr)) +
  geom_hline(yintercept = 0, colour = "grey60") +
  geom_line(linewidth = 0.5) + geom_point(size = 2.2) +
  scale_colour_manual(values = cols) + coord_cartesian(ylim = c(-0.8, 0.1)) +
  labs(x = NULL, y = "partial Spearman rho (promoter DMR vs expression)", colour = NULL) +
  theme_fig() + theme(axis.text.x = element_text(angle = 25, hjust = 1))

# --- C: copy-number gain ------------------------------------------------------
cn <- find_table("CN_status_and_expression_signature_genes.csv")[gene == CFG$gene]
c_long <- melt(cn, id.vars = "cancer", measure.vars = c("pct_gain_MYClow", "pct_gain_MYChigh"),
               variable.name = "group", value.name = "pct")
c_long[, group := factor(group, c("pct_gain_MYClow", "pct_gain_MYChigh"), c("MYC-low", "MYC-high"))]
c_long[, cancer := factor(cancer, CFG$cancers)]
pC <- ggplot(c_long, aes(cancer, pct, fill = group)) +
  geom_col(position = position_dodge(width = 0.75), width = 0.7, colour = "black", linewidth = 0.3) +
  scale_fill_manual(values = c("MYC-low" = "grey80", "MYC-high" = "grey30")) +
  labs(x = NULL, y = paste0("tumours with ", CFG$gene, " copy number >= 3 (%)"), fill = NULL) + theme_fig()

# --- D: log2FC with and without copy-number adjustment -------------------------
fc <- find_table("logFC_with_vs_without_CN_adjustment.csv")[gene == CFG$gene]
d_long <- melt(fc, id.vars = "cancer", measure.vars = c("logFC_noCN", "logFC_CNadj"),
               variable.name = "model", value.name = "log2FC")
d_long[, model := factor(model, c("logFC_noCN", "logFC_CNadj"), c("primary", "copy-number adjusted"))]
d_long[, cancer := factor(cancer, CFG$cancers)]
pD <- ggplot(d_long, aes(cancer, log2FC, fill = model)) +
  geom_col(position = position_dodge(width = 0.75), width = 0.7, colour = "black", linewidth = 0.3) +
  geom_hline(yintercept = 0.5, linetype = 2, colour = "red") +
  scale_fill_manual(values = c("primary" = "grey30", "copy-number adjusted" = "#F4A582")) +
  labs(x = NULL, y = "log2FC, MYC-high vs MYC-low", fill = NULL, caption = "dashed line: log2FC = 0.5") + theme_fig()

# --- E: retention across the DMR-threshold grid --------------------------------
th <- find_table("DMR_threshold_sensitivity.csv")
ret <- strsplit(ifelse(is.na(th$retained), "", th$retained), "[;,| ]+")
genes_ret <- table(unlist(lapply(ret, function(x) unique(x[nzchar(x)]))))
e_dt <- data.table(gene = names(genes_ret), n = as.integer(genes_ret))
e_dt[, gene := factor(gene, e_dt[order(n)]$gene)]
pE <- ggplot(e_dt, aes(n, gene, fill = gene == CFG$gene)) +
  geom_col(colour = "black", linewidth = 0.3, show.legend = FALSE) +
  scale_fill_manual(values = c("TRUE" = "#B2182B", "FALSE" = "grey70")) +
  labs(x = sprintf("threshold combinations retaining the gene (of %d)", nrow(th)), y = NULL) + theme_fig()

# --- A: expression in the stratified groups (optional) -------------------------
pA <- NULL
a_dt <- NULL
if (CFG$with_panel_A && requireNamespace("edgeR", quietly = TRUE)) {
  a_list <- lapply(CFG$cancers, function(cn_) {
    f_co <- file.path(CFG$root, "cache_v2", paste0(cn_, "_cohort.rds"))
    ann <- tryCatch(find_table(paste0("sample_annotation_", cn_, ".csv")), error = function(e) NULL)
    if (!file.exists(f_co) || is.null(ann)) return(NULL)
    co <- readRDS(f_co)
    tum <- co$samples$barcode[co$samples$type == "Tumour"]
    y <- edgeR::DGEList(co$counts[, tum, drop = FALSE])
    y <- if (exists("normLibSizes", asNamespace("edgeR"))) edgeR::normLibSizes(y, method = "TMM") else edgeR::calcNormFactors(y)
    lcpm <- edgeR::cpm(y, log = TRUE, prior.count = 2)
    if (!CFG$gene %in% rownames(lcpm)) return(NULL)
    ann <- ann[barcode_expr %in% colnames(lcpm)]
    data.table(cancer = cn_, group = ifelse(grepl("hi", ann$group, ignore.case = TRUE), "MYC-high", "MYC-low"),
               log2CPM = lcpm[CFG$gene, ann$barcode_expr])
  })
  a_dt <- rbindlist(a_list)
  if (NROW(a_dt)) {
    a_dt[, cancer := factor(cancer, CFG$cancers)][, group := factor(group, c("MYC-low", "MYC-high"))]
    pA <- ggplot(a_dt, aes(group, log2CPM, fill = cancer)) +
      geom_violin(scale = "width", alpha = 0.5, colour = NA) +
      geom_boxplot(width = 0.15, outlier.shape = NA, fill = "white") +
      geom_jitter(width = 0.08, size = 0.4, alpha = 0.4) +
      facet_wrap(~ cancer, nrow = 1, scales = "free_y") +
      scale_fill_manual(values = cols, guide = "none") +
      labs(x = NULL, y = paste0(CFG$gene, " TMM log2-CPM")) + theme_fig()
  }
}
if (is.null(pA)) pA <- ggplot() + theme_void() + labs(title = "A: expression panel skipped (cache or annotation not found)")

# --- Assemble -------------------------------------------------------------------
fig <- (pA | pB) / (pC | pD | pE) +
  plot_layout(heights = c(1, 1)) + plot_annotation(tag_levels = "A")
ggsave(file.path(out_dir, "PVT1_evidence_summary.pdf"), fig, width = 12, height = 9, useDingbats = FALSE)
ggsave(file.path(out_dir, "PVT1_evidence_summary.png"), fig, width = 12, height = 9, dpi = 300)
data.table::fwrite(rbindlist(list(
  b_long[, .(panel = "B", cancer, item = as.character(adjustment), value = rho)],
  c_long[, .(panel = "C", cancer, item = as.character(group), value = pct)],
  d_long[, .(panel = "D", cancer, item = as.character(model), value = log2FC)],
  e_dt[, .(panel = "E", cancer = NA_character_, item = as.character(gene), value = n)]), use.names = TRUE),
  file.path(out_dir, "PVT1_evidence_summary_panel_data.csv"))

writeLines(capture.output(sessionInfo()), file.path(CFG$root, "results_v2", "figures", "sessionInfo_05.txt"))
print(sessionInfo())