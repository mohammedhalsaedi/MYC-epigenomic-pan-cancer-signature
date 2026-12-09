# MYC-epigenomic-pan-cancer-signature

This repository holds the R code, and the Python code that drew five of the article figures, for the article:

> Mohammed A H Alsaedi and Gordon Strathdee. *Confounder-aware refinement of a MYC-associated hypomethylation signature in breast, liver and colorectal tumours identifies the non-coding RNAs PVT1 and VPS9D1-AS1.* Frontiers in Epigenetics and Epigenomics (submitted).

The study uses matched RNA-seq and Illumina 450K methylation data from TCGA breast (BRCA), liver (LIHC) and colorectal (COAD) tumours. It compares tumours in the top and bottom quartiles of *MYC* expression in two stages:

- **Stage 1** is the discovery screen. It finds the fifteen genes that are upregulated in MYC-high tumours and lie near hypomethylated regions in all three cancers.
- **Stage 2** repeats the screen under 14 analysis specifications. These add normalisation, proliferation, tumour-purity, probe-QC, DMR effect-size and copy-number controls. Under these controls the cross-cancer signal narrows to *PVT1* and *VPS9D1-AS1*.

Version 1.0.0 of this repository holds the Stage 1 scripts. Version 2.0.0 keeps them unchanged and adds the Stage 2 scripts used for the revised article and the scripts that drew article Figures 1, 3, 8, 10 and 11 (`figure_scripts/`).

The Zenodo record for v2.0.0 (https://doi.org/10.5281/zenodo.23352617) also holds the derived genome-wide Supplementary Data archive of the article: the files the Stage 2 pipeline writes to `results_v2/supplement/` (see below). The raw TCGA/GDC and DepMap input files are not redistributed.

## Files

| File | Stage | What it does |
|---|---|---|
| `01_dmrcate_methylation_tcga.R` | 1 | Runs the discovery screen for one cohort: limma on log2(count + 1), DMRcate on M-values, upregulated genes ∩ genes near hypomethylated DMRs, GO/KEGG enrichment. Set `cancer` at the top and run once per cohort. |
| `02_publication_multi_cancer_analysis.R` | 1 | Characterises the fifteen genes downstream: survival, co-expression, tumour–normal ROC and random gene-set benchmarks. |
| `03_depmap_crispr_dependency.R` | 1 | DepMap/CCLE **expression** of the fifteen genes in breast, colorectal and liver lines (see the note below). |
| `BRCAfinal_results.txt`, `LIHCfinal_results.txt`, `COADfinal_results.txt` | 1 | Stage 1 candidate gene lists for each cohort. |
| `MYC_revised_pipeline_v2.R` | 2 | The main pipeline. It runs all 14 specifications (L0_legacy to P_CNadj and the S_* sensitivity runs) from the GDC downloads, plus DMR diagnostics, methylation–expression coupling, copy number, null models, survival, ROC and the DepMap models. It writes most Supplementary Tables and the full matrices. |
| `04_enrichment_and_coexpression_revision.R` | 2 | Computes co-expression of the fifteen genes on TMM log2-CPM across all primary tumours (Section 3.3, Figure 3). It also runs enrichment of the Stage 2 candidate sets, which is not reported in the article. |
| `05_figures_PVT1_evidence.R` | 2 | Draws a five-panel evidence summary for *PVT1* from the pipeline tables. This is a working figure; article Figure 11 shows the same layers for both final genes. |
| `06_final_genes_PVT1_VPS9D1AS1_downstream.R` | 2 | Computes downstream metrics for *PVT1*, *VPS9D1-AS1* and the sense gene *VPS9D1*: specification status, threshold retention, copy number, co-expression, survival, ROC and DepMap checks (Section 3.11, Table 4). |
| `07_final_genes_promoter_and_coexpression.R` | 2 | Gives side-by-side differential expression, DMR coupling and co-expression of the two final genes, and the exact TSS-promoter CpG check (Table 4; Supplementary Tables S2, S9, S10). |
| `08_extract_VPS9D1AS1_values.R` | 2 | A utility that collects every existing result row for *VPS9D1-AS1* and lists the evidence layers present. It computes no new statistics. |
| `figure_scripts/make_figs_a.py` | 2 | Python (matplotlib). Draws article Figure 1 (study design) and Figure 3 (co-expression heatmaps). |
| `figure_scripts/make_figs_b.py` | 2 | Python (matplotlib). Draws article Figure 8 (specification ladder), Figure 10 (coupling by region class) and Figure 11 (evidence profile of *PVT1* and *VPS9D1-AS1*) from the result tables. |
| `install_dependencies.R` | – | Installs the CRAN and Bioconductor packages used by all scripts. |
| `CHANGELOG.md` | – | Lists what changed from v1.0.0, including every edit made to the Stage 2 scripts for this deposit. |

## Input data (not redistributed here)

**TCGA (GDC Data Portal, https://portal.gdc.cancer.gov).** Place the files under one project folder:

```
<project>/
  data/<CANCER>_Expression/<file-uuid>/*.tsv      STAR - Counts (unstranded column used)
  data/<CANCER>_Methylation/<file-uuid>/*.txt     450K level-3 beta values
  data/<CANCER>_CopyNumber/<file-uuid>/*.tsv      Gene Level Copy Number (ASCAT); optional:
                                                  downloaded with TCGAbiolinks if absent
  clinical/clinical.cart.<CANCER>_Expression/clinical.tsv, follow_up.tsv
```

`<CANCER>` is `BRCA`, `LIHC` or `COAD`.

Some steps need an internet connection:
- mapping file UUIDs to TCGA barcodes (GDC API);
- tumour purity (CPE) and PanCancer Atlas subtypes (TCGAbiolinks);
- MSigDB gene sets (msigdbr);
- KEGG enrichment.

**DepMap release 26Q1 (https://depmap.org/portal/).** The scripts use `CRISPRGeneEffect.csv`, `Model.csv` and `OmicsExpressionTPMLogp1HumanAllGenes.csv`. `OmicsCNGene.csv` is optional. For Stage 2, put these files in `<project>/DepMap` or point the environment variable `MYC_DEPMAP_DIR` to them; the DepMap module is skipped if they are absent. For script 03, edit `data_dir` at the top of the script.

## Software

The R scripts need R ≥ 4.3 with Bioconductor; run `Rscript install_dependencies.R` once. The figure scripts need Python 3 with numpy, pandas, openpyxl and matplotlib (the article figures were drawn with matplotlib 3.11.2).

Stage 2 was run with these versions (also recorded in Supplementary Table S1, `run_manifest`):

| Package | Version |
|---|---|
| R | 4.6.0 |
| limma | 3.68.5 |
| edgeR | 4.10.5 |
| DMRcate | 3.8.0 |
| minfi | 1.58.0 |
| GenomicRanges | 1.64.0 |
| survival | 3.8.6 |
| pROC | 1.19.1 |
| glmnet | 5.2 |
| TCGAbiolinks | 2.40.0 |
| GSVA | 2.6.15 |
| msigdbr | 26.1.1 |

The random seed is 123. Every Stage 2 script writes its own `sessionInfo`.

## How to run

Run all commands from the project folder. Alternatively, set `MYC_PROJECT_ROOT` to that folder for the Stage 2 scripts.

```sh
# Stage 1 (scripts as archived in v1.0.0)
Rscript 01_dmrcate_methylation_tcga.R          # once per cohort: set `cancer` to BRCA, LIHC, COAD
Rscript 02_publication_multi_cancer_analysis.R
Rscript 03_depmap_crispr_dependency.R          # after setting data_dir

# Stage 2
Rscript MYC_revised_pipeline_v2.R              # main pipeline; caches heavy steps in cache_v2/
Rscript 04_enrichment_and_coexpression_revision.R
Rscript 05_figures_PVT1_evidence.R
Rscript 06_final_genes_PVT1_VPS9D1AS1_downstream.R
Rscript 07_final_genes_promoter_and_coexpression.R
Rscript 08_extract_VPS9D1AS1_values.R results_v2 [path/to/DepMap]   # optional

# Article figures 1, 3, 8, 10 and 11 (inputs listed in each script header)
MYC_FIG_INPUT=figure_inputs MYC_FIG_OUT=article_figures python3 figure_scripts/make_figs_a.py
MYC_FIG_INPUT=figure_inputs MYC_FIG_OUT=article_figures python3 figure_scripts/make_figs_b.py
```

Scripts 04–08 read the cache and tables written by `MYC_revised_pipeline_v2.R`, so run that script first. Scripts 04 and 06 load its functions without re-running it.

The main pipeline's `CFG$mode` is `"full"`, which runs all 14 specifications and the down-sampling analysis. `"quick"` and `"standard"` run subsets.

Outputs go to:
- `results/` for scripts 01 and 02 (script 03 writes `R2_CCLE_results/` inside its DepMap folder);
- `results_v2/` for Stage 2, with sub-folders `tables/`, `figures/`, `supplement/` and `objects/`, plus `final_04/` (script 04), `tables/final_genes/` (script 06), `final_two_genes_extraction/` (script 07) and `VPS9D1AS1_extraction/` (script 08);
- `MYC_FIG_OUT` (default `article_figures/`) for the figure scripts. They read their inputs from one folder, `MYC_FIG_INPUT` (default `figure_inputs/`); copy the tables named in each script header into it.

## Where the Supplementary Tables come from

Each sheet of `Supplementary_Tables_final.xlsx` names its source table on the INDEX sheet. The script that writes each source table is listed below; "main" means `MYC_revised_pipeline_v2.R`.

| Table | Written by | Source tables |
|---|---|---|
| S1 | main | sample_flow_by_analysis, ROC_sample_counts, methylation_QC_by_spec, run_manifest |
| S2 | 01 | Stage 1 differential-expression tables and run log |
| S2 | main | specs_by_cancer, proliferation_score_by_MYC_group, methylation_variability_by_cohort |
| S2 | 06 | coexpression_final_genes_TMM |
| S2 | 07 | BOTH_coexpression, BOTH_MYC_correlation_rank |
| S3 | main | signature_overlap_with_msigdb, candidate_lists_overlap_MYC_signatures, signature_independence_from_MYC_targets_proliferation_CN, overlap_tests_per_cancer, overlap_tests_pairwise, overlap_matched_null_models, signature_without_8q24_and_chr8q |
| S4 | main | survival_univariate_multivariable_all, LIHC_survival_models |
| S4 | 06 | survival_final_genes |
| S5 | main | ROC_fixed_direction_paired, ROC_cross_validation, ROC_permutation_fixed_direction |
| S5 | 06 | ROC_final_genes |
| S6 | main | CN_status_and_expression_signature_genes, CN_vs_DMR_methylation_signature, CN_correlation_8q24_genes, logFC_with_vs_without_CN_adjustment |
| S6 | 06 | CN_final_genes, CN_vs_DMR_final_genes |
| S7 | main | specs_signature_threeway, Pipeline_v1_to_v2_ladder, logFC_concordance_vs_primary, DMR_threshold_sensitivity |
| S7 | 06 | retention_final_genes |
| S8 | main | four_quadrant_counts, DMR_distribution_audit, DMR_counts_downsampled_to_smallest_cohort, CpG_inflation_lambda |
| S9 | main | signature_gene_status_by_spec |
| S9 | 07 | BOTH_DE_summary |
| S9 | main | `DE_full_<cohort>_<spec>.csv.gz` (rows for *VPS9D1-AS1* and *VPS9D1*; sheet DE_VPS9D1AS1_all_14_specs) |
| S10 | main | DMR_expression_correlations_signature, DMR_expression_gene_level_summary, DMR_expression_by_region_class |
| S10 | 07 | BOTH_DMR_coupling, BOTH_exact_promoter_check |
| S11 | main | depmap_lineage_models, depmap_floor_effect, depmap_foxk1_paralog_foxk2, depmap_slc7a1_medium |

The main pipeline also writes the genome-wide files described in the Supplementary Material, under `results_v2/supplement/`. These files are the article's Supplementary Data archive and are deposited with this code in the Zenodo record (https://doi.org/10.5281/zenodo.23352617):
- differential-expression tables for every specification;
- all DMRs;
- gene-to-DMR assignments;
- CpG-level statistics;
- normalised expression and QC-passed β matrices;
- sample annotation (MYC group, purity, proliferation) and mean β of the signature-gene DMRs, per cohort.

## Notes

- **Exact-promoter check (script 07, Part 2).** It uses the stratified MYC-high and MYC-low tumours (392, 186 and 148 in BRCA, LIHC and COAD). The median β, mean Δβ and Wilcoxon test compare the lowest and highest quarters of *MYC* expression within these tumours (98, 47 and 37 per group). The correlations use all stratified tumours.
- **Stage 1 versus the L0 re-run.** `L0_legacy` re-implements the Stage 1 screen inside the Stage 2 code on the Stage 2 sample alignment, so its counts differ slightly from the Stage 1 run; Supplementary Table S7 compares the two.
- **Script 03.** The file `03_depmap_crispr_dependency.R`, archived in v1.0.0, contains the DepMap/CCLE expression analysis, despite its name and header.
- **Figure scripts.** They are the scripts that drew the article figures; only their path settings and header comments were changed for this deposit. Re-run on the article's result tables, they reproduce Figures 1, 3, 8 and 10 pixel for pixel (matplotlib 3.11.2). Figure 3 reads the correlation values from the text layer of script 04's heatmap PDFs (named `FigS10_coexpression_<cohort>.pdf` in the run used for the article and `coexpression_heatmap_SET15_<cohort>.pdf` in this release), so it needs a plain-text extraction of those PDFs; script 04 writes the same matrices as `coexpression_matrix_SET15_<cohort>.csv`. Figure 11A reads per-tumour expression from sheet `Sample_Level_Data` of `VPS9D1-AS1_Complete_Analysis.xlsx`, a workbook that no script in this release writes. A few values in `make_figs_b.py` (Figures 8C, 11D left and 11E) were copied from the console output of script 06 and are marked "Script 06" in the code.

## Scope of this release

The following results in the article were produced by code that is not in this release:
- the Stage 1 DepMap CRISPR (Chronos) dependency analysis: Section 3.6, Figure 7 and the per-lineage dependency frequencies;
- `survival_interaction_MYCgroup.csv`, the extreme-quartile Wald interaction test (S4);
- `LIHC_multivariable_full_stage_grade.csv` (S4);
- `permutation_non8q24_cpg_stratified.csv` (S3);
- `slc7a1_medium_lm.csv` (S11);
- `cohort_sample_numbers.csv` (S1);
- `correlation_scale_check.csv` (S2);
- `signature_gene_dmr_region_class.csv` (S10);
- the code that drew article Figures 4, 5, 6, 7 and 9 and Supplementary Figures S1, S2 and S4–S8 in their final form. The pipeline scripts write their own diagnostic versions of these figures from the same tables. Figure 2 is the pipeline's `Fig_tumour_level_expression_by_MYC_group`, and Figures 1, 3, 8, 10 and 11 are drawn by `figure_scripts/`.

## Licence

MIT; see `LICENSE`. The v1.0.0 Zenodo record was published under CC BY 4.0.

## Citation

Please cite the article and this software release. Citation metadata are in `CITATION.cff` and `.zenodo.json`.

## Contact

Mohammed A H Alsaedi, Biosciences Institute, Newcastle University Centre for Cancer, Newcastle University, United Kingdom.
