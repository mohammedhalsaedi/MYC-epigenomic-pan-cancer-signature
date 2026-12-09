# Changelog

## 2.0.0

This release accompanies the revised article. The Stage 1 files from v1.0.0 are unchanged; the Stage 2 scripts are new.

### Added
- `MYC_revised_pipeline_v2.R`: the Stage 2 pipeline (14 specifications and all downstream modules).
- `04_enrichment_and_coexpression_revision.R`
- `05_figures_PVT1_evidence.R`
- `06_final_genes_PVT1_VPS9D1AS1_downstream.R`
- `07_final_genes_promoter_and_coexpression.R`
- `08_extract_VPS9D1AS1_values.R`
- `figure_scripts/make_figs_a.py` and `figure_scripts/make_figs_b.py`: the Python (matplotlib) scripts that drew article Figures 1 and 3, and 8, 10 and 11.
- `install_dependencies.R`, `LICENSE` (MIT), `CITATION.cff`, `.zenodo.json`, `.gitignore`
- `README.md`, rewritten for both stages. It documents `figure_scripts/` and the derived genome-wide Supplementary Data archive (`results_v2/supplement/`), which is deposited in the same Zenodo record as this code; the raw TCGA/GDC and DepMap inputs are not redistributed.

### Unchanged from v1.0.0
- `01_dmrcate_methylation_tcga.R`, `02_publication_multi_cancer_analysis.R`, `03_depmap_crispr_dependency.R`
- `BRCAfinal_results.txt`, `LIHCfinal_results.txt`, `COADfinal_results.txt`

### Edits made to the Stage 2 scripts for this deposit

None of these edits changes a statistical step, parameter, filter, seed or output value.

All Stage 2 scripts:
- Each script has an SPDX licence line and a header block stating its purpose, parameters, inputs and outputs.
- The copyright line gives the author name as Mohammed A H Alsaedi (also in `LICENSE`, `CITATION.cff` and `.zenodo.json`).
- Paths specific to the author's computer were removed. The project folder is now the working directory, or the folder named by the environment variable `MYC_PROJECT_ROOT`.

| Script | Earlier local name | Edits |
|---|---|---|
| `MYC_revised_pipeline_v2.R` | `Myc_full_project.R` | The DepMap folder defaults to `<project>/DepMap` or `MYC_DEPMAP_DIR`. The legend of the down-sampling diagnostic figure now names the target size correctly (COAD, 74 per group; it previously said "LIHC group size"). |
| `04_enrichment_and_coexpression_revision.R` | – | Loads the pipeline functions itself. Output files renamed so that they no longer refer to supplementary items absent from the article: `FigS10_coexpression_*` → `coexpression_heatmap_SET15_*`, `FigS11_enrichment_*` → `enrichment_dotplot_*`, `enrichment_summary_for_Table_S8.csv` → `enrichment_summary.csv`. Console labels made neutral. |
| `05_figures_PVT1_evidence.R` | `PVT1_EVEDENCE.R` | Output files renamed from `Fig7_PVT1_*` to `PVT1_evidence_summary*`, because the article's Figure 7 is a different figure. |
| `06_final_genes_PVT1_VPS9D1AS1_downstream.R` | – | Finds `MYC_revised_pipeline_v2.R` first. Console labels made neutral. |
| `07_final_genes_promoter_and_coexpression.R` | `BOTH_GENES.R` | `gzcat` (macOS only) replaced by `gzip -dc`, which gives the same rows on macOS and Linux. A final step that only listed files on the author's computer was removed. `sessionInfo` is now saved. |
| `figure_scripts/make_figs_a.py`, `figure_scripts/make_figs_b.py` | – | Header block and copyright line added. The fixed input and output paths of the workspace in which they were run were replaced by the environment variables `MYC_FIG_INPUT`, `MYC_FIG_OUT` and (for Figure 11A) `MYC_VPS9D1AS1_XLSX`. No drawing code or value was changed. |
| `08_extract_VPS9D1AS1_values.R` | `VPS9D1AS1_missing_fields.R` | The uploaded file stopped part-way through its last section. That section is now complete: it prints and saves the evidence-layer checklist, runs the optional DepMap library check (as in script 06, Section 8) and saves `sessionInfo`. |
