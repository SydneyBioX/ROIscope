# Analysis pipeline

These scripts take the processed datasets to the saved analysis outputs that
`analysis/*_export.R` turn into figure data. They are the scripts that produced
the paper's results; only their file paths were changed so that they run from
this folder.

Software: R 4.5.1 with the packages and versions in `sessionInfo.txt`; Python 3.11
with numpy 2.4 and Pillow 12 (for the S2omics, TransNEO and H&E scripts).

Run every script from `pipeline/`, with `ROISCOPE_DATA` pointing to the data
folder (default: the folder that contains `submission_package/`):

```sh
export ROISCOPE_DATA=/path/to/roiscope_data
cd pipeline
Rscript result2/result2_rmol_rois.R
```

`run_all.sh` runs every step in order. Outputs are written into the data folder,
in the places the export scripts read them from (`results_1_to_5/`,
`github/local_data/roiscope_grid_runs/`, `transneo/ghist/`). Several steps keep
per-section caches next to their outputs and reuse them; delete a cache to
recompute it.

## Inputs

The datasets are described in the Data availability section of the paper. The
data folder must hold:

| Dataset | Files |
|---|---|
| BCxenium | `xenium/Xenium_Breast_Cancer_All_Samples_Clean.rds` (Seurat object: cell types and centroids of the 12 sections); `xenium/xenium_processed/S2_Top/` (H&E of S2_Top); `xenium/xenium_all_rois.csv` |
| Data_ILC | `ILC/ilc_data/`: `bc_spots_um.csv` (spot coordinates and cell types), `STutility_spot_metadata.csv` (CARD proportions and morphology classes), `h5_all/` (count matrices), `spaceRanger_output/`, `pathway_scores/`, `ilc_s2omics_roi_registered.csv` (S2omics ROIs as returned), the ST1 H&E files; SCAN-B: `SCANB.9206.genematrix_noNeg.Rdata`, `SCANB_ILC_853_metadata.csv`, `Gene.ID.ann.txt`; `ILC/ilc_subtype_ground_truth.csv`; `ILC/surv_roi_pseudobulk.rds` and `ILC/scanb_pprob_reps.rds` (whole-section pseudobulk and its SCAN-B transfer) |
| IMPRESS | `impress/impress_analysis/impress_data/impress_raw/seurat_objects/` (GHIST-predicted cells, one Seurat object per section) and `pathway_scores/`; `impress/impress_lasso_analysis/cohort_meta.csv` (pCR) and `impress_all_rois.csv`; `impress/s2omics_hires/` (S2omics ROIs); `results_1_to_5/result5/source_current_core/impress_global_marker_thresholds.rds` |
| TransNEO | `results_1_to_5/Eugenie/` (GHIST+ predictions per slide); `transneo/clinical/her2pos_slides_with_pcr.csv`; `transneo/for_andrew/impress_gene_panel_397.txt`; `transneo/s2omics/s2omics_transneo_rois.csv`; the scClassify reference `xenium_brain_scClassify_train_obj.rds` |
| S2omics | `results_1_to_5/s2omics_best_roi/` (S2omics output for BCxenium and IMPRESS) |

S2omics was run with its published code; the scripts in `s2omics/` convert its
output into the ROI table used here.

## Steps

In the order of `run_all.sh`. Times are approximate, for an Apple M4 Pro with 24 GB RAM.

| Step | Script | Writes | Time |
|---|---|---|---|
| TransNEO cells | `transneo/prepare_ghist_cells.py`, `transneo/annotate_scclassify.R` | `transneo/ghist/cells/`, `scclassify/` | about 12 h (scClassify, 10 min per slide) |
| S2omics ROIs | `s2omics/build_s2omics_rotated_rois.py`, `s2omics/update_impress_hires.py` | `results_1_to_5/s2omics_rotated/s2omics_rotated_rois.csv` | seconds |
| Candidate windows | `grids/run_all_objectives.R <dataset>` for xenium, ilc, impress, transneo_scc | `github/local_data/roiscope_grid_runs/` | hours |
| ROIs | `result2/result2_rmol_rois.R`, `result2/result2_bcxenium_random_rois.R`, `result4/result4_masked_rebuild.R`, `transneo/transneo_roi_coordinates.R` | Rmol and random ROIs; Data_ILC ROIs and pseudobulk; TransNEO ROIs | minutes |
| Result 5 | `result5/result5_build_inputs.R`, `result5_lasso_models.R`, `result5_nonzero_frequency.R`, `result5_pcr_de.R`, `result5_roi_composition.R`, `result5_null_auc.R`, `result5_tumour_roi.R`, `result5_tumour_lasso.R`, `result5_figure_data.R`; `supp/supp_S7_objective_response_data.R` | IMPRESS ROIs, features and LASSO AUCs | hours |
| Result 3 | `result3/result3_cohort_roi_whole_section.R`, `result3/result3_weight_sensitivity.R`, `supp/supp_S6_patch_pairs.R` | Data_ILC ROI concordance, weight sensitivity, patch pairs | minutes |
| Result 2 | `result2/result2_ilc_inputs.R`, `result2_cohort_rf_classification.R` (`R2RF_DATASET=xenium`, `impress`), `result2_s1top_panels.R`, `result2_impress_panels.R`, `result2_top3_rmol_all_sections.R`, `result2.R` | Composition, pathway and gene agreement; cell-type prediction | hours |
| Result 4 | `result4/result4_noD_analysis.R`, `result4_combinations.R`, `result4_celltype_subtype.R`, `result4_scanb_cindex.R`, `result4_random_draws.R` | Subtype classification, SCAN-B transfer; the same for 20 random draws | hours |
| TransNEO | `transneo/transneo_features.R`, `transneo/transneo_validation.R` (`TRANSNEO_LABELS=scc`), `transneo/transneo_random_draws.R`; `result5/result5_niche_composition.R` | TransNEO features and AUCs, also for 20 random draws; immune composition | hours |
| Sensitivity | `sensitivity/run_roi_size.sh`, `run_grid_step.sh`, `run_random_draws.sh` | ROI size, window step, random draws | hours |
| Supp. Fig. 1 | `supp/supp_S1_full_grid.R`, `supp/supp_S1_s2top_he.py` | Scores of every window of S2_Top; H&E overview | minutes |

`result3/result3_st1_grid.R` (the region grid of Fig. 3) is run by
`analysis/fig3_export.R`, and the first part of `result2/result2.R` by
`analysis/fig2_export.R`.

## Reproducibility

- Random ROIs are seeded draws from the saved candidate windows.
  `Rscript check_random_rois.R` draws them again and checks them against the
  saved ROIs (all 190 reproduce). The model comparisons of Figs 4 and 5 and
  Supplementary Figs 8 and 10 use 20 further draws per section
  (`result4/result4_random_draws.R`, `sensitivity/random_draws_response.R`,
  `transneo/transneo_random_draws.R`).
- Models use fixed seeds (cross-validation folds, LASSO repetitions, random
  forests), so reruns give the same values.
- AUCell breaks tied gene ranks at random. The candidate windows of the paper
  were scored without a fixed seed; `core/roiscope_objectives.R` now sets one.
  Rescoring the windows from expression can move an Imol window by one or two
  grid steps; the saved windows in `github/local_data/roiscope_grid_runs/`
  reproduce every ROI of the paper exactly.
- Some saved outputs were written before the objectives took their names in
  the paper (W or Wcell for Rmol, Wmorph, B, I, F_<pathway>, WSI, S2Omics).
  The scripts read them through `new_names()` (`paths.R`). File names keep the
  old spelling, e.g. `result2_core_w_rois.csv` and
  `result3/result3_cohort_roi_wsi_correlations/`.
- `core/` is the ROIscope code the results were computed with. The released
  package selects the same ROIs (`analysis/00_check_package.R`: 37 of 38
  BCxenium ROIs; the S2_Top Imol window moves by two grid steps because of
  the AUCell ties above).
