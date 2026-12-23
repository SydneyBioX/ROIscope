#!/bin/bash
# Run the whole analysis, from the processed datasets to the outputs read by
# analysis/*_export.R. Set ROISCOPE_DATA first (see README.md). Each step logs to
# logs/<step>.log; the run stops at the first step that fails. Steps that keep
# caches reuse them, so a rerun only recomputes what is missing.
set -e
cd "$(dirname "$0")"
mkdir -p logs
step() { name=$1; shift; echo "$(date +%H:%M) $name"; "$@" > "logs/$name.log" 2>&1; }

# TransNEO cell tables and scClassify labels (slow; skip if transneo/ghist/cells and scclassify exist)
if [ "$RUN_TRANSNEO_PREP" = "true" ]; then
  step transneo_cells python3 transneo/prepare_ghist_cells.py
  step transneo_scclassify Rscript transneo/annotate_scclassify.R
fi

# S2omics ROIs as returned (BCxenium, IMPRESS)
step s2omics_rois python3 s2omics/build_s2omics_rotated_rois.py
step s2omics_impress python3 s2omics/update_impress_hires.py

# Candidate 1-mm windows and their objective scores
for d in xenium ilc impress transneo_scc; do step grids_$d Rscript grids/run_all_objectives.R $d; done

# ROIs
step rmol_rois Rscript result2/result2_rmol_rois.R
step bcxenium_random Rscript result2/result2_bcxenium_random_rois.R
step ilc_rois Rscript result4/result4_masked_rebuild.R
step transneo_rois env TRANSNEO_LABELS=scc Rscript transneo/transneo_roi_coordinates.R
step check_random Rscript check_random_rois.R

# Result 5 (IMPRESS treatment response)
step r5_inputs Rscript result5/result5_build_inputs.R
step r5_lasso Rscript result5/result5_lasso_models.R
step r5_nonzero Rscript result5/result5_nonzero_frequency.R
step r5_pseudobulk Rscript result5/result5_pcr_de.R
step r5_composition Rscript result5/result5_roi_composition.R
step r5_null Rscript result5/result5_null_auc.R
step r5_tumour_roi Rscript result5/result5_tumour_roi.R
step r5_tumour_lasso Rscript result5/result5_tumour_lasso.R
step r5_figure_data Rscript result5/result5_figure_data.R
step r5_objectives Rscript supp/supp_S7_objective_response_data.R

# Result 3 (Data_ILC morphology and cell type)
step r3_cohort Rscript result3/result3_cohort_roi_whole_section.R
step r3_weights Rscript result3/result3_weight_sensitivity.R
step s6_patch_pairs Rscript supp/supp_S6_patch_pairs.R

# Result 2 (preservation of the whole section)
step r2_ilc_inputs Rscript result2/result2_ilc_inputs.R
step r2_rf_xenium env R2RF_DATASET=xenium Rscript result2/result2_cohort_rf_classification.R
step r2_rf_impress env R2RF_DATASET=impress Rscript result2/result2_cohort_rf_classification.R
step r2_s1top Rscript result2/result2_s1top_panels.R
step r2_impress_example Rscript result2/result2_impress_panels.R
step r2_top3 Rscript result2/result2_top3_rmol_all_sections.R
step r2_agreement Rscript result2/result2.R

# Result 4 (ILC subtypes)
step r4_classification Rscript result4/result4_noD_analysis.R
step r4_combinations Rscript result4/result4_combinations.R
step r4_celltypes Rscript result4/result4_celltype_subtype.R
step r4_cindex Rscript result4/result4_scanb_cindex.R
step r4_random_draws Rscript result4/result4_random_draws.R

# TransNEO validation
step transneo_features env TRANSNEO_LABELS=scc Rscript transneo/transneo_features.R
step transneo_validation env TRANSNEO_LABELS=scc Rscript transneo/transneo_validation.R
step transneo_random_draws Rscript transneo/transneo_random_draws.R
step r5_niche Rscript result5/result5_niche_composition.R

# Sensitivity analyses (Supplementary Fig. 4)
step sens_roi_size bash sensitivity/run_roi_size.sh
step sens_grid_step bash sensitivity/run_grid_step.sh
step sens_random_draws bash sensitivity/run_random_draws.sh

# Supplementary Fig. 1
step s1_full_grid Rscript supp/supp_S1_full_grid.R
step s1_he python3 supp/supp_S1_s2top_he.py

echo "$(date +%H:%M) done"
