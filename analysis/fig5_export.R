# Write the figure-ready data for Fig. 5 (one file per panel), from the saved
# outputs of the result5 pipeline:
#   result5_pathway_landscapes.R  smoothed pathway landscapes of section HER2_111
#   result5_lasso_models.R        ROIs per strategy, 24-feature LASSO pCR models
#   result5_roi_composition.R     cell-type composition of each ROI
#   result5_nonzero_frequency.R   how often each feature enters the LASSO fits

source("paths.R")
paper_dir <- file.path(data_root, "results_1_to_5")
r5 <- file.path(paper_dir, "result5")
out <- "../data/fig5"
dir.create(out, recursive = TRUE, showWarnings = FALSE)
save <- function(d, name) write.csv(d, file.path(out, name), row.names = FALSE)

pathways <- c(proliferation = "Proliferation", immune = "Immune", migration = "Migration",
              cell_adhesion = "Cell adhesion", inflammation = "Inflammation",
              metabolism = "Metabolism")
strategy <- c(pathways, S2omics = "S2omics", whole_section = "Whole section", Random = "Random")

# a: pathway landscapes of HER2_111 (its six ROIs do not overlap). Pathway score
# per cell, averaged within 500 um of each 100 um bin, as a within-section
# percentile; the figure colours the top 20%.
section <- "HER2_111"
land <- readRDS(file.path(r5, "panel_A_options", paste0("landscape_", section, ".rds")))
a <- do.call(rbind, lapply(names(pathways), function(m) {
  b <- land[is.finite(land[[m]]), ]
  data.frame(pathway = pathways[[m]], x_um = b$bx, y_um = b$by,
             percentile = rank(b[[m]]) / nrow(b))
}))
save(a, "fig5a_landscapes.csv")
rois <- new_names(read.csv(file.path(r5, "current_core_and_s2omics_roi_coordinates.csv")))
ra <- rois[rois$sid == section & rois$method %in% names(pathways), ]
save(data.frame(pathway = pathways[ra$method], x_um = ra$X_Coord_um, y_um = ra$Y_Coord_um,
                size_um = ra$box_um), "fig5a_rois.csv")

# b: mean cell-type composition of each pathway ROI over the 61 patients
comp <- new_names(read.csv(file.path(r5, "panel_A_options", "roi_celltype_composition_all_strategies.csv"),
                 check.names = FALSE))
cell_types <- c("ECM1+ Malignant", "ACTA2+ Myoepi", "Fibroblast", "VWF+ Endothelial",
                "Macrophage", "IRF7+ DC", "Plasma", "B Cells", "CD4 T", "Unassigned")
comp <- comp[comp$method %in% c(names(pathways), "whole_section"), ]
m <- aggregate(comp[cell_types], list(method = comp$method), mean, na.rm = TRUE)
m[cell_types] <- m[cell_types] / rowSums(m[cell_types])
save(do.call(rbind, lapply(cell_types, function(t)
  data.frame(strategy = strategy[m$method], cell_type = t, share = m[[t]]))),
  "fig5b_roi_composition.csv")

# c: held-out pCR AUC of the 24-feature LASSO model, per repetition
auc <- new_names(read.csv(file.path(r5, "auc_by_repeat.csv")))
auc <- auc[auc$model == "All 24: LASSO" & auc$method %in% names(strategy), ]
save(data.frame(strategy = strategy[auc$method], repetition = auc$repeat_id,
                patients = auc$n, auc = auc$auc), "fig5c_auc_by_repetition.csv")

# d: features of the metabolism-ROI model (non-zero in >= 10% of fits) and the
# group with higher values (Wilcoxon, BH-adjusted)
d <- read.csv(file.path(r5, "panel_D_metabolism_model_features.csv"))
save(data.frame(feature = d$label, nonzero_fits = d$nonzero_count, fits = d$fits,
                nonzero_frequency = d$nonzero_frequency, p = d$p, q = d$p_adj,
                direction = d$dir), "fig5d_metabolism_model_features.csv")

# e: stromal CD8+ fraction per patient, whole section and metabolism ROI
e <- read.csv(file.path(r5, "panel_F_stromal_cd8_cohort.csv"))
save(data.frame(patient = e$sid, level = e$level, response = e$response,
                cd8_stromal_fraction = e$cd8s), "fig5e_stromal_cd8.csv")

cat("Fig. 5 data written to", out, "\n")
