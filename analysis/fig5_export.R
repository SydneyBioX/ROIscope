# Write the figure-ready data for Fig. 5 (one file per panel), from the saved
# outputs of the result5 pipeline:
#   result5_figure_data.R         smoothed pathway landscapes of section HER2_111
#   result5_lasso_models.R        ROIs per strategy, 24-feature LASSO pCR models
#   result5_nonzero_frequency.R   how often each feature enters the LASSO fits
#   sensitivity/random_draws_response.R  the same model on 20 random draws
#   result5_niche_composition.R   cell types of the proliferation ROI, IMPRESS and TransNEO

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

# b: held-out pCR AUC of the 24-feature LASSO model, per repetition. Random: 20
# draws x 50 repetitions (1-mm windows, 100-um step, all 61 patients)
auc <- new_names(read.csv(file.path(r5, "auc_by_repeat.csv")))
auc <- auc[auc$model == "All 24: LASSO" & auc$method %in% setdiff(names(strategy), "Random"), ]
rd <- read.csv(file.path(paper_dir, "sensitivity", "random_draws", "response_auc_by_repeat.csv"))
rd <- rd[rd$analysis == "Grid step" & rd$box_um == 1000 & rd$step_um == 100, ]
stopifnot(all(rd$n == 61), length(unique(rd$draw)) == 20, all(table(rd$draw) == 50))
save(rbind(data.frame(strategy = strategy[auc$method], draw = NA, repetition = auc$repeat_id,
                      patients = auc$n, auc = auc$auc),
           data.frame(strategy = "Random", draw = rd$draw, repetition = rd$repeat_id,
                      patients = rd$n, auc = rd$auc)), "fig5b_auc_by_repetition.csv")

# c: features of the metabolism-ROI model (non-zero in >= 10% of fits) and the
# group with higher values (Wilcoxon, BH-adjusted)
d <- read.csv(file.path(r5, "panel_D_metabolism_model_features.csv"))
save(data.frame(feature = d$label, nonzero_fits = d$nonzero_count, fits = d$fits,
                nonzero_frequency = d$nonzero_frequency, p = d$p, q = d$p_adj,
                direction = d$dir), "fig5c_metabolism_model_features.csv")

# d: stromal CD8+ fraction per patient, whole section and metabolism ROI
e <- read.csv(file.path(r5, "panel_F_stromal_cd8_cohort.csv"))
save(data.frame(patient = e$sid, level = e$level, response = e$response,
                cd8_stromal_fraction = e$cd8s), "fig5d_stromal_cd8.csv")

# e: share of immune cells (B, plasma, CD4 T, CD8 T, macrophages, dendritic and
# mast cells) in the whole section and the proliferation ROI, IMPRESS and TransNEO
ct <- read.csv(file.path(r5, "cv5fold_100", "niche_celltypes.csv"))
immune <- ct$cell_type %in% c("B Cells", "Plasma", "CD4 T", "CD8 T", "IRF7+ DC", "LAMP3+ DC",
                              "Mast cells") | grepl("Macrophage", ct$cell_type)
n <- aggregate(cbind(cells = n, immune = n * immune) ~ cohort + sid + truth + level, ct, sum)
stopifnot(sum(n$cohort == "TransNEO") == 2 * 72, sum(n$cohort == "IMPRESS") == 2 * 61)
n <- n[order(n$cohort, n$sid, n$level), ]
save(data.frame(cohort = n$cohort, patient = n$sid, response = ifelse(n$truth == 1, "pCR", "non-pCR"),
                level = ifelse(n$level == "Niche", "Proliferation ROI", "Whole section"),
                cells = n$cells, immune_share = n$immune / n$cells), "fig5e_immune_share.csv")

cat("Fig. 5 data written to", out, "\n")
