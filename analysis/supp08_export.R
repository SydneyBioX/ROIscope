# Write the figure-ready data for Supplementary Fig. 8: pCR prediction in
# IMPRESS from ROIs selected by every ROIscope objective, from the ROI with the
# highest tumour-cell fraction, and from the comparators.
#   a  held-out AUC of the 24-feature LASSO (leave-one-patient-out, 50 repetitions),
#      plus the AUC with shuffled pCR labels
#   b  stromal CD8+ fraction in the tumour-rich ROI, the whole section and the
#      metabolism ROI
# Inputs: result5/auc_by_repeat.csv (Amol pathways, D + Imol, D + Bmol, S2omics,
# random, whole section), supp_figures/data/S7_objective_auc_by_repeat.csv (Rmol,
# Imol, Bmol, D), result5/tumour_roi (result5_tumour_roi.R, result5_tumour_lasso.R)
# and result5/null_auc_shuffled_labels.csv.

source("paths.R")
main <- file.path(data_root, "results_1_to_5")
r5 <- file.path(main, "result5")
out <- "../data/supp8"
dir.create(out, recursive = TRUE, showWarnings = FALSE)
save <- function(d, name) write.csv(d, file.path(out, name), row.names = FALSE)

strategy <- c(proliferation = "Amol (proliferation)", immune = "Amol (immune)",
              migration = "Amol (migration)", cell_adhesion = "Amol (cell adhesion)",
              inflammation = "Amol (inflammation)", metabolism = "Amol (metabolism)",
              Rmol = "Rmol", Imol = "Imol", Bmol = "Bmol", D = "D", `D+Imol` = "D + Imol",
              `D+Bmol` = "D + Bmol", Tumour = "Tumour-rich", S2omics = "S2omics",
              Random = "Random", whole_section = "Whole section")
group <- c(setNames(rep("ROIscope", 12), names(strategy)[1:12]), Tumour = "Tumour-rich",
           S2omics = "S2omics", Random = "Random", whole_section = "Whole section")

lasso <- function(d) d[d$model == "All 24: LASSO", c("method", "repeat_id", "n", "auc")]
tum <- new_names(read.csv(file.path(r5, "tumour_roi", "tumour_roi_auc_by_repeat.csv")))
a <- rbind(lasso(new_names(read.csv(file.path(r5, "auc_by_repeat.csv")))),
           lasso(new_names(read.csv(file.path(main, "supp_figures", "data", "S7_objective_auc_by_repeat.csv")))),
           tum[tum$method == "Tumour", c("method", "repeat_id", "n", "auc")])
stopifnot(setequal(a$method, names(strategy)), all(table(a$method) == 50))
save(data.frame(strategy = strategy[a$method], group = group[a$method], repetition = a$repeat_id,
                patients = a$n, auc = a$auc), "supp8a_auc_by_repetition.csv")

shuffled <- new_names(read.csv(file.path(r5, "null_auc_shuffled_labels.csv")), cols = "features")
save(data.frame(features = ifelse(shuffled$features == "S2omics", "S2omics", "Amol (metabolism)"),
                run = shuffled$perm, auc = shuffled$auc), "supp8a_shuffled_label_auc.csv")

# b: CD8+ share of stromal cells; ROIs without stromal cells count as 0
f <- new_names(read.csv(file.path(r5, "all_method_24_feature_model_input.csv"), check.names = FALSE))
t <- new_names(read.csv(file.path(r5, "tumour_roi", "tumour_roi_24_feature_model_input.csv"), check.names = FALSE))
cols <- c("sid", "method", "truth", "CD8_areaRatio_Stromal")
b <- rbind(t[t$method == "Tumour", cols], f[f$method %in% c("whole_section", "metabolism"), cols])
b$CD8_areaRatio_Stromal[is.na(b$CD8_areaRatio_Stromal)] <- 0
level <- c(Tumour = "Tumour-rich ROI", whole_section = "Whole section", metabolism = "Metabolism ROI")
save(data.frame(patient = b$sid, level = level[b$method],
                response = ifelse(b$truth == 1, "pCR", "non-pCR"),
                cd8_stromal_fraction = b$CD8_areaRatio_Stromal), "supp8b_stromal_cd8.csv")
cat("Supplementary Fig. 8 data written to", out, "\n")
