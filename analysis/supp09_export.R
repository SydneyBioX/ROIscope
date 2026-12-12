# Write the figure-ready data for Supplementary Fig. 9: response prediction from
# S2omics ROIs in IMPRESS. Patients with a non-empty S2omics ROI (58 of 61).
#   a-c  cells and the 24 model features of each ROI (one row per patient and strategy)
#   d    LASSO AUC with shuffled pCR labels, and the observed median AUCs (Fig. 5c)
# Inputs: result5/all_method_24_feature_model_input.csv, null_auc_shuffled_labels.csv
# and auc_by_repeat.csv.

source("paths.R")
r5 <- file.path(data_root, "results_1_to_5/result5")
out <- "../data/supp9"
dir.create(out, recursive = TRUE, showWarnings = FALSE)
save <- function(d, name) write.csv(d, file.path(out, name), row.names = FALSE)

strategy <- c(whole_section = "Whole section", Random = "Random", S2omics = "S2omics",
              proliferation = "Amol (proliferation)", immune = "Amol (immune)",
              migration = "Amol (migration)", cell_adhesion = "Amol (cell adhesion)",
              inflammation = "Amol (inflammation)", metabolism = "Amol (metabolism)")

f <- new_names(read.csv(file.path(r5, "all_method_24_feature_model_input.csv"), check.names = FALSE))
features <- grep("_(areaRatio|prop)_", names(f), value = TRUE)
for (v in features) f[[v]][is.na(f[[v]])] <- 0     # as in the model: an absent compartment scores 0
f <- f[f$method %in% names(strategy) & f$sid %in% f$sid[f$method == "S2omics"], ]
stopifnot(length(unique(f$sid)) == 58, length(features) == 24)
save(data.frame(patient = f$sid, strategy = strategy[f$method],
                response = ifelse(f$truth == 1, "pCR", "non-pCR"), cells = f$n_cells,
                f[features], check.names = FALSE), "supp9abc_roi_features.csv")

shuffled <- new_names(read.csv(file.path(r5, "null_auc_shuffled_labels.csv")), cols = "features")
save(data.frame(features = ifelse(shuffled$features == "S2omics", "S2omics", "Amol (metabolism)"),
                run = shuffled$perm, auc = shuffled$auc), "supp9d_shuffled_label_auc.csv")
obs <- new_names(read.csv(file.path(r5, "auc_by_repeat.csv")))
obs <- obs[obs$model == "All 24: LASSO" & obs$method %in% c("whole_section", "Random", "S2omics", "metabolism"), ]
obs <- aggregate(auc ~ method, obs, median)
save(data.frame(strategy = strategy[obs$method], median_auc = obs$auc), "supp9d_observed_auc.csv")
cat("Supplementary Fig. 9 data written to", out, "\n")
