# Write the figure-ready data for Supplementary Fig. 10: the Result 5 analysis
# repeated in TransNEO (72 HER2+ patients with a pCR label; scClassify labels of
# the GHIST predictions; transneo/ghist/transneo_validation.R).
#   a  held-out AUC per strategy (24 features, LASSO, leave-one-patient-out, 50 repetitions);
#      Random drawn 20 times (transneo_random_draws.R)
#   b  median AUC per strategy in IMPRESS and TransNEO (Random: over all draws and repetitions)
#   c  CD8+ share of stromal cells, whole section and metabolism ROI

source("paths.R")
root <- data_root
tn <- file.path(root, "transneo", "ghist")
main <- file.path(root, "results_1_to_5")
out <- "../data/supp10"
dir.create(out, recursive = TRUE, showWarnings = FALSE)
save <- function(d, name) write.csv(d, file.path(out, name), row.names = FALSE)

strategy <- c(proliferation = "Amol (proliferation)", immune = "Amol (immune)",
              migration = "Amol (migration)", cell_adhesion = "Amol (cell adhesion)",
              inflammation = "Amol (inflammation)", metabolism = "Amol (metabolism)",
              Rmol = "Rmol", Imol = "Imol", Bmol = "Bmol", D = "D", `D+Imol` = "D + Imol",
              `D+Bmol` = "D + Bmol", S2omics = "S2omics", Random = "Random",
              whole_section = "Whole section")
group <- function(m) ifelse(m %in% c("S2omics", "Random"), m, ifelse(m == "whole_section", "Whole section", "ROIscope"))

a <- new_names(read.csv(file.path(tn, "validation_scc", "lasso_auc_by_repeat.csv")))
a <- a[a$method != "Random", c("method", "repeat_id", "n", "auc")]
rd <- read.csv(file.path(tn, "validation_scc", "random_draws", "random_lasso_auc_by_repeat.csv"))
stopifnot(all(a$n == 72), all(table(a$method) == 50), all(rd$n == 72), all(table(rd$draw) == 50))
save(rbind(data.frame(strategy = strategy[a$method], group = group(a$method), draw = NA,
                      repetition = a$repeat_id, patients = a$n, auc = a$auc),
           data.frame(strategy = "Random", group = "Random", draw = rd$draw, repetition = rd$repeat_id,
                      patients = rd$n, auc = rd$auc)), "supp10a_auc_by_repetition.csv")
a <- rbind(a, data.frame(method = "Random", repeat_id = rd$repeat_id, n = rd$n, auc = rd$auc))

im <- new_names(rbind(read.csv(file.path(main, "result5", "auc_by_repeat.csv")),
                      read.csv(file.path(main, "supp_figures", "data", "S7_objective_auc_by_repeat.csv"))))
im <- im[im$model == "All 24: LASSO" & im$method != "Random", c("method", "repeat_id", "n", "auc")]
ird <- read.csv(file.path(main, "sensitivity", "random_draws", "response_auc_by_repeat.csv"))
ird <- ird[ird$analysis == "Grid step" & ird$box_um == 1000 & ird$step_um == 100, ]
im <- rbind(im, data.frame(method = "Random", repeat_id = ird$repeat_id, n = ird$n, auc = ird$auc))
med <- merge(aggregate(auc ~ method, im, median), aggregate(auc ~ method, a, median),
             by = "method", suffixes = c("_impress", "_transneo"))
stopifnot(nrow(med) == 15)
save(data.frame(strategy = strategy[med$method], group = group(med$method),
                median_auc_impress = med$auc_impress, median_auc_transneo = med$auc_transneo),
     "supp10b_median_auc.csv")

f <- new_names(read.csv(file.path(tn, "transneo_24_feature_model_input_scc.csv"), check.names = FALSE))
f <- f[!is.na(f$truth) & f$method %in% c("whole_section", "metabolism"), ]
stopifnot(!anyNA(f$CD8_areaRatio_Stromal), nrow(f) == 2 * 72)
save(data.frame(patient = f$sid, level = ifelse(f$method == "whole_section", "Whole section", "Metabolism ROI"),
                response = ifelse(f$truth == 1, "pCR", "non-pCR"),
                cd8_stromal_fraction = f$CD8_areaRatio_Stromal), "supp10c_stromal_cd8.csv")
cat("Supplementary Fig. 10 data written to", out, "\n")
