# Write the figure-ready data for Supplementary Fig. 8: held-out pCR AUC in IMPRESS
# for ROIs from every ROIscope objective, the tumour-richest ROI, the comparators
# and shuffled pCR labels. Random: 20 draws x 50 repetitions.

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
a <- a[a$method != "Random", ]
stopifnot(setequal(a$method, setdiff(names(strategy), "Random")), all(table(a$method) == 50))
rd <- read.csv(file.path(main, "sensitivity", "random_draws", "response_auc_by_repeat.csv"))
rd <- rd[rd$analysis == "Grid step" & rd$box_um == 1000 & rd$step_um == 100, ]
save(rbind(data.frame(strategy = strategy[a$method], group = group[a$method], draw = NA,
                      repetition = a$repeat_id, patients = a$n, auc = a$auc),
           data.frame(strategy = "Random", group = "Random", draw = rd$draw, repetition = rd$repeat_id,
                      patients = rd$n, auc = rd$auc)), "supp8a_auc_by_repetition.csv")

shuffled <- new_names(read.csv(file.path(r5, "null_auc_shuffled_labels.csv")), cols = "features")
save(data.frame(features = ifelse(shuffled$features == "S2omics", "S2omics", "Amol (metabolism)"),
                run = shuffled$perm, auc = shuffled$auc), "supp8a_shuffled_label_auc.csv")

cat("Supplementary Fig. 8 data written to", out, "\n")
