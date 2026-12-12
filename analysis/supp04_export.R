# Write the figure-ready data for Supplementary Fig. 4: sensitivity of ROI
# selection to objective weights, ROI size and window step (defaults: equal
# weights, 1-mm ROI, 100-um step). Inputs are the saved sensitivity runs in
# results_1_to_5/sensitivity and result3/weight_sensitivity.
#   a, b  weight on Rmol in Rmol + Rmorph (Data_ILC, 42 sections)
#   c-e   ROI side length; f-h window step
#   c, f  cell-type concordance of Rmol and random ROIs with the whole section
#   d, g  pCR AUC of the Fig. 5c model; e, h  AUC of the stromal CD8+ fraction alone

source("paths.R")
main <- file.path(data_root, "results_1_to_5")
sen <- file.path(main, "sensitivity"); r3 <- file.path(main, "result3"); r5 <- file.path(main, "result5")
out <- "../data/supp4"
dir.create(out, recursive = TRUE, showWarnings = FALSE)
save <- function(d, name) write.csv(d, file.path(out, name), row.names = FALSE)

quartiles <- function(v) c(q1 = unname(quantile(v, 0.25, na.rm = TRUE)),
                           median = median(v, na.rm = TRUE),
                           q3 = unname(quantile(v, 0.75, na.rm = TRUE)))
summarise <- function(d, by) {
  s <- aggregate(list(v = d$v), d[by], quartiles)
  data.frame(s[by], s$v)
}
datasets <- c(xenium = "BCxenium", ilc = "Data_ILC", impress = "IMPRESS")

# a, b: objective weight
conc <- read.csv(file.path(r3, "weight_sensitivity", "concordance.csv"))
conc <- conc[conc$modality != "Pathway", ]
save(summarise(transform(conc, v = concordance), c("weight", "modality")),
     "supp4a_weight_concordance.csv")
ref <- new_names(read.csv(file.path(r3, "result3_cohort_roi_wsi_correlations",
                               "roi_wsi_per_sample_metrics.csv")))
ref <- ref[ref$method %in% c("S2omics", "Random") & ref$modality != "Pathway", ]
save(aggregate(agreement ~ method + modality, ref, median), "supp4a_fig3i_references.csv")
win <- read.csv(file.path(r3, "weight_sensitivity", "selected_windows.csv"))
same <- do.call(rbind, lapply(split(win, win$sample_id), function(z) {
  b <- z[z$weight == 0.5, ]
  data.frame(weight = z$weight,
             same = abs(z$X_Coord - b$X_Coord) < 1 & abs(z$Y_Coord - b$Y_Coord) < 1)
}))
save(setNames(aggregate(same ~ weight, same, mean), c("weight", "share_same_window")),
     "supp4b_same_window.csv")

# c-h
rd_comp <- read.csv(file.path(sen, "random_draws", "composition.csv"))
rd_auc <- read.csv(file.path(sen, "random_draws", "response_auc_by_repeat.csv"))
rd_cd8 <- read.csv(file.path(sen, "random_draws", "stromal_cd8_auc.csv"))
features <- new_names(read.csv(file.path(r5, "all_method_24_feature_model_input.csv"), check.names = FALSE))
whole_features <- features[features$method == "whole_section", ]
cd8_auc <- function(z) {          # AUC of the stromal CD8+ fraction, 95% DeLong interval
  x <- z$CD8_areaRatio_Stromal
  x[is.na(x)] <- 0
  ci <- as.numeric(pROC::ci.auc(pROC::roc(z$truth, x, levels = c(0, 1), direction = "<",
                                          quiet = TRUE)))
  c(q1 = ci[1], median = ci[2], q3 = ci[3])
}

sensitivity <- function(analysis, dir, xvar, other, other_value) {
  # composition: Rmol from the selection run; random, median of 20 draws per section
  cp <- new_names(read.csv(file.path(sen, dir, "composition.csv")))
  cp <- cp[cp$method == "Rmol", ]
  if (is.null(cp$step_um)) cp$step_um <- 100
  cp <- cp[cp[[other]] == other_value, ]
  rc <- rd_comp[rd_comp[[other]] == other_value, ]
  rc <- aggregate(js_similarity ~ dataset + sample_id + box_um + step_um, rc, median)
  both <- rbind(data.frame(cp[, c("dataset", "sample_id")], x = cp[[xvar]], method = "ROIscope",
                           v = cp$js_similarity),
                data.frame(rc[, c("dataset", "sample_id")], x = rc[[xvar]], method = "Random",
                           v = rc$js_similarity))
  # BCxenium: one value per patient (mean of its three sections)
  both$unit <- ifelse(both$dataset == "xenium", sub("_.*", "", both$sample_id), both$sample_id)
  both <- aggregate(v ~ dataset + unit + x + method, both, mean)
  s <- summarise(both, c("dataset", "x", "method"))
  n <- aggregate(unit ~ dataset + x, both[both$method == "ROIscope", ], length)
  s$units_with_roi <- n$unit[match(paste(s$dataset, s$x), paste(n$dataset, n$x))]
  s$dataset <- datasets[s$dataset]
  comp <- data.frame(analysis = analysis, s)

  # response: metabolism ROI from the selection run; random, median over draws
  ma <- new_names(read.csv(file.path(sen, dir, "response_auc_common_patients.csv")))
  whole_auc <- median(ma$auc[ma$method == "whole_section"])
  patients <- ma$n[1]
  ma <- ma[ma$method == "metabolism", ]
  ra <- rd_auc[rd_auc$analysis == analysis, ]
  ra <- aggregate(auc ~ box_um + step_um + draw, ra, median)
  lasso <- rbind(data.frame(summarise(transform(ma, x = ma[[xvar]], v = auc), "x"), method = "ROIscope"),
                 data.frame(summarise(transform(ra, x = ra[[xvar]], v = auc), "x"), method = "Random"))
  mf <- new_names(read.csv(file.path(sen, dir, "response_features.csv"), check.names = FALSE))
  common <- Reduce(intersect, split(mf$sid, paste(mf$method, mf[[xvar]])))
  stopifnot(length(common) == patients)
  mf <- mf[mf$method == "metabolism" & mf$sid %in% common, ]
  rc8 <- rd_cd8[rd_cd8$analysis == analysis, ]
  cd8 <- rbind(data.frame(do.call(rbind, lapply(split(mf, mf[[xvar]]), cd8_auc)),
                          x = sort(unique(mf[[xvar]])), method = "ROIscope"),
               data.frame(summarise(transform(rc8, x = rc8[[xvar]], v = auc), "x"), method = "Random"))
  resp <- rbind(data.frame(analysis = analysis, model = "24-feature LASSO", lasso),
                data.frame(analysis = analysis, model = "Stromal CD8+ alone", cd8))
  resp$patients <- patients
  whole <- data.frame(analysis = analysis, model = c("24-feature LASSO", "Stromal CD8+ alone"),
                      auc = c(whole_auc, cd8_auc(whole_features[whole_features$sid %in% common, ])[["median"]]))
  list(comp = comp, resp = resp, whole = whole)
}
size <- sensitivity("ROI size", "roi_size", "box_um", "step_um", 100)
step <- sensitivity("Grid step", "grid_step", "step_um", "box_um", 1000)
save(rbind(size$comp, step$comp), "supp4cf_concordance.csv")
save(rbind(size$resp, step$resp), "supp4dgeh_response_auc.csv")
save(rbind(size$whole, step$whole), "supp4dgeh_whole_section_auc.csv")
cat("Supplementary Fig. 4 data written to", out, "\n")
