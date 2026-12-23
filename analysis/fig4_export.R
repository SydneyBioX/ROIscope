# Write the figure-ready data for Fig. 4 (one file per panel), from the saved
# outputs of the Result 4 pipeline (pipeline/result4/):
#   result4_masked_rebuild.R    ROIs and pseudobulk per strategy
#   result4_noD_analysis.R      cross-validated subtype classifier, SCAN-B transfer
#   result4_combinations.R      combinations of up to three objectives
#   result4_celltype_subtype.R  cell-type differences between subtypes
#   result4_random_draws.R      the Random comparator drawn 20 times

source("paths.R")
paper_dir <- data_root
r4 <- file.path(paper_dir, "results_1_to_5", "result4")
out <- "../data/fig4"
dir.create(out, recursive = TRUE, showWarnings = FALSE)
save <- function(d, name) write.csv(d, file.path(out, name), row.names = FALSE)

label <- function(m) {
  m <- ifelse(m == "whole_section", "Whole section", m)
  gsub("+", " + ", m, fixed = TRUE)
}

# a: whole-section composition of each patient, grouped into CAFs, tumour, other
gt <- read.csv(file.path(paper_dir, "ILC", "ilc_subtype_ground_truth.csv"))
gt <- gt[gt$subtype %in% c("NSE", "P"), ]
cell <- new_names(read.csv(file.path(r4, "masked_celltype_composition.csv")))
wc <- cell[cell$method == "whole_section" & cell$sample_id %in% gt$sample, ]
wc$group <- ifelse(wc$cell_type == "CAFs", "Stroma (CAFs)",
                   ifelse(wc$cell_type == "Cancer.Epithelial", "Tumour", "Other cells"))
a <- aggregate(prop ~ sample_id + group, wc, sum)
a$subtype <- gt$subtype[match(a$sample_id, gt$sample)]
names(a) <- c("section", "group", "proportion", "subtype")
save(a, "fig4a_section_composition.csv")

# b: cell types that differ between P and NSE, in each ROI and the whole section
ce <- new_names(read.csv(file.path(r4, "result4_celltype_subtype_enrichment.csv")))
save(data.frame(strategy = label(ce$method), cell_type = ce$cell_type, n = ce$n,
                mean_NSE = ce$mean_NSE, mean_P = ce$mean_P, cohens_d = ce$d,
                p = ce$p, q = ce$q, r_with_whole_section = ce$r_vs_whole_section),
     "fig4b_celltype_differences.csv")

# c: held-out AUC of NSE vs P, per cross-validation repetition; strategies are
# ordered by the AUC of the patient-level ensemble. Random: 20 draws x 50
# repetitions; its ensemble AUC is the median over draws, with the 2.5th and
# 97.5th percentiles over draws in place of a bootstrap interval.
rd <- file.path(r4, "random_draws")
cv <- new_names(read.csv(file.path(r4, "matched_nested_internal_cv_metrics.csv")))
cv <- cv[cv$method != "Random", ]
rcv <- read.csv(file.path(rd, "random_cv_auc.csv"))
save(rbind(data.frame(strategy = label(cv$method), draw = NA, repetition = cv$repeat_id, auc = cv$AUC),
           data.frame(strategy = "Random", draw = rcv$draw, repetition = rcv$repeat_id, auc = rcv$AUC)),
     "fig4c_auc_by_repetition.csv")
boot <- new_names(read.csv(file.path(r4, "matched_nested_patient_bootstrap_auc.csv")))
boot <- boot[boot$method != "Random", ]
draw_metrics <- read.csv(file.path(rd, "random_draw_metrics.csv"))
save(rbind(data.frame(strategy = label(boot$method), patients = boot$n, auc = boot$AUC,
                      lower_95 = boot$lower_95, upper_95 = boot$upper_95),
           data.frame(strategy = "Random", patients = 22, auc = median(draw_metrics$AUC),
                      lower_95 = unname(quantile(draw_metrics$AUC, 0.025)), upper_95 = unname(quantile(draw_metrics$AUC, 0.975)))),
     "fig4c_ensemble_auc.csv")

# d: SCAN-B C-index of the predicted subtype, per transfer run (Random: per draw and run)
ci <- new_names(read.csv(file.path(r4, "result4_scanb_cindex.csv")))
ci <- ci[ci$method != "Random", ]
rci <- read.csv(file.path(rd, "random_scanb_cindex.csv"))
save(rbind(data.frame(strategy = label(ci$method), draw = NA, run = ci$repeat_id, endpoint = ci$endpoint,
                      cindex = ci$cindex),
           data.frame(strategy = "Random", draw = rci$draw, run = rci$repeat_id, endpoint = rci$endpoint,
                      cindex = rci$cindex)), "fig4d_scanb_cindex.csv")

# e: every combination of up to three objectives; Random is the median over the
# 20 draws (AUC_lo, AUC_hi: 2.5th and 97.5th percentiles over draws)
combo <- new_names(read.csv(file.path(r4, "result4_combo_metrics.csv")))
combo <- combo[combo$method != "Random", ]
combo <- rbind(combo[, c("method", "AUC", "AUC_lo", "AUC_hi", "P_recall", "NSE_recall", "C_OS", "C_RFI")],
               data.frame(method = "Random", AUC = median(draw_metrics$AUC), AUC_lo = unname(quantile(draw_metrics$AUC, 0.025)),
                          AUC_hi = unname(quantile(draw_metrics$AUC, 0.975)), P_recall = median(draw_metrics$P_recall),
                          NSE_recall = median(draw_metrics$NSE_recall), C_OS = median(draw_metrics$C_OS), C_RFI = median(draw_metrics$C_RFI)))
combo$strategy <- label(combo$method)
save(combo[, c("strategy", "AUC", "AUC_lo", "AUC_hi", "P_recall", "NSE_recall",
               "C_OS", "C_RFI")], "fig4e_combinations.csv")

cat("Fig. 4 data written to", out, "\n")
