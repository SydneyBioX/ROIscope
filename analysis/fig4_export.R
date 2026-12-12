# Write the figure-ready data for Fig. 4 (one file per panel), from the saved
# outputs of the Result 4 pipeline (pipeline/result4/):
#   result4_masked_rebuild.R    ROIs and pseudobulk per strategy
#   result4_noD_analysis.R      cross-validated subtype classifier, SCAN-B transfer
#   result4_combinations.R      combinations of up to three objectives
#   result4_celltype_subtype.R  cell-type differences between subtypes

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
# ordered by the AUC of the patient-level ensemble
cv <- new_names(read.csv(file.path(r4, "matched_nested_internal_cv_metrics.csv")))
save(data.frame(strategy = label(cv$method), repetition = cv$repeat_id, auc = cv$AUC),
     "fig4c_auc_by_repetition.csv")
boot <- new_names(read.csv(file.path(r4, "matched_nested_patient_bootstrap_auc.csv")))
save(data.frame(strategy = label(boot$method), patients = boot$n, auc = boot$AUC,
                lower_95 = boot$lower_95, upper_95 = boot$upper_95),
     "fig4c_ensemble_auc.csv")

# d: SCAN-B C-index of the predicted subtype, per transfer run
ci <- new_names(read.csv(file.path(r4, "result4_scanb_cindex.csv")))
save(data.frame(strategy = label(ci$method), run = ci$repeat_id, endpoint = ci$endpoint,
                cindex = ci$cindex), "fig4d_scanb_cindex.csv")

# e: every combination of up to three objectives
combo <- new_names(read.csv(file.path(r4, "result4_combo_metrics.csv")))
combo$strategy <- label(combo$method)
save(combo[, c("strategy", "AUC", "AUC_lo", "AUC_hi", "P_recall", "NSE_recall",
               "C_OS", "C_RFI")], "fig4e_combinations.csv")

cat("Fig. 4 data written to", out, "\n")
