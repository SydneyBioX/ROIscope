# Write the figure-ready data for Supplementary Fig. 11: CD8+ share of stromal
# cells per IMPRESS patient, in the whole section and the metabolism ROI (the
# values of Fig. 5e, from result5/panel_F_stromal_cd8_cohort.csv).

source("paths.R")
r5 <- file.path(data_root, "results_1_to_5/result5")
out <- "../data/supp11"
dir.create(out, recursive = TRUE, showWarnings = FALSE)

d <- read.csv(file.path(r5, "panel_F_stromal_cd8_cohort.csv"))
stopifnot(nrow(d) == 2 * 61)
write.csv(data.frame(patient = d$sid, level = d$level, response = d$response,
                     cd8_stromal_fraction = d$cd8s),
          file.path(out, "supp11_stromal_cd8.csv"), row.names = FALSE)
cat("Supplementary Fig. 11 data written to", out, "\n")
