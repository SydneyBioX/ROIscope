# Write the figure-ready data for Supplementary Fig. 6: the patch-pair analysis of
# Fig. 3h repeated in every Data_ILC section (8 x 8 grid, patches with >= 20 spots).
# Per-section correlations from pipeline/supp/supp_S6_patch_pairs.R.

source("paths.R")
supp <- file.path(data_root, "results_1_to_5/supp_figures/data")
out <- "../data/supp6"
dir.create(out, recursive = TRUE, showWarnings = FALSE)

pp <- read.csv(file.path(supp, "S4_patch_pair_correlations.csv"))
pp <- pp[pp$grid == 8 & pp$min_spots == 20 & is.finite(pp$r), ]
st1 <- pp[pp$sample_id == "ST1", ]
stopifnot(st1$n_pairs == 703, round(st1$r, 2) == 0.13)     # as Fig. 3h
write.csv(data.frame(section = pp$sample_id, region_pairs = pp$n_pairs, pearson_r = pp$r),
          file.path(out, "supp6_section_correlations.csv"), row.names = FALSE)
cat(sprintf("Supplementary Fig. 6: %d sections, median r = %.2f\n", nrow(pp), median(pp$r)))
