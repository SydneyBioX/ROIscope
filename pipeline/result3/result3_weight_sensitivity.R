#!/usr/bin/env Rscript
# Objective-weight sensitivity for Rmol + Rmorph in Data_ILC (Supplementary Fig. 4a,b).
# The joint window minimises the weighted Euclidean distance to the ideal point,
#   d = sqrt(w (1 - Rmol~)^2 + (1 - w) (1 - Rmorph~)^2),
# with Rmol~ and Rmorph~ min-max scaled over the eligible windows of each section (as select_joint in
# result3_cohort_roi_whole_section.R; w = 0.5 reproduces the Fig. 3i Rmol + Rmorph ROI, w = 1 is Rmol alone, w = 0 is Rmorph alone).
# For each weight, concordance with the whole section is computed exactly as in Fig. 3i: Jensen-Shannon similarity
# (1 - JSD / log 2) for cell-type and morphology composition and Pearson's r for mean pathway activity.
# Writes weight_sensitivity/{selected_windows,concordance}.csv.
suppressPackageStartupMessages({library(dplyr)})
source("paths.R")
root <- data_root
run_root <- file.path(root, "github", "local_data", "roiscope_grid_runs", "ilc")
ilc_dir <- file.path(root, "ILC", "ilc_data")
out <- file.path(root, "results_1_to_5", "result3", "weight_sensitivity")
dir.create(out, showWarnings = FALSE)
WEIGHTS <- seq(0, 1, by = 0.1)

# The 42 sections of Fig. 3i (those with a selected ROI for every strategy)
fig3 <- new_names(read.csv(file.path(root, "results_1_to_5", "result3", "result3_cohort_roi_wsi_correlations", "selected_rois.csv")))
sample_ids <- sort(unique(fig3$sample_id[fig3$method == "Rmol+Rmorph"]))
spots_all <- read.csv(file.path(ilc_dir, "bc_spots_um.csv"), stringsAsFactors = FALSE)
morph_all <- read.csv(file.path(ilc_dir, "STutility_spot_metadata.csv"), stringsAsFactors = FALSE)
cell_levels <- sort(unique(spots_all$cell_type[!is.na(spots_all$cell_type)]))
morph_levels <- sort(unique(morph_all$morph_class[!is.na(morph_all$morph_class) & morph_all$morph_class != ""]))

norm01 <- function(x) {b <- range(x, na.rm = TRUE); if (!all(is.finite(b)) || diff(b) == 0) return(rep(.5, length(x))); (x - b[1]) / diff(b)}
composition <- function(x, levels) as.numeric(prop.table(table(factor(x, levels = levels))))
jsd <- function(p, q) {m <- (p + q) / 2; kl <- function(a, b) {k <- a > 0; sum(a[k] * log(a[k] / b[k]))}; .5 * kl(p, m) + .5 * kl(q, m)}
safe_cor <- function(x, y) {k <- is.finite(x) & is.finite(y); if (sum(k) < 3 || sd(x[k]) == 0 || sd(y[k]) == 0) return(NA_real_); cor(x[k], y[k])}

win_rows <- conc_rows <- list()
for (sid in sample_ids) {
  grid <- new_names(read.csv(gzfile(file.path(run_root, sid, "grid_scores.csv.gz")), check.names = FALSE))
  valid <- which(grid$eligible %in% TRUE & is.finite(grid$Rmol) & is.finite(grid$Rmorph))
  sc <- norm01(grid$Rmol[valid]); sm <- norm01(grid$Rmorph[valid])
  spots <- spots_all[spots_all$sample_id == sid, ]
  morph <- morph_all[morph_all$ST == sid, c("raw_barcode", "morph_class")]
  spots$morph_class <- morph$morph_class[match(spots$barcode, morph$raw_barcode)]
  pw <- read.csv(file.path(ilc_dir, "pathway_scores", paste0(sid, ".csv")), check.names = FALSE)
  names(pw)[1] <- "barcode"; pm <- as.matrix(pw[match(spots$barcode, pw$barcode), -1]); storage.mode(pm) <- "double"
  vc <- !is.na(spots$cell_type); vm <- !is.na(spots$morph_class) & spots$morph_class != ""
  section_c <- composition(spots$cell_type[vc], cell_levels); section_m <- composition(spots$morph_class[vm], morph_levels)
  section_p <- colMeans(pm, na.rm = TRUE)
  for (w in WEIGHTS) {
    k <- valid[which.min(sqrt(w * (1 - sc)^2 + (1 - w) * (1 - sm)^2))]
    x0 <- grid$X_Coord[k]; y0 <- grid$Y_Coord[k]; h <- grid$box_um[k] / 2
    ins <- abs(spots$x_um - x0) <= h & abs(spots$y_um - y0) <= h
    win_rows[[length(win_rows) + 1]] <- data.frame(sample_id = sid, weight = w, X_Coord = x0, Y_Coord = y0,
      Rmol_scaled = sc[valid == k], Rmorph_scaled = sm[valid == k], n_spots = sum(ins))
    conc_rows[[length(conc_rows) + 1]] <- data.frame(sample_id = sid, weight = w,
      modality = c("Cell type", "Morphology", "Pathway"),
      concordance = c(1 - jsd(section_c, composition(spots$cell_type[ins & vc], cell_levels)) / log(2),
        1 - jsd(section_m, composition(spots$morph_class[ins & vm], morph_levels)) / log(2),
        safe_cor(section_p, colMeans(pm[ins, , drop = FALSE], na.rm = TRUE))))
  }
}
win <- bind_rows(win_rows); conc <- bind_rows(conc_rows)
# check: w = 0.5 must reproduce the Fig. 3i Rmol + Rmorph window
ref <- fig3[fig3$method == "Rmol+Rmorph", c("sample_id", "X_Coord", "Y_Coord")]
chk <- merge(win[win$weight == .5, ], ref, by = "sample_id")
cat("w = 0.5 reproduces Fig. 3i joint ROI in", sum(abs(chk$X_Coord.x - chk$X_Coord.y) < 1 & abs(chk$Y_Coord.x - chk$Y_Coord.y) < 1),
  "of", nrow(chk), "sections\n")
write.csv(win, file.path(out, "selected_windows.csv"), row.names = FALSE)
write.csv(conc, file.path(out, "concordance.csv"), row.names = FALSE)
print(conc |> group_by(weight, modality) |> summarise(median = round(median(concordance, na.rm = TRUE), 3), .groups = "drop") |>
  tidyr::pivot_wider(names_from = modality, values_from = median), n = 20)
# how far the window moves from the w = 0.5 choice
mv <- win |> group_by(sample_id) |> mutate(dist = sqrt((X_Coord - X_Coord[weight == .5])^2 + (Y_Coord - Y_Coord[weight == .5])^2)) |>
  group_by(weight) |> summarise(same_as_0.5 = mean(dist < 1), median_shift_um = median(dist))
print(mv, n = 20)
