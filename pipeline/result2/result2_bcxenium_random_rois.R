# BCxenium random ROIs, drawn with the same rule as IMPRESS (result5/result5_build_inputs.R) and ILC
# (result4/result4_masked_rebuild.R): one seeded uniform draw per section from the eligible core grid
# (1-mm windows fully inside the tissue mask with >= 30 cells), i.e. the windows ROIscope itself chooses from.
# Output: result2/result2_bcxenium_random_rois.csv (read by result2.R and result2_cohort_rf_classification.R).
source("paths.R")
ROOT <- data_root
MIN_CELLS <- 30L
stable_seed <- function(text) {values <- utf8ToInt(text)   # as in result5_build_inputs.R
  as.integer((sum(values * seq_along(values)) + 20261013L) %% .Machine$integer.max)}
grid_root <- file.path(ROOT, "github", "local_data", "roiscope_grid_runs", "xenium")
rows <- lapply(sort(list.dirs(grid_root, full.names = FALSE, recursive = FALSE)), function(sid) {
  f <- file.path(grid_root, sid, "grid_scores.csv.gz"); if (!file.exists(f)) return(NULL)
  grid <- read.csv(gzfile(f), check.names = FALSE)
  eligible <- which(as.logical(grid$eligible) & is.finite(grid$D) & grid$D >= MIN_CELLS)
  set.seed(stable_seed(sid)); pick <- eligible[sample.int(length(eligible), 1L)]
  data.frame(sample_id = sid, method = "Random", X_Coord = grid$X_Coord[pick], Y_Coord = grid$Y_Coord[pick],
    box_um = grid$box_um[pick], tissue_coverage = grid$tissue_coverage[pick], n_cells_grid = grid$D[pick],
    selection_rule = "Seeded uniform draw from current eligible grid")})
rois <- do.call(rbind, rows)
write.csv(rois, file.path(ROOT, "results_1_to_5", "result2", "result2_bcxenium_random_rois.csv"), row.names = FALSE)
print(rois[, c("sample_id", "X_Coord", "Y_Coord", "n_cells_grid")])
