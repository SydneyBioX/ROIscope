# Check that the random ROIs used in the paper can be drawn again from the saved
# candidate-window grids. Each random ROI is one seeded uniform draw from the
# eligible 1-mm windows of a section, so the same grid and seed must give the
# same window.
#   BCxenium, IMPRESS, TransNEO: seed from the section name, windows with >= 30 cells
#     (result2_bcxenium_random_rois.R, result5_build_inputs.R, transneo_roi_coordinates.R)
#   Data_ILC: seed 20261013 + section number, windows fully inside the tissue
#     (result4_masked_rebuild.R)
# Writes nothing; stops if any ROI differs.

source("paths.R")
grids <- file.path(data_root, "github", "local_data", "roiscope_grid_runs")
results <- file.path(data_root, "results_1_to_5")

stable_seed <- function(text) {
  values <- utf8ToInt(text)
  as.integer((sum(values * seq_along(values)) + 20261013L) %% .Machine$integer.max)
}

redraw <- function(dataset, eligible_rule, seed_rule) {
  dirs <- list.dirs(file.path(grids, dataset), recursive = FALSE)
  dirs <- dirs[file.exists(file.path(dirs, "grid_scores.csv.gz"))]
  do.call(rbind, lapply(seq_along(dirs), function(i) {
    sid <- basename(dirs[i])
    grid <- read.csv(gzfile(file.path(dirs[i], "grid_scores.csv.gz")), check.names = FALSE)
    eligible <- eligible_rule(grid)
    if (!length(eligible)) return(NULL)
    set.seed(seed_rule(sid, i))
    pick <- eligible[sample.int(length(eligible), 1L)]
    data.frame(sample_id = sid, x = grid$X_Coord[pick], y = grid$Y_Coord[pick])
  }))
}
min_cells <- function(grid) which(as.logical(grid$eligible) & is.finite(grid$D) & grid$D >= 30)
full_tissue <- function(grid) which(grid$eligible & is.finite(grid$D) & grid$tissue_coverage >= 1 - 1e-12)
by_name <- function(sid, i) stable_seed(sid)
by_number <- function(sid, i) {
  n <- suppressWarnings(as.integer(sub("^ST", "", sid)))
  20261013L + if (is.finite(n)) n else i
}

compare <- function(label, new, saved) {
  m <- merge(new, saved, by = "sample_id", suffixes = c("", "_saved"))
  same <- abs(m$x - m$x_saved) < 1e-6 & abs(m$y - m$y_saved) < 1e-6
  cat(sprintf("%-9s %d of %d random ROIs reproduced (%d saved)\n", label, sum(same), nrow(m), nrow(saved)))
  if (!all(same) || nrow(m) != nrow(saved)) stop(label, ": random ROIs differ from the saved ones")
}

saved <- read.csv(file.path(results, "result2", "result2_bcxenium_random_rois.csv"))
compare("BCxenium", redraw("xenium", min_cells, by_name),
        data.frame(sample_id = saved$sample_id, x = saved$X_Coord, y = saved$Y_Coord))

saved <- read.csv(file.path(results, "result5", "current_core_and_s2omics_roi_coordinates.csv"))
saved <- saved[saved$method == "Random", ]
compare("IMPRESS", redraw("impress", min_cells, by_name),
        data.frame(sample_id = saved$sid, x = saved$X_Coord_um, y = saved$Y_Coord_um))

saved <- read.csv(file.path(results, "result4", "masked_result4_rois.csv"))
saved <- saved[saved$method == "Random", ]
compare("Data_ILC", redraw("ilc", full_tissue, by_number),
        data.frame(sample_id = saved$sample_id, x = saved$X_Coord, y = saved$Y_Coord))

saved <- read.csv(file.path(data_root, "transneo", "ghist", "transneo_roiscope_roi_coordinates_scc.csv"))
saved <- saved[saved$method == "Random", ]
compare("TransNEO", redraw("transneo_scc", min_cells, by_name),
        data.frame(sample_id = as.character(saved$sid), x = saved$X_Coord_um, y = saved$Y_Coord_um))
