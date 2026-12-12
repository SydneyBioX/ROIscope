# ROIscope ROI coordinates for the HER2+ TransNEO slides (GHIST+ predictions), selected exactly as for
# IMPRESS in results_1_to_5/result5/result5_build_inputs.R and the Supplementary Fig. 8a objectives:
# six pathway (Amol) ROIs, D+Imol and D+Bmol (ideal-point Euclidean rule), the single objectives D, Rmol,
# Bmol and Imol, and one Random ROI drawn with the same per-sample seed rule from the eligible windows.
# Input: github/local_data/roiscope_grid_runs/transneo/<slide>/grid_scores.csv.gz
# Output: transneo/ghist/transneo_roiscope_roi_coordinates.csv (centre in um and level-0 SVS px; 1-mm square)
source("paths.R")
ROOT <- data_root
LABELS <- Sys.getenv("TRANSNEO_LABELS", "ghist")   # "ghist" = GHIST+ 9 classes; "scc" = scClassify 17 types
SFX <- if (LABELS == "scc") "_scc" else ""
GRID_ROOT <- file.path(ROOT, "github", "local_data", "roiscope_grid_runs", paste0("transneo", SFX))
CELLS <- file.path(ROOT, "transneo", "ghist", "cells")
source("core/roiscope_objectives.R")
source("core/roiscope_grid.R")
MIN_CELLS <- 30L
OBJECTIVE <- list(
  proliferation = "Amol_proliferation", immune = "Amol_immune", migration = "Amol_migration",
  cell_adhesion = "Amol_cell_adhesion", inflammation = "Amol_inflammation", metabolism = "Amol_metabolism",
  `D+Imol` = c("D", "Imol"), `D+Bmol` = c("D", "Bmol"), D = "D", Rmol = "Rmol", Bmol = "Bmol", Imol = "Imol")
stable_seed <- function(text) {   # identical to result5_build_inputs.R
  values <- utf8ToInt(text)
  as.integer((sum(values * seq_along(values)) + 20261013L) %% .Machine$integer.max)
}
rows <- list()
for (grid_file in sort(list.files(GRID_ROOT, "grid_scores[.]csv[.]gz$", recursive = TRUE, full.names = TRUE))) {
  sid <- basename(dirname(grid_file))
  grid <- new_names(read.csv(gzfile(grid_file), check.names = FALSE))
  meta <- jsonlite::fromJSON(file.path(CELLS, sid, "meta.json"))
  summ <- jsonlite::fromJSON(file.path(ROOT, "results_1_to_5", "Eugenie", meta$folder, "SUMMARY.json"))
  to_l0 <- function(um, axis) summ$crop_level0_ltwh[axis] + um / meta$um_per_px / summ$scale_xy[axis]
  add <- function(method, sel, rule) {
    rows[[paste(sid, method)]] <<- data.frame(
      sid = sid, method = method, X_Coord_um = sel$X_Coord, Y_Coord_um = sel$Y_Coord,
      x_l0_px = round(to_l0(sel$X_Coord, 1), 1), y_l0_px = round(to_l0(sel$Y_Coord, 2), 1),
      side_l0_px = round(1000 / meta$svs_mpp, 1), box_um = sel$box_um,
      tissue_coverage = sel$tissue_coverage, n_cells_grid = sel$D, selection_rule = rule)
  }
  for (method in names(OBJECTIVE)) {
    sel <- tryCatch(roiscope_select_from_grid(grid, OBJECTIVE[[method]], method = "euclidean"),
      error = function(e) NULL)
    if (!is.null(sel)) add(method, sel, sel$selection_rule)
  }
  eligible <- which(as.logical(grid$eligible) & is.finite(grid$D) & grid$D >= MIN_CELLS)
  if (length(eligible)) {
    set.seed(stable_seed(sid))
    add("Random", grid[eligible[sample.int(length(eligible), 1L)], ],
      "Seeded uniform draw from current eligible grid")
  }
}
rois <- do.call(rbind, rows); rownames(rois) <- NULL
out <- file.path(ROOT, "transneo", "ghist", paste0("transneo_roiscope_roi_coordinates", SFX, ".csv"))
write.csv(rois, out, row.names = FALSE)
cat(sprintf("%d ROIs for %d slides -> %s\n", nrow(rois), length(unique(rois$sid)), out))
print(table(rois$method))
