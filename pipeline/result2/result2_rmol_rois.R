# Rmol ROIs for Fig. 2 from the saved tissue-masked grids (roiscope_select_from_grid(grid, "Rmol")).
# IMPRESS coordinates are converted to raw centroid units (um / 1.253), as used by result2.R.
source("paths.R")
ROOT <- data_root
source("core/roiscope_objectives.R"); source("core/roiscope_grid.R")
G <- file.path(ROOT, "github/local_data/roiscope_grid_runs")
pick <- function(ds, sid) {g <- new_names(read.csv(gzfile(file.path(G, ds, sid, "grid_scores.csv.gz")))); g$eligible <- as.logical(g$eligible)
  b <- roiscope_select_from_grid(g, "Rmol", method = "euclidean")
  data.frame(dataset = ds, sample_id = sid, method = "Rmol", X_um = b$X_Coord, Y_um = b$Y_Coord, box_um = 1000, D = b$D, Rmol = b$Rmol)}
x <- do.call(rbind, lapply(sort(list.dirs(file.path(G, "xenium"), full.names = FALSE, recursive = FALSE)), function(s) pick("xenium", s)))
imp <- list.dirs(file.path(G, "impress"), full.names = FALSE, recursive = FALSE); imp <- sort(setdiff(imp, "HER2_086"))
i <- do.call(rbind, lapply(imp, function(s) tryCatch(pick("impress", s), error = function(e) NULL)))
out <- rbind(x, i)
# coordinates in the units result2.R uses (Xenium: um; IMPRESS: raw centroid units)
out$X_Coord <- ifelse(out$dataset == "impress", out$X_um / 1.253, out$X_um); out$Y_Coord <- ifelse(out$dataset == "impress", out$Y_um / 1.253, out$Y_um)
write.csv(out, file.path(ROOT, "results_1_to_5/result2/result2_core_w_rois.csv"), row.names = FALSE)
message("Saved result2_core_w_rois.csv: ", sum(out$dataset == "xenium"), " Xenium, ", sum(out$dataset == "impress"), " IMPRESS sections")
