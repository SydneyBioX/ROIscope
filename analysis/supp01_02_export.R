# Write the figure-ready data for Supplementary Figs 1 and 2: the ROIscope
# objectives across one BCxenium section (S2_Top).
#   1a  H&E with the 1-mm window selected by each single objective
#   1b  score of every 1-mm window for each objective, interpolated across the tissue
#   2   pairwise window scores
# Inputs: the saved grid run of S2_Top (candidate windows fully inside the tissue
# mask), the score of every window with >= 30 cells (supp_S1_full_grid.R) and the
# registered H&E overview (supp_S1_s2top_he.py, 5 um per pixel).

source("paths.R")
root <- data_root
source("../pipeline/core/roiscope_objectives.R")
source("../pipeline/core/roiscope_grid.R")
source("../pipeline/core/roiscope_masks.R")
run <- file.path(root, "github/local_data/roiscope_grid_runs/xenium/S2_Top")
supp <- file.path(root, "results_1_to_5/supp_figures/data")
out <- "../data/supp1"
dir.create(out, recursive = TRUE, showWarnings = FALSE)
save <- function(d, name, dir = out) write.csv(d, file.path(dir, name), row.names = FALSE)

objectives <- c("D", "Rmol", "Bmol", "Imol")

# 1a: H&E and the window chosen by each objective alone
file.copy(file.path(supp, "S1_s2top_he", "overview.png"), file.path(out, "supp1a_he.png"),
          overwrite = TRUE)
save(data.frame(axis = c("x", "y"), min_um = 0, max_um = c(10300, 8000)), "supp1a_he_extent.csv")
grid <- new_names(read.csv(gzfile(file.path(run, "grid_scores.csv.gz"))))
grid$eligible <- as.logical(grid$eligible)
sel <- do.call(rbind, lapply(objectives, function(k) {
  b <- roiscope_select_from_grid(grid, k, method = "euclidean")
  data.frame(objective = k, x_um = b$X_Coord, y_um = b$Y_Coord, size_um = 1000)
}))
saved <- new_names(read.csv(file.path(run, "best_single_objectives.csv")))
saved <- saved[match(objectives, saved$objective), ]
stopifnot(all(abs(saved$X_Coord - sel$x_um) < 1e-6), all(abs(saved$Y_Coord - sel$y_um) < 1e-6))
save(sel, "supp1_selected_windows.csv")

# 1b: window scores (min-max scaled) on their 100-um lattice, bilinearly
# interpolated to each 20-um tissue pixel. The tissue mask is closed by 200 um,
# holes filled and specks under 120 um removed, so gaps between cells do not show.
full <- new_names(read.csv(gzfile(file.path(supp, "S1_s2top_full_grid.csv.gz"))))
full <- full[as.logical(full$eligible), ]
mask <- readRDS(file.path(run, "tissue_mask.rds"))
r <- round(200 / mask$resolution_um)
shown <- roiscope_binary_filter(roiscope_binary_filter(mask$tissue, r, "dilate"), r, "erode")
shown <- roiscope_fill_holes(shown)
shown <- roiscope_binary_filter(roiscope_binary_filter(shown, 3, "erode"), 3, "dilate")
tis <- which(shown, arr.ind = TRUE)
px <- data.frame(x_um = mask$x0_um + (tis[, 1] - 0.5) * mask$resolution_um,
                 y_um = mask$y0_um + (tis[, 2] - 0.5) * mask$resolution_um)

cx <- sort(unique(full$X_Coord)); cy <- sort(unique(full$Y_Coord))
# windows with < 30 cells have no score; fill them from their neighbours
fill_na <- function(m) {
  while (anyNA(m)) {
    nb <- array(NA_real_, c(dim(m), 4))
    nb[-1, , 1] <- m[-nrow(m), ]; nb[-nrow(m), , 2] <- m[-1, ]
    nb[, -1, 3] <- m[, -ncol(m)]; nb[, -ncol(m), 4] <- m[, -1]
    nb_mean <- apply(nb, 1:2, function(v) if (all(is.na(v))) NA_real_ else mean(v, na.rm = TRUE))
    m[is.na(m)] <- nb_mean[is.na(m)]
  }
  m
}
bilinear <- function(m, x, y) {
  fx <- pmin(pmax((x - cx[1]) / 100 + 1, 1), length(cx))
  fy <- pmin(pmax((y - cy[1]) / 100 + 1, 1), length(cy))
  i <- pmin(floor(fx), length(cx) - 1); j <- pmin(floor(fy), length(cy) - 1)
  u <- fx - i; v <- fy - j
  (1 - u) * (1 - v) * m[cbind(i, j)] + u * (1 - v) * m[cbind(i + 1, j)] +
    (1 - u) * v * m[cbind(i, j + 1)] + u * v * m[cbind(i + 1, j + 1)]
}
maps <- do.call(rbind, lapply(objectives, function(k) {
  m <- matrix(NA_real_, length(cx), length(cy))
  m[cbind(match(full$X_Coord, cx), match(full$Y_Coord, cy))] <- norm01(full[[k]])
  data.frame(objective = k, px, score = round(bilinear(fill_na(m), px$x_um, px$y_um), 4))
}))
write.csv(maps, gzfile(file.path(out, "supp1b_score_maps.csv.gz")), row.names = FALSE)

# 2: scores of every candidate window the selector considers (>= 30 cells)
out2 <- "../data/supp2"
dir.create(out2, recursive = TRUE, showWarnings = FALSE)
g <- grid[grid$eligible, objectives]
g <- g[complete.cases(g), ]
save(data.frame(window = seq_len(nrow(g)), lapply(g, norm01)), "supp2_window_scores.csv", out2)

cat("Supplementary Figs 1-2 data written:", nrow(px), "tissue pixels,", nrow(g), "windows\n")
