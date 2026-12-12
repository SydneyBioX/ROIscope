# Write the coordinates of every ROI analysed in the paper (one row per section
# and strategy) for Source Data. Each ROI is given by its centre, side, rotation
# (degrees, 0-90) and four corners, in the coordinate frame of its dataset:
#   BCxenium   um, Xenium cell centroids (x_centroid, y_centroid)
#   Data_ILC   um, Visium spot coordinates (ILC/ilc_data/bc_spots_um.csv)
#   IMPRESS    um, GHIST cell centroids x 1.253
#   TransNEO   level-0 pixels of the H&E slide
# ROIscope, random and tumour-rich ROIs are 1-mm squares on the candidate
# grid. S2omics ROIs are given as used: rotated squares as returned (BCxenium,
# Data_ILC) or resized to 1 mm about S2omics' centre and angle (IMPRESS,
# TransNEO).

source("paths.R")
res <- file.path(data_root, "results_1_to_5")
out <- "../data/rois"
dir.create(out, recursive = TRUE, showWarnings = FALSE)

square <- function(dataset, section, strategy, x, y, side) {
  h <- side / 2
  data.frame(dataset, section = as.character(section), strategy,
             centre_x = x, centre_y = y, side, rotation_deg = 0,
             x1 = x - h, y1 = y - h, x2 = x + h, y2 = y - h,
             x3 = x + h, y3 = y + h, x4 = x - h, y4 = y + h)
}
# rotated square from its corners (in order); rotation taken from the first edge
polygon <- function(dataset, section, strategy, px, py) {
  side <- sqrt((px[, 2] - px[, 1])^2 + (py[, 2] - py[, 1])^2)
  angle <- atan2(py[, 2] - py[, 1], px[, 2] - px[, 1]) * 180 / pi
  data.frame(dataset, section = as.character(section), strategy,
             centre_x = rowMeans(px), centre_y = rowMeans(py), side,
             rotation_deg = angle %% 90,
             x1 = px[, 1], y1 = py[, 1], x2 = px[, 2], y2 = py[, 2],
             x3 = px[, 3], y3 = py[, 3], x4 = px[, 4], y4 = py[, 4])
}
corners <- function(d, p) as.matrix(d[paste0(p, 0:3)])
amol <- c(proliferation = "Amol (proliferation)", immune = "Amol (immune)",
          migration = "Amol (migration)", cell_adhesion = "Amol (cell adhesion)",
          inflammation = "Amol (inflammation)", metabolism = "Amol (metabolism)")
strategy <- c(amol, Rmol = "Rmol", Rmorph = "Rmorph", `Rmol+Rmorph` = "Rmol + Rmorph",
              Bmol = "Bmol", Imol = "Imol", D = "D", `D+Imol` = "D + Imol",
              `D+Bmol` = "D + Bmol", Random = "Random")
s2 <- read.csv(file.path(res, "s2omics_rotated", "s2omics_rotated_rois.csv"))

# BCxenium: Rmol, S2omics and random ROIs of every section; the other single
# objectives of S2_Top (Supplementary Fig. 1)
w <- read.csv(file.path(res, "result2", "result2_core_w_rois.csv"))
w <- w[w$dataset == "xenium", ]
r <- read.csv(file.path(res, "result2", "result2_bcxenium_random_rois.csv"))
x <- s2[s2$dataset == "xenium", ]
sel <- read.csv("../data/supp1/supp1_selected_windows.csv")
sel <- sel[sel$objective != "Rmol", ]
xenium <- rbind(
  square("BCxenium", w$sample_id, "Rmol", w$X_um, w$Y_um, w$box_um),
  polygon("BCxenium", x$sample_id, "S2omics", corners(x, "x"), corners(x, "y")),
  square("BCxenium", r$sample_id, "Random", r$X_Coord, r$Y_Coord, r$box_um),
  square("BCxenium", "S2_Top", sel$objective, sel$x_um, sel$y_um, sel$size_um))

# Data_ILC
s <- new_names(read.csv(file.path(res, "result3", "result3_cohort_roi_wsi_correlations", "selected_rois.csv")))
box <- s[s$roi_shape == "box", ]
pol <- s[s$roi_shape != "box", ]
m4 <- new_names(read.csv(file.path(res, "result4", "masked_result4_rois.csv")))
imol <- m4[m4$method == "Imol", ]
ilc <- rbind(
  square("Data_ILC", box$sample_id, strategy[box$method], box$X_Coord, box$Y_Coord, box$box_um),
  polygon("Data_ILC", pol$sample_id, "S2omics", corners(pol, "x"), corners(pol, "y")),
  square("Data_ILC", imol$sample_id, "Imol", imol$X_Coord, imol$Y_Coord, imol$box_um))

# IMPRESS
c5 <- new_names(read.csv(file.path(res, "result5", "current_core_and_s2omics_roi_coordinates.csv")))
c5 <- c5[c5$method != "S2omics", ]
w <- read.csv(file.path(res, "result2", "result2_core_w_rois.csv"))
w <- w[w$dataset == "impress", ]
s7 <- new_names(read.csv(file.path(res, "supp_figures", "data", "S7_objective_rois.csv")))
s7 <- s7[s7$method != "Rmol", ]   # the same windows as Rmol above
tu <- read.csv(file.path(res, "result5", "tumour_roi", "tumour_roi_coordinates.csv"))
tu <- tu[tu$method == "Tumour", ]
i2 <- s2[s2$dataset == "impress", ]
impress <- rbind(
  square("IMPRESS", c5$sid, strategy[c5$method], c5$X_Coord_um, c5$Y_Coord_um, c5$box_um),
  square("IMPRESS", w$sample_id, "Rmol", w$X_um, w$Y_um, w$box_um),
  square("IMPRESS", s7$sid, strategy[s7$method], s7$X_Coord_um, s7$Y_Coord_um, s7$box_um),
  square("IMPRESS", tu$sid, "Tumour-rich", tu$X_Coord_um, tu$Y_Coord_um, tu$box_um),
  polygon("IMPRESS", i2$sample_id, "S2omics", corners(i2, "x"), corners(i2, "y")))

# TransNEO (level-0 pixels); S2omics resized to 1 mm about its centre, as in transneo_features.R
tn <- new_names(read.csv(file.path(data_root, "transneo", "ghist",
                                "transneo_roiscope_roi_coordinates_scc.csv")))
q <- read.csv(file.path(data_root, "transneo", "s2omics", "s2omics_transneo_rois.csv"))
k <- 1000 / q$side_um
transneo <- rbind(
  square("TransNEO", tn$sid, strategy[tn$method], tn$x_l0_px, tn$y_l0_px, tn$side_l0_px),
  polygon("TransNEO", q$sample_id, "S2omics",
          q$cx_px + k * (corners(q, "x") - q$cx_px), q$cy_px + k * (corners(q, "y") - q$cy_px)))

rois <- rbind(xenium, ilc, impress, transneo)
rois$frame <- c(BCxenium = "um, Xenium cell centroids", Data_ILC = "um, Visium spots",
                IMPRESS = "um, GHIST cell centroids x 1.253",
                TransNEO = "level-0 pixels of the H&E slide")[rois$dataset]
num <- vapply(rois, is.numeric, logical(1))
rois[num] <- lapply(rois[num], round, 1)
stopifnot(!anyNA(rois$strategy), !anyNA(rois$centre_x))
rownames(rois) <- NULL
write.csv(rois, file.path(out, "roi_coordinates.csv"), row.names = FALSE)
cat(nrow(rois), "ROIs written to", out, "\n")
