# S2omics ROIs as returned by S2omics (rotated squares; first ROI when several were returned), for BCxenium and IMPRESS.
# Built by build_s2omics_rotated_rois.py: BCxenium as returned (984 um a side); IMPRESS with S2omics' centre and angle,
# resized to 1 x 1 mm. Coordinates are um in the cell frame (BCxenium x_centroid/y_centroid; IMPRESS x_centroid * 1.253).
#   s2_roi(dataset, sid)           one row: cx_um, cy_um, side_um, tilt_deg, x0..x3, y0..y3 (NULL if none)
#   in_s2_roi(x, y, dataset, sid)  logical: points inside the ROI polygon
#   s2_roi_path(dataset, sid)      closed polygon (x, y) for plotting
S2_ROTATED <- read.csv(file.path(data_root, "results_1_to_5/s2omics_rotated/s2omics_rotated_rois.csv"))
s2_roi <- function(dataset, sid) {r <- S2_ROTATED[S2_ROTATED$dataset == dataset & S2_ROTATED$sample_id == sid, ]; if (nrow(r) == 1) r else NULL}
point_in_polygon <- function(x, y, px, py) {
  inside <- rep(FALSE, length(x)); j <- length(px)
  for (i in seq_along(px)) {
    crosses <- ((py[i] > y) != (py[j] > y)) & (x < (px[j] - px[i]) * (y - py[i]) / (py[j] - py[i]) + px[i])
    inside <- xor(inside, crosses); j <- i
  }
  inside
}
in_s2_roi <- function(x, y, dataset, sid) {
  r <- s2_roi(dataset, sid); if (is.null(r)) return(rep(FALSE, length(x)))
  point_in_polygon(x, y, unlist(r[paste0("x", 0:3)]), unlist(r[paste0("y", 0:3)]))
}
s2_roi_path <- function(dataset, sid) {
  r <- s2_roi(dataset, sid); if (is.null(r)) return(NULL)
  data.frame(x = unlist(r[paste0("x", c(0:3, 0))]), y = unlist(r[paste0("y", c(0:3, 0))]))
}
