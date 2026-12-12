# Write the figure-ready data for Supplementary Fig. 12: immune composition of
# the proliferation ROI in TransNEO and IMPRESS.
#   a    two TransNEO sections (pCR 636848, non-pCR 633298): cells of the tissue
#        fragment that holds the proliferation ROI, and the ROI
#   b-h  cell-type composition of the whole section and the proliferation ROI per
#        patient (result5_niche_composition.R, cv5fold_100/niche_celltypes.csv)
# Cell types are pooled into the eight groups of the figure.

source("paths.R")
root <- data_root
tn <- file.path(root, "transneo", "ghist")
out <- "../data/supp12"
dir.create(out, recursive = TRUE, showWarnings = FALSE)
save <- function(d, name) write.csv(d, file.path(out, name), row.names = FALSE)

groups <- c("Malignant", "CD4 T", "CD8 T", "Macrophage", "B / plasma", "Other immune", "Stromal", "Other")
group_of <- function(ct) {
  g <- rep("Other", length(ct))
  g[ct %in% c("Firoblast", "Fibroblast", "VWF+ Endothelial", "STAB2+ Endothelial",
              "ACTA2+ Myoepi", "KRT15+ Myoepi")] <- "Stromal"
  g[ct %in% c("IRF7+ DC", "LAMP3+ DC", "Mast cells")] <- "Other immune"
  g[grepl("Macrophage", ct)] <- "Macrophage"
  g[ct %in% c("B Cells", "Plasma")] <- "B / plasma"
  g[ct == "CD8 T"] <- "CD8 T"
  g[ct == "CD4 T"] <- "CD4 T"
  g[grepl("Malignant", ct)] <- "Malignant"
  g
}

# b-h: share of each group per patient and level (absent groups count as 0)
ct <- read.csv(file.path(root, "results_1_to_5", "result5", "cv5fold_100", "niche_celltypes.csv"))
ct$group <- group_of(ct$cell_type)
g <- aggregate(n ~ cohort + sid + truth + level + group, ct, sum)
full <- merge(unique(g[c("cohort", "sid", "truth", "level")]), data.frame(group = groups))
g <- merge(full, g, all.x = TRUE)
g$n[is.na(g$n)] <- 0
g$share <- g$n / ave(g$n, g$cohort, g$sid, g$level, FUN = sum)
g <- g[order(g$cohort, g$sid, g$level, match(g$group, groups)), ]
stopifnot(length(unique(g$sid[g$cohort == "TransNEO"])) == 72,
          length(unique(g$sid[g$cohort == "IMPRESS"])) == 61)
save(data.frame(cohort = g$cohort, patient = g$sid, response = ifelse(g$truth == 1, "pCR", "non-pCR"),
                level = ifelse(g$level == "Niche", "Proliferation ROI", "Whole section"),
                group = g$group, cells = g$n, share = g$share), "supp12bh_composition.csv")

# a: the tissue fragment holding the ROI = 100-um bins connected to the ROI centre
fragment <- function(x, y, cx, cy, bin = 100) {
  bx <- floor(x / bin); by <- floor(y / bin)
  occupied <- unique(paste(bx, by))
  start <- paste(floor(cx / bin), floor(cy / bin))
  if (!start %in% occupied) {
    d <- (bx - cx / bin)^2 + (by - cy / bin)^2
    start <- paste(bx[which.min(d)], by[which.min(d)])
  }
  seen <- start; frontier <- start
  while (length(frontier)) {
    xy <- matrix(as.integer(unlist(strsplit(frontier, " "))), ncol = 2, byrow = TRUE)
    nb <- unique(c(outer(seq_len(nrow(xy)), 1:9, function(i, k)
      paste(xy[i, 1] + (k - 1) %% 3 - 1, xy[i, 2] + (k - 1) %/% 3 - 1))))
    frontier <- setdiff(intersect(nb, occupied), seen)
    seen <- c(seen, frontier)
  }
  paste(bx, by) %in% seen
}
rois <- read.csv(file.path(tn, "transneo_roiscope_roi_coordinates_scc.csv"))
examples <- c(`636848` = "pCR", `633298` = "non-pCR")
cells <- do.call(rbind, lapply(names(examples), function(s) {
  xy <- read.csv(gzfile(file.path(tn, "cells", s, "cells.csv.gz")))
  labels <- read.csv(gzfile(file.path(tn, "scclassify", paste0(s, ".csv.gz"))))
  stopifnot(identical(labels$cell_id, xy$cell_id))
  r <- rois[as.character(rois$sid) == s & rois$method == "proliferation", ]
  keep <- fragment(xy$x_um, xy$y_um, r$X_Coord_um, r$Y_Coord_um)
  data.frame(section = s, response = examples[[s]], x_um = xy$x_um[keep], y_um = xy$y_um[keep],
             group = group_of(labels$ct_fine)[keep])
}))
save(cells, "supp12a_cells.csv")
r <- rois[as.character(rois$sid) %in% names(examples) & rois$method == "proliferation", ]
save(data.frame(section = r$sid, x_um = r$X_Coord_um, y_um = r$Y_Coord_um, size_um = r$box_um),
     "supp12a_rois.csv")
cat("Supplementary Fig. 12 data written to", out, "\n")
