# Fig. 5e and Supplementary Fig. 12: cell-type composition of the proliferation ROI and the whole section, by response, IMPRESS and TransNEO.
# Output: cv5fold_100/niche_celltypes.csv (one row per patient x level x cell type: n cells, n MKI67+ cells)
suppressPackageStartupMessages({ library(Matrix); library(Seurat) })
source("paths.R")
ROOT <- data_root; OUT <- file.path(ROOT, "results_1_to_5/result5/cv5fold_100/niche_celltypes.csv")
rows <- list()
tab <- function(cohort, sid, truth, level, ct, ki, inside) {
  t <- table(ct[inside]); k <- tapply(ki[inside], ct[inside], sum)
  data.frame(cohort = cohort, sid = sid, truth = truth, level = level, cell_type = names(t), n = as.integer(t), n_ki67 = as.integer(k[names(t)]))
}
# IMPRESS
RAW <- file.path(ROOT, "impress/impress_analysis/impress_data/impress_raw")
thr <- readRDS(file.path(ROOT, "results_1_to_5/result5/source_current_core/impress_global_marker_thresholds.rds"))
rois <- read.csv(file.path(ROOT, "results_1_to_5/result5/source_current_core/current_core_roi_coordinates.csv"))
clin <- read.csv(file.path(ROOT, "impress/impress_lasso_analysis/cohort_meta.csv"), check.names = FALSE)
resp <- setNames(clin$pCR, sprintf("HER2_%03d", as.integer(clin[["Unique ID"]])))
for (f in list.files(file.path(RAW, "seurat_objects"), "_Seurat[.]rds$", full.names = TRUE)) {
  sid <- sub("^.*(HER2_[0-9]+)_Seurat[.]rds$", "\\1", basename(f)); if (sid == "HER2_086") next
  r <- rois[rois$sid == sid & rois$method == "proliferation", ]; if (!nrow(r)) next
  o <- readRDS(f); md <- o@meta.data; cnt <- GetAssayData(o, assay = "RNA", layer = "counts")
  cnt <- cnt[rownames(cnt) != "cell-id", , drop = FALSE]; ls <- Matrix::colSums(cnt)
  ki <- if ("MKI67" %in% rownames(cnt)) log1p(cnt["MKI67", ] / ls * 1e4) >= thr[["MKI67"]] else rep(FALSE, ncol(cnt))
  x <- md$x_centroid * 1.253; y <- md$y_centroid * 1.253
  inside <- abs(x - r$X_Coord_um) <= r$box_um / 2 & abs(y - r$Y_Coord_um) <= r$box_um / 2
  rows[[paste(sid, 1)]] <- tab("IMPRESS", sid, resp[[sid]], "Niche", md$cell_type, ki, inside)
  rows[[paste(sid, 2)]] <- tab("IMPRESS", sid, resp[[sid]], "Whole section", md$cell_type, ki, rep(TRUE, nrow(md)))
  rm(o, cnt); gc(verbose = FALSE)
}
# TransNEO
GH <- file.path(ROOT, "transneo/ghist"); thr <- readRDS(file.path(GH, "transneo_marker_thresholds_scc.rds"))
rois <- read.csv(file.path(GH, "transneo_roiscope_roi_coordinates_scc.csv"))
tn <- new_names(read.csv(file.path(GH, "transneo_24_feature_model_input_scc.csv"))); tn <- tn[!is.na(tn$truth) & tn$method == "whole_section", ]
for (sid in as.character(tn$sid)) {
  r <- rois[as.character(rois$sid) == sid & rois$method == "proliferation", ]
  md <- read.csv(gzfile(file.path(GH, "cells", sid, "cells.csv.gz")))
  scc <- read.csv(gzfile(file.path(GH, "scclassify", paste0(sid, ".csv.gz"))))
  dir <- file.path(GH, "cells", sid); genes <- readLines(file.path(dir, "genes.txt")); n <- nrow(md)
  p <- readBin(file.path(dir, "expr_p.bin"), "double", n = n + 1); nnz <- p[length(p)]
  i <- readBin(file.path(dir, "expr_i.bin"), "integer", n = nnz, size = 2, signed = FALSE); xx <- readBin(file.path(dir, "expr_x.bin"), "double", n = nnz, size = 4)
  m <- sparseMatrix(i = i, p = as.integer(p), x = xx, index1 = FALSE, dims = c(length(genes), n), dimnames = list(genes, NULL))
  e <- m["MKI67", ]; ki <- e >= thr[["MKI67"]] & e > 0
  inside <- abs(md$x_um - r$X_Coord_um) <= 500 & abs(md$y_um - r$Y_Coord_um) <= 500
  rows[[paste(sid, 1)]] <- tab("TransNEO", sid, tn$truth[tn$sid == sid], "Niche", scc$ct_fine, ki, inside)
  rows[[paste(sid, 2)]] <- tab("TransNEO", sid, tn$truth[tn$sid == sid], "Whole section", scc$ct_fine, ki, rep(TRUE, n))
}
out <- do.call(rbind, rows); rownames(out) <- NULL; write.csv(out, OUT, row.names = FALSE); cat(nrow(out), "rows\n")
