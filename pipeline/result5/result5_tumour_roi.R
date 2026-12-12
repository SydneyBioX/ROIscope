# Pathologist-like comparator for Result 5: the eligible 1-mm window with the highest
# tumour-cell fraction (Amol applied to a binary ECM1+ Malignant indicator), plus a
# density-weighted version (D + tumour fraction, Euclidean rule). For each IMPRESS
# section this script also computes the 24 marker features for those ROIs and saves
# a downsampled cell table for the all-sections supplementary map.
suppressPackageStartupMessages({ library(SeuratObject); library(Matrix) })

source("paths.R")
ROOT <- data_root
OUT <- file.path(ROOT, "results_1_to_5", "result5", "tumour_roi")
RAW <- file.path(ROOT, "impress", "impress_analysis", "impress_data", "impress_raw")
IMPRESS <- file.path(ROOT, "impress", "impress_lasso_analysis")
GRID_ROOT <- file.path(ROOT, "github", "local_data", "roiscope_grid_runs", "impress")
source("core/roiscope_objectives.R")
source("core/roiscope_grid.R")
dir.create(OUT, recursive = TRUE, showWarnings = FALSE)

SCALE <- 1.253; HALF <- 500; MIN_CELLS <- 30L; N_PLOT <- 15000L
TUMOUR <- "ECM1+ Malignant"
thresholds <- readRDS(file.path(ROOT, "results_1_to_5", "result5", "source_current_core",
  "impress_global_marker_thresholds.rds"))
MARKERS <- list(CD8 = c("CD8A", "CD8B"), CD163 = "CD163", PDL1 = "CD274", MKI67 = "MKI67")
DENOM <- c("CD8A", "CD8B", "CD163", "CD274", "MKI67")
COMPARTMENTS <- c("Malignant", "Stromal", "Immune")
map_compartment <- function(x) ifelse(x == "ECM1+ Malignant", "Malignant",
  ifelse(x %in% c("ACTA2+ Myoepi", "Firoblast", "Fibroblast", "VWF+ Endothelial"), "Stromal",
    ifelse(x %in% c("B Cells", "CD4 T", "IRF7+ DC", "Macrophage", "Plasma"), "Immune", NA_character_)))
marker_features <- function(pos, denom, compartment, inside) {   # identical to result5_lasso_models.R
  out <- list(); ct <- compartment[inside]
  for (marker in names(MARKERS)) {
    p <- pos[[marker]][inside]; immune_positive <- (pos[[marker]] | denom)[inside]
    n_all <- sum(p, na.rm = TRUE)
    for (comp in COMPARTMENTS) {
      use <- ct == comp & !is.na(ct); n <- sum(use); np <- sum(p[use]); ni <- sum(immune_positive[use])
      out[[paste0(marker, "_areaRatio_", comp)]] <- if (n > 0) np / n else NA_real_
      out[[paste0(marker, "_purity_", comp)]] <- if (ni > 0) np / ni else NA_real_
      out[[paste0(marker, "_prop_", comp)]] <- if (n_all > 0) np / n_all else 0
    }
  }
  out
}
# Tumour fraction of every grid window, by direct counting in the same box as the grid.
window_tumour_fraction <- function(grid, x, y, is_tumour) {
  tf <- rep(NA_real_, nrow(grid)); nn <- rep(NA_integer_, nrow(grid))
  use <- which(as.logical(grid$eligible) & is.finite(grid$D) & grid$D >= MIN_CELLS)
  o <- order(x); xs <- x[o]; ys <- y[o]; ts <- is_tumour[o]
  for (k in use) {
    lo <- findInterval(grid$X_Coord[k] - HALF, xs, left.open = TRUE) + 1L
    hi <- findInterval(grid$X_Coord[k] + HALF, xs)
    if (hi < lo) next
    idx <- lo:hi; inb <- abs(ys[idx] - grid$Y_Coord[k]) <= HALF
    nn[k] <- sum(inb); tf[k] <- if (nn[k] > 0) mean(ts[idx][inb]) else NA_real_
  }
  list(T = tf, n = nn)
}

clinical <- read.csv(file.path(IMPRESS, "cohort_meta.csv"), check.names = FALSE)
clinical$sid <- sprintf("HER2_%03d", as.integer(clinical[["Unique ID"]]))
truth <- setNames(clinical$pCR, clinical$sid)
rds <- list.files(file.path(RAW, "seurat_objects"), "_Seurat[.]rds$", full.names = TRUE)
sid_rds <- sub("^.*(HER2_[0-9]+)_Seurat[.]rds$", "\\1", basename(rds))
keep <- sid_rds != "HER2_086"; rds <- rds[keep]; sid_rds <- sid_rds[keep]

one_sample <- function(i) {
  sid <- sid_rds[i]; cache <- file.path(OUT, "per_sample", paste0(sid, ".rds"))
  if (file.exists(cache)) return(readRDS(cache))
  o <- readRDS(rds[i]); md <- o@meta.data
  x <- md$x_centroid * SCALE; y <- md$y_centroid * SCALE
  grid <- read.csv(gzfile(file.path(GRID_ROOT, sid, "grid_scores.csv.gz")), check.names = FALSE)
  tf <- window_tumour_fraction(grid, x, y, md$cell_type == TUMOUR)
  grid$T <- tf$T
  d_check <- cor(tf$n, grid$D, use = "complete.obs")
  sel <- list(Tumour = roiscope_select_from_grid(grid, "T", method = "euclidean"),
              `D+Tumour` = roiscope_select_from_grid(grid, c("D", "T"), method = "euclidean"))
  counts <- GetAssayData(o, assay = "RNA", layer = "counts")
  counts <- counts[rownames(counts) != "cell-id", , drop = FALSE]
  lib <- Matrix::colSums(counts)
  expr <- matrix(0, ncol(counts), length(DENOM), dimnames = list(colnames(counts), DENOM))
  have <- intersect(DENOM, rownames(counts))
  expr[, have] <- t(log1p(sweep(as.matrix(counts[have, , drop = FALSE]), 2, lib / 1e4, "/")))
  pos <- lapply(MARKERS, function(gs) Reduce(`|`, lapply(gs, function(g) expr[, g] >= thresholds[[g]])))
  denom <- Reduce(`|`, lapply(DENOM, function(g) expr[, g] >= thresholds[[g]]))
  comp <- map_compartment(md$cell_type)
  feats <- rois <- list()
  for (m in names(sel)) {
    s <- sel[[m]]; inside <- abs(x - s$X_Coord) <= HALF & abs(y - s$Y_Coord) <= HALF
    feats[[m]] <- data.frame(sid = sid, method = m, truth = truth[[sid]], n_cells = sum(inside),
      tumour_fraction = mean(md$cell_type[inside] == TUMOUR),
      as.data.frame(marker_features(pos, denom, comp, inside), check.names = FALSE), check.names = FALSE)
    rois[[m]] <- data.frame(sid = sid, method = m, X_Coord_um = s$X_Coord, Y_Coord_um = s$Y_Coord,
      box_um = 1000, tumour_fraction = s$T, n_cells_grid = s$D)
  }
  set.seed(1); pick <- if (nrow(md) > N_PLOT) sample.int(nrow(md), N_PLOT) else seq_len(nrow(md))
  res <- list(features = do.call(rbind, feats), rois = do.call(rbind, rois),
    cells = data.frame(sid = sid, x = x[pick], y = y[pick], cell_type = md$cell_type[pick]),
    section_tumour_fraction = mean(md$cell_type == TUMOUR), d_check = d_check)
  dir.create(dirname(cache), showWarnings = FALSE); saveRDS(res, cache)
  message(sid, " done (window count vs grid D r = ", round(d_check, 4), ")")
  res
}
res <- parallel::mclapply(seq_along(rds), one_sample, mc.cores = 4L)
bad <- vapply(res, inherits, logical(1), "try-error"); if (any(bad)) stop("failed: ", paste(sid_rds[bad], collapse = ", "))
write.csv(do.call(rbind, lapply(res, `[[`, "features")), file.path(OUT, "tumour_roi_24_feature_model_input.csv"), row.names = FALSE)
write.csv(do.call(rbind, lapply(res, `[[`, "rois")), file.path(OUT, "tumour_roi_coordinates.csv"), row.names = FALSE)
saveRDS(do.call(rbind, lapply(res, `[[`, "cells")), file.path(OUT, "impress_cells_downsampled.rds"))
write.csv(data.frame(sid = sid_rds, section_tumour_fraction = vapply(res, `[[`, numeric(1), "section_tumour_fraction"),
  d_check = vapply(res, `[[`, numeric(1), "d_check")), file.path(OUT, "tumour_roi_qc.csv"), row.names = FALSE)
message("done")
