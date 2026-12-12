# 24 marker features per ROI for the HER2+ TransNEO slides, built as for IMPRESS
# (results_1_to_5/result5/result5_build_inputs.R), from GHIST+-predicted expression.
# Differences forced by the GHIST+ output (pan-cancer model, coarse cell types, scaled expression):
#  - expression is GHIST+ scaled expression (already log-scale), not log1p CP10k of counts;
#  - compartments: Malignant = "Malignant"; Stromal = "Stromal"; Immune = T, B, Macrophage,
#    "Myeloid (excluding macrophage)", Plasma; Epithelial and Unassigned belong to none (as in IMPRESS,
#    cells outside the three compartments still count towards the ROI cell total).
# Thresholds are prespecified without labels, as in IMPRESS: the 75th percentile pooled across immune cells
# of all slides (CD8A, CD8B, CD163, CD274) and across malignant cells (MKI67). GHIST+ TransNEO expression is sparse
# (most cells are exactly 0), so several 75th percentiles are 0; a cell is therefore positive when its expression is
# at or above the threshold AND above 0 (for a zero threshold: any predicted expression, i.e. under 25% of cells).
# S2omics ROIs (transneo/s2omics/s2omics_transneo_rois.csv, 960 um as returned) are resized to 1 x 1 mm about
# the same centre and angle, as for IMPRESS.
# Output: transneo/ghist/transneo_24_feature_model_input.csv, transneo_marker_thresholds.rds
suppressPackageStartupMessages(library(Matrix))
source("paths.R")
ROOT <- data_root
LABELS <- Sys.getenv("TRANSNEO_LABELS", "ghist")   # "ghist" = GHIST+ 9 classes; "scc" = scClassify 17 types
SFX <- if (LABELS == "scc") "_scc" else ""
GH <- file.path(ROOT, "transneo", "ghist"); CELLS <- file.path(GH, "cells")
MIN_CELLS <- 30L
MARKERS <- list(CD8 = c("CD8A", "CD8B"), CD163 = "CD163", PDL1 = "CD274", MKI67 = "MKI67")
DENOM_GENES <- c("CD8A", "CD8B", "CD163", "CD274", "MKI67")
COMPARTMENTS <- c("Malignant", "Stromal", "Immune")
map_compartment <- if (LABELS == "scc") {
  # IMPRESS grouping (result5_build_inputs.R), extended to the reference types IMPRESS did not have:
  # Malignant = all three malignant types; Stromal = myoepithelial, fibroblast, endothelial;
  # Immune = B, CD4 T, CD8 T, macrophages, DCs, mast, plasma. unassigned = none.
  function(ct) ifelse(ct %in% c("ECM1+ Malignant", "CRABP2+ Malignant", "SCGB2A2+ Malignant"), "Malignant",
    ifelse(ct %in% c("ACTA2+ Myoepi", "KRT15+ Myoepi", "Firoblast", "VWF+ Endothelial", "STAB2+ Endothelial"), "Stromal",
      ifelse(ct %in% c("B Cells", "CD4 T", "CD8 T", "IRF7+ DC", "LAMP3+ DC", "Mast cells", "Macrophage",
        "CD163+ Macrophage", "Plasma"), "Immune", NA_character_)))
} else function(ct) ifelse(ct == "Malignant", "Malignant", ifelse(ct == "Stromal", "Stromal",
  ifelse(ct %in% c("T", "B", "Macrophage", "Myeloid (excluding macrophage)", "Plasma"), "Immune", NA_character_)))
read_cells <- function(sid) {
  md <- read.csv(gzfile(file.path(CELLS, sid, "cells.csv.gz")))
  if (LABELS == "scc") { scc <- read.csv(gzfile(file.path(GH, "scclassify", paste0(sid, ".csv.gz"))))
    stopifnot(identical(scc$cell_id, md$cell_id)); md$cell_type <- scc$ct_fine }
  md
}
marker_features <- function(marker_positive, denominator_positive, compartment, inside) {   # as IMPRESS
  result <- list(); comp_roi <- compartment[inside]
  for (marker in names(MARKERS)) {
    positive <- marker_positive[[marker]][inside]
    total_positive <- sum(positive, na.rm = TRUE)
    for (cn in COMPARTMENTS) {
      use <- comp_roi == cn & !is.na(comp_roi); n_cells <- sum(use); n_pos <- sum(positive[use], na.rm = TRUE)
      result[[sprintf("%s_areaRatio_%s", marker, cn)]] <- if (n_cells > 0) n_pos / n_cells else NA_real_
      result[[sprintf("%s_prop_%s", marker, cn)]] <- if (total_positive > 0) n_pos / total_positive else 0
    }
  }
  result
}
read_markers <- function(dir, n_cells) {          # DENOM_GENES x cells from the 397-gene CSC files
  genes <- readLines(file.path(dir, "genes.txt"))
  p <- readBin(file.path(dir, "expr_p.bin"), "double", n = n_cells + 1); nnz <- p[length(p)]
  i <- readBin(file.path(dir, "expr_i.bin"), "integer", n = nnz, size = 2, signed = FALSE)
  x <- readBin(file.path(dir, "expr_x.bin"), "double", n = nnz, size = 4)
  m <- sparseMatrix(i = i, p = as.integer(p), x = x, index1 = FALSE, dims = c(length(genes), n_cells),
    dimnames = list(genes, NULL))
  t(as.matrix(m[DENOM_GENES, , drop = FALSE]))
}
clin <- read.csv(file.path(ROOT, "transneo", "clinical", "her2pos_slides_with_pcr.csv"))
response <- setNames(as.integer(clin$pCR == "pCR"), as.character(clin$Slide.ID))
cohort <- setNames(clin$cohort, as.character(clin$Slide.ID))
rois <- new_names(read.csv(file.path(GH, paste0("transneo_roiscope_roi_coordinates", SFX, ".csv"))))
s2 <- read.csv(file.path(ROOT, "transneo", "s2omics", "s2omics_transneo_rois.csv"))
ids <- sort(intersect(unique(as.character(rois$sid)), names(response)))

# pass 1: label-free global thresholds
thr_file <- file.path(GH, paste0("transneo_marker_thresholds", SFX, ".rds"))
if (!file.exists(thr_file)) {
  imm <- list(); mal <- list()
  for (sid in ids) {
    md <- read_cells(sid)
    e <- read_markers(file.path(CELLS, sid), nrow(md)); comp <- map_compartment(md$cell_type)
    imm[[sid]] <- e[comp %in% "Immune", c("CD8A", "CD8B", "CD163", "CD274"), drop = FALSE]
    mal[[sid]] <- e[comp %in% "Malignant", "MKI67"]
  }
  imm <- do.call(rbind, imm)
  thr <- c(apply(imm, 2, quantile, probs = .75, names = FALSE), MKI67 = quantile(unlist(mal), .75, names = FALSE))
  saveRDS(thr, thr_file); rm(imm, mal)
}
thr <- readRDS(thr_file); print(round(thr, 3))

in_poly <- function(px, py, vx, vy) {             # convex polygon, vertices in order
  s <- NULL
  for (k in seq_along(vx)) {
    k2 <- k %% length(vx) + 1
    cr <- (vx[k2] - vx[k]) * (py - vy[k]) - (vy[k2] - vy[k]) * (px - vx[k])
    s <- if (is.null(s)) sign(cr) else s
    s[sign(cr) != s & sign(cr) != 0] <- NA
  }
  !is.na(s)
}
rows <- list()
for (sid in ids) {
  md <- read_cells(sid)
  e <- read_markers(file.path(CELLS, sid), nrow(md))
  is_pos <- function(x) e[, x] >= thr[[x]] & e[, x] > 0
  marker_positive <- lapply(MARKERS, function(g) Reduce(`|`, lapply(g, is_pos)))
  denominator_positive <- Reduce(`|`, lapply(DENOM_GENES, is_pos))
  comp <- map_compartment(md$cell_type)
  add <- function(method, inside) {
    if (sum(inside) < MIN_CELLS) return(invisible())
    f <- marker_features(marker_positive, denominator_positive, comp, inside)
    rows[[paste(sid, method)]] <<- data.frame(sid = sid, cohort = cohort[[sid]], method = method,
      truth = response[[sid]], n_cells = sum(inside), as.data.frame(f, check.names = FALSE), check.names = FALSE)
  }
  r <- rois[rois$sid == sid, ]
  for (j in seq_len(nrow(r)))
    add(r$method[j], abs(md$x_um - r$X_Coord_um[j]) <= r$box_um[j] / 2 & abs(md$y_um - r$Y_Coord_um[j]) <= r$box_um[j] / 2)
  q <- s2[as.character(s2$sample_id) == sid, ]
  if (nrow(q)) {
    k <- 1000 / q$side_um
    vx <- q$cx_px + k * (unlist(q[, c("x0", "x1", "x2", "x3")]) - q$cx_px)
    vy <- q$cy_px + k * (unlist(q[, c("y0", "y1", "y2", "y3")]) - q$cy_px)
    add("S2omics", in_poly(md$x_l0, md$y_l0, vx, vy))
  }
  add("whole_section", rep(TRUE, nrow(md)))
  message(sid, " done")
}
out <- do.call(rbind, rows); rownames(out) <- NULL
write.csv(out, file.path(GH, paste0("transneo_24_feature_model_input", SFX, ".csv")), row.names = FALSE)
cat(nrow(out), "rows,", length(unique(out$sid)), "slides\n"); print(table(out$method))
