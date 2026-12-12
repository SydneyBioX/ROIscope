#!/usr/bin/env Rscript

# Rebuild the Result 4 ROI-dependent inputs from the current github/core
# tissue-mask pipeline. Earlier ROI coordinates and pseudobulk matrices
# are not reused.

suppressPackageStartupMessages({
  library(rhdf5)
  library(Matrix)
})

source("paths.R")
root <- data_root
out <- file.path(root, "results_1_to_5", "result4")
github <- file.path(root, "github")
ilc <- file.path(root, "ILC")
sb <- file.path(ilc, "ilc_data")
grid_root <- file.path(github, "local_data", "roiscope_grid_runs", "ilc")

source("core/roiscope_objectives.R")
source("core/roiscope_grid.R")

sample_dirs <- list.dirs(grid_root, recursive = FALSE, full.names = TRUE)
grid_files <- file.path(sample_dirs, "grid_scores.csv.gz")
sample_dirs <- sample_dirs[file.exists(grid_files)]
grid_files <- grid_files[file.exists(grid_files)]

selection <- list(Imol = "Imol", Rmol = "Rmol", Rmorph = "Rmorph",
  `Rmol+Rmorph` = c("Rmol", "Rmorph"))
roi_rows <- list()
for (i in seq_along(grid_files)) {
  sid <- basename(sample_dirs[i])
  grid <- new_names(read.csv(gzfile(grid_files[i]), check.names = FALSE))
  if (!all(grid$tissue_coverage[grid$eligible] >= 1 - 1e-12))
    stop(sid, ": eligible grid contains a window below 100% tissue coverage")
  for (method in names(selection)) {
    best <- tryCatch(roiscope_select_from_grid(grid, selection[[method]],
      method = "euclidean"), error = function(e) NULL)
    if (is.null(best)) next
    roi_rows[[length(roi_rows) + 1L]] <- data.frame(
      sample_id = sid, method = method,
      X_Coord = best$X_Coord, Y_Coord = best$Y_Coord,
      box_um = best$box_um, tissue_coverage = best$tissue_coverage,
      D = best$D, mask_source = best$mask_source,
      selection_rule = best$selection_rule,
      grid_file = normalizePath(grid_files[i]), stringsAsFactors = FALSE)
  }
  # Seeded Random control drawn uniformly from the same eligible candidate
  # grid as ROIscope. Consequently it has the identical 1-mm geometry,
  # registered 100% tissue coverage and minimum spatial-unit requirement.
  eligible <- which(grid$eligible & is.finite(grid$D) &
    grid$tissue_coverage >= 1 - 1e-12)
  if (!length(eligible)) {
    message(sid, ": no eligible candidate for Random ROI; sample skipped")
    next
  }
  sid_number <- suppressWarnings(as.integer(sub("^ST", "", sid)))
  if (!is.finite(sid_number)) sid_number <- i
  set.seed(20261013L + sid_number)
  # sample(x, 1) treats a length-one numeric x as 1:x; index explicitly so a
  # sample with exactly one eligible window (ST50) cannot leave eligibility.
  random <- grid[eligible[sample.int(length(eligible), 1L)], , drop = FALSE]
  roi_rows[[length(roi_rows) + 1L]] <- data.frame(
    sample_id = sid, method = "Random",
    X_Coord = random$X_Coord, Y_Coord = random$Y_Coord,
    box_um = random$box_um, tissue_coverage = random$tissue_coverage,
    D = random$D, mask_source = random$mask_source,
    selection_rule = "seeded_uniform_eligible_candidate",
    grid_file = normalizePath(grid_files[i]), stringsAsFactors = FALSE)
}
masked_rois <- do.call(rbind, roi_rows)
if (any(masked_rois$tissue_coverage < 1 - 1e-12))
  stop("Masked ROI table contains a partially covered window")

# S2omics is an external comparator: the ROI S2omics returned (rotated square,
# its own side), as in Figs 2 and 3. Random is drawn above from the grid.
s2 <- read.csv(file.path(sb, "ilc_s2omics_roi_registered.csv"), stringsAsFactors = FALSE)
comparators <- data.frame(sample_id = s2$sample_id, method = "S2omics",
  X_Coord = s2$x_center_um, Y_Coord = s2$y_center_um, box_um = s2$side_um,
  tissue_coverage = NA_real_, D = NA_real_, mask_source = "registered_comparator",
  selection_rule = "external_comparator", grid_file = NA_character_,
  stringsAsFactors = FALSE)
corner_cols <- c("x0", "y0", "x1", "y1", "x2", "y2", "x3", "y3")
masked_rois[corner_cols] <- NA_real_
comparators[corner_cols] <- s2[corner_cols]
result4_rois <- rbind(masked_rois, comparators)
write.csv(result4_rois, file.path(out, "masked_result4_rois.csv"),
  row.names = FALSE)

spots <- read.csv(file.path(sb, "bc_spots_um.csv"), stringsAsFactors = FALSE)
meta <- read.csv(file.path(sb, "STutility_spot_metadata.csv"),
  stringsAsFactors = FALSE)
meta_key <- paste(meta$ST, meta$raw_barcode, sep = "||")
spots$morph_class <- meta$morph_class[match(
  paste(spots$sample_id, spots$barcode, sep = "||"), meta_key)]
spots$morph_class[spots$morph_class %in% c("Out", "Hole", "Artefact", "")] <- NA

point_in_polygon <- function(x, y, px, py) {
  inside <- rep(FALSE, length(x)); j <- length(px)
  for (i in seq_along(px)) {
    crosses <- ((py[i] > y) != (py[j] > y)) &
      (x < (px[j] - px[i]) * (y - py[i]) / (py[j] - py[i] + .Machine$double.eps) + px[i])
    inside <- xor(inside, crosses); j <- i
  }
  inside
}
inside_roi <- function(sp, row) {
  if (is.finite(row$x0))
    return(point_in_polygon(sp$x_um, sp$y_um, unlist(row[c("x0", "x1", "x2", "x3")]),
      unlist(row[c("y0", "y1", "y2", "y3")])))
  abs(sp$x_um - row$X_Coord) <= row$box_um / 2 &
    abs(sp$y_um - row$Y_Coord) <= row$box_um / 2
}

cell_rows <- list(); morph_rows <- list()
for (sid in sort(unique(spots$sample_id))) {
  sp <- spots[spots$sample_id == sid, ]
  rows <- result4_rois[result4_rois$sample_id == sid, ]
  methods <- c("whole_section", as.character(rows$method))
  for (method in methods) {
    keep <- if (method == "whole_section") rep(TRUE, nrow(sp)) else
      inside_roi(sp, rows[rows$method == method, ][1, ])
    ct <- table(sp$cell_type[keep])
    if (sum(ct)) cell_rows[[length(cell_rows) + 1L]] <- data.frame(
      sample_id = sid, method = method, cell_type = names(ct),
      prop = as.numeric(ct) / sum(ct))
    mc <- table(sp$morph_class[keep], useNA = "no")
    if (sum(mc)) morph_rows[[length(morph_rows) + 1L]] <- data.frame(
      sample_id = sid, method = method, morph_class = names(mc),
      prop = as.numeric(mc) / sum(mc))
  }
}
write.csv(do.call(rbind, cell_rows),
  file.path(out, "masked_celltype_composition.csv"), row.names = FALSE)
write.csv(do.call(rbind, morph_rows),
  file.path(out, "masked_morph_composition.csv"), row.names = FALSE)

base <- new_names(readRDS(file.path(ilc, "surv_roi_pseudobulk.rds"))$pseudobulk)
reference_genes <- rownames(base$whole_section)
sample_ids <- sort(unique(masked_rois$sample_id))
methods <- c(names(selection), "Random", "S2omics")
pseudobulk <- setNames(lapply(methods, function(method)
  matrix(0, length(reference_genes), length(sample_ids),
    dimnames = list(reference_genes, sample_ids))), methods)

read_h5_counts <- function(sid) {
  file <- file.path(sb, "h5_all",
    paste0(sid, "_filtered_feature_bc_matrix.h5"))
  Matrix::sparseMatrix(
    i = rhdf5::h5read(file, "matrix/indices") + 1L,
    p = rhdf5::h5read(file, "matrix/indptr"),
    x = as.numeric(rhdf5::h5read(file, "matrix/data")),
    dims = rhdf5::h5read(file, "matrix/shape"),
    dimnames = list(make.unique(rhdf5::h5read(file,
      "matrix/features/name")), rhdf5::h5read(file, "matrix/barcodes")))
}

audit <- list()
for (sid in sample_ids) {
  counts <- read_h5_counts(sid)
  sp <- spots[spots$sample_id == sid, ]
  for (method in methods) {
    row <- result4_rois[result4_rois$sample_id == sid &
      result4_rois$method == method, ]
    if (nrow(row) != 1) next
    keep <- inside_roi(sp, row)
    barcodes <- intersect(sp$barcode[keep], colnames(counts))
    if (length(barcodes) < 30)
      stop(sid, "/", method, " has fewer than 30 matched count-matrix spots")
    total <- Matrix::rowSums(counts[, barcodes, drop = FALSE])
    total <- total[match(reference_genes, names(total))]
    total[is.na(total)] <- 0
    pseudobulk[[method]][, sid] <- total
    audit[[length(audit) + 1L]] <- data.frame(sample_id = sid,
      method = method, n_spots = length(barcodes),
      tissue_coverage = row$tissue_coverage,
      library_size = sum(total), grid_file = row$grid_file)
  }
  message("Masked pseudobulk: ", sid)
}
saveRDS(pseudobulk, file.path(out, "masked_roi_pseudobulk.rds"))
audit <- do.call(rbind, audit)
write.csv(audit, file.path(out, "masked_roi_pseudobulk_audit.csv"),
  row.names = FALSE)

provenance <- data.frame(
  artifact = c("masked_result4_rois.csv", "masked_roi_pseudobulk.rds",
    "masked_celltype_composition.csv", "masked_morph_composition.csv"),
  generated = format(Sys.time(), "%Y-%m-%d %H:%M:%S %Z"),
  grid_root = normalizePath(grid_root),
  mask_requirement = "registered H&E tissue coverage = 1.0",
  selection_rule = "github/core roiscope_select_from_grid; euclidean",
  stringsAsFactors = FALSE)
write.csv(provenance, file.path(out, "masked_result4_provenance.csv"),
  row.names = FALSE)
message("Saved masked Result 4 ROI inputs to: ", out)
