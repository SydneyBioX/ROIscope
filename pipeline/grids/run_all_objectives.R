suppressPackageStartupMessages({
  library(SeuratObject)
  library(Matrix)
})
source("core/roiscope_objectives.R")
source("core/roiscope_grid.R")
source("core/roiscope_masks.R")

args <- commandArgs(trailingOnly = TRUE)
if (!length(args) || !args[1] %in% c("impress", "xenium", "ilc", "transneo", "transneo_scc"))
  stop("Usage: Rscript grids/run_all_objectives.R impress|xenium|ilc|transneo|transneo_scc [sample_id]")
dataset <- args[1]
requested <- if (length(args) > 1) args[2] else NULL
source("paths.R")
box_um <- as.numeric(Sys.getenv("ROISCOPE_BOX_UM", "1000"))
step_um <- as.numeric(Sys.getenv("ROISCOPE_STEP_UM", "100"))
if (!is.finite(box_um) || box_um <= 0) stop("ROISCOPE_BOX_UM must be positive")
if (!is.finite(step_um) || step_um <= 0) stop("ROISCOPE_STEP_UM must be positive")
min_units <- as.integer(Sys.getenv("ROISCOPE_MIN_UNITS", "30"))
if (!is.finite(min_units) || min_units < 1)
  stop("ROISCOPE_MIN_UNITS must be a positive integer")
run_name <- if (box_um == 1000 && step_um == 100 && min_units == 30) {
  dataset
} else {
  sprintf("%s_box%g_step%g_min%d", dataset, box_um, step_um, min_units)
}
output_root <- file.path(data_root, "github", "local_data", "roiscope_grid_runs", run_name)
dir.create(output_root, recursive = TRUE, showWarnings = FALSE)
mask_resolution <- 20
mask_close <- 80
genesets <- readRDS(file.path("core", "Hs_bp_genesets.rds"))

canon_xen <- function(ct) {
  out <- rep("Other", length(ct))
  mapping <- list(
    Tumor = "Tumor_Cell|Proliferating_Tumor|Proliferative_Tumor|Inflammatory_Tumor",
    `T cells` = "T_Lymphocyte|Effector_T",
    `B cells` = "B_Lymphocyte", Macrophage = "Macrophage",
    Myeloid = "Myeloid|Dendritic", CAFs = "CAF",
    Endothelial = "Endothelial", Myoepithelial = "Myoepithelial",
    Epithelial = "Epithelial", Plasma = "Plasma",
    Stromal = "Stromal|Perivascular")
  for (label in names(mapping)) out[grepl(mapping[[label]], ct)] <- label
  out
}

read_visium_counts <- function(sample_id, barcodes) {
  if (!requireNamespace("rhdf5", quietly = TRUE))
    stop("rhdf5 is needed to read the Visium count files")
  file <- file.path(data_root, "ILC", "ilc_data", "h5_all",
    paste0(sample_id, "_filtered_feature_bc_matrix.h5"))
  x <- Matrix::sparseMatrix(
    i = rhdf5::h5read(file, "matrix/indices") + 1L,
    p = rhdf5::h5read(file, "matrix/indptr"),
    x = as.numeric(rhdf5::h5read(file, "matrix/data")),
    dims = rhdf5::h5read(file, "matrix/shape"),
    dimnames = list(make.unique(rhdf5::h5read(file,
      "matrix/features/name")), rhdf5::h5read(file, "matrix/barcodes")))
  x[, barcodes, drop = FALSE]
}

cached_sample <- function(sample_dir) {
  grid_file <- file.path(sample_dir, "grid_scores.csv.gz")
  best_file <- file.path(sample_dir, "best_single_objectives.csv")
  if (!file.exists(grid_file) || !file.exists(best_file)) return(FALSE)
  best <- tryCatch(read.csv(best_file), error = function(e) NULL)
  if (is.null(best) || !nrow(best) ||
      !all(c("box_um", "step_um") %in% names(best))) return(FALSE)
  used_min_units <- if ("min_units" %in% names(best))
    best$min_units else rep(30L, nrow(best))
  all(best$box_um == box_um & best$step_um == step_um &
    used_min_units == min_units)
}

write_sample <- function(sample_id, cells, path, mask, morph = NULL) {
  sample_dir <- file.path(output_root, sample_id)
  dir.create(sample_dir, recursive = TRUE, showWarnings = FALSE)
  grid_file <- file.path(sample_dir, "grid_scores.csv.gz")
  best_file <- file.path(sample_dir, "best_single_objectives.csv")
  if (cached_sample(sample_dir)) {
    message("Already complete: ", dataset, "/", sample_id)
    cached <- read.csv(gzfile(grid_file))
    return(data.frame(sample_id = sample_id, status = "cached",
      candidates = nrow(cached), eligible = sum(cached$eligible),
      mask_source = mask$source, error = ""))
  }
  grid <- roiscope_score_grid(cells, path, morph, mask,
    box_um = box_um, step_um = step_um, min_units = min_units,
    min_coverage = 1)
  grid$sample_id <- sample_id
  grid$dataset <- dataset
  grid$min_units <- min_units
  connection <- gzfile(grid_file, "wt")
  on.exit(try(close(connection), silent = TRUE), add = TRUE)
  write.csv(grid, connection, row.names = FALSE)
  close(connection)
  saveRDS(list(tissue = mask$tissue, x0_um = mask$x0_um,
    y0_um = mask$y0_um, resolution_um = mask$resolution_um,
    source = mask$source), file.path(sample_dir, "tissue_mask.rds"),
    compress = TRUE)
  objectives <- c("D", "Rmol", "Bmol", "Imol",
    intersect("Rmorph", names(grid)), grep("^Amol_", names(grid), value = TRUE))
  rows <- lapply(objectives, function(objective) {
    tryCatch(roiscope_select_from_grid(grid, objective,
      method = "euclidean"), error = function(e) NULL)
  })
  rows <- Filter(Negate(is.null), rows)
  if (!length(rows)) {
    if (file.exists(best_file)) unlink(best_file)
    return(data.frame(sample_id = sample_id, status = "no_eligible",
      candidates = nrow(grid), eligible = sum(grid$eligible),
      mask_source = mask$source,
      error = "No 100%-masked ROI met the minimum spatial-unit count"))
  }
  best <- do.call(rbind, rows)
  best <- best[, c("sample_id", "dataset", "objective", "selection_rule",
    "X_Coord", "Y_Coord", "box_um", "step_um", "min_units", "tissue_coverage",
    "mask_source", "D", "Rmol", "Bmol", intersect(c("Imol", "Rmorph"), names(best)),
    grep("^Amol_", names(best), value = TRUE),
    "distance_to_ideal"), drop = FALSE]
  write.csv(best, best_file, row.names = FALSE)
  data.frame(sample_id = sample_id, status = "complete",
    candidates = nrow(grid), eligible = sum(grid$eligible),
    mask_source = mask$source, error = "")
}

safe_sample <- function(sample_id, make_sample) {
  message("[", dataset, "/", sample_id, "]")
  tryCatch(make_sample(sample_id), error = function(e) {
    message("  FAILED: ", conditionMessage(e))
    data.frame(sample_id = sample_id, status = "failed",
      candidates = NA_integer_, eligible = NA_integer_,
      mask_source = NA_character_, error = conditionMessage(e))
  })
}

if (dataset == "impress") {
  files <- list.files(file.path(data_root, "impress", "impress_analysis",
    "impress_data", "impress_raw", "seurat_objects"),
    pattern = "_Seurat\\.rds$", full.names = TRUE)
  ids <- sub(".*(HER2_[0-9]+)_Seurat\\.rds$", "\\1", basename(files))
  names(files) <- ids
  ids <- setdiff(sort(ids), "HER2_086")
  if (!is.null(requested)) ids <- intersect(ids, requested)
  make_sample <- function(sid) {
    obj <- readRDS(files[[sid]])
    md <- obj@meta.data
    keep <- !is.na(md$cell_type) & md$cell_type != "unassigned" &
      is.finite(md$x_centroid) & is.finite(md$y_centroid)
    md <- md[keep, , drop = FALSE]
    cells <- data.frame(x_um = md$x_centroid * 1.253,
      y_um = md$y_centroid * 1.253, cell_type = md$cell_type)
    mask <- roiscope_coordinate_mask(cells$x_um, cells$y_um,
      resolution_um = mask_resolution, close_um = mask_close)
    sample_dir <- file.path(output_root, sid)
    if (cached_sample(sample_dir))
      return(write_sample(sid, cells, NULL, mask))
    expr <- SeuratObject::GetAssayData(obj, assay = "RNA", layer = "counts")
    expr <- expr[, rownames(md), drop = FALSE]
    path <- compute_pathway_scores(expr, gene_sets = genesets, ncores = 4)
    path <- path[rownames(md), , drop = FALSE]
    write_sample(sid, cells, path, mask)
  }
}

if (dataset %in% c("transneo", "transneo_scc")) {
  # transneo_scc: same cells and expression, cell types from scClassify with the GHIST breast
  # Xenium reference (transneo/ghist/annotate_scclassify.R; 17 IMPRESS-style types).
  # GHIST+ predictions for the HER2+ TransNEO slides, prepared by
  # transneo/ghist/prepare_ghist_cells.py (coordinates in um; 397 IMPRESS-panel genes).
  # Same settings as IMPRESS: unassigned cells dropped, cell-coordinate mask, AUCell
  # on the 16 gene programs.
  base <- file.path(data_root, "transneo", "ghist", "cells")
  ids <- sort(basename(dirname(list.files(base, pattern = "^done$",
    recursive = TRUE, full.names = TRUE))))
  if (!is.null(requested)) ids <- intersect(ids, requested)
  read_ghist_expr <- function(dir, n_cells) {
    genes <- readLines(file.path(dir, "genes.txt"))
    p <- readBin(file.path(dir, "expr_p.bin"), "double", n = n_cells + 1)
    nnz <- p[length(p)]
    i <- readBin(file.path(dir, "expr_i.bin"), "integer", n = nnz, size = 2,
      signed = FALSE)
    x <- readBin(file.path(dir, "expr_x.bin"), "double", n = nnz, size = 4)
    Matrix::sparseMatrix(i = i, p = as.integer(p), x = x, index1 = FALSE,
      dims = c(length(genes), n_cells), dimnames = list(genes, NULL))
  }
  make_sample <- function(sid) {
    dir <- file.path(base, sid)
    md <- read.csv(gzfile(file.path(dir, "cells.csv.gz")),
      stringsAsFactors = FALSE)
    if (dataset == "transneo_scc") {
      scc <- read.csv(gzfile(file.path(data_root, "transneo", "ghist", "scclassify",
        paste0(sid, ".csv.gz"))), stringsAsFactors = FALSE)
      stopifnot(identical(scc$cell_id, md$cell_id))
      md$cell_type <- ifelse(scc$ct_fine == "unassigned", "Unassigned", scc$ct_fine)
    }
    keep <- !is.na(md$cell_type) & md$cell_type != "Unassigned" &
      is.finite(md$x_um) & is.finite(md$y_um)
    cells <- data.frame(x_um = md$x_um[keep], y_um = md$y_um[keep],
      cell_type = md$cell_type[keep])
    mask <- roiscope_coordinate_mask(cells$x_um, cells$y_um,
      resolution_um = mask_resolution, close_um = mask_close)
    sample_dir <- file.path(output_root, sid)
    if (cached_sample(sample_dir))
      return(write_sample(sid, cells, NULL, mask))
    expr <- read_ghist_expr(dir, nrow(md))
    colnames(expr) <- paste0("c", md$cell_id)
    expr <- expr[, keep, drop = FALSE]
    path <- compute_pathway_scores(expr, gene_sets = genesets, ncores = 4)
    path <- path[colnames(expr), , drop = FALSE]
    write_sample(sid, cells, path, mask)
  }
}

if (dataset == "xenium") {
  obj <- readRDS(file.path(data_root, "xenium",
    "Xenium_Breast_Cancer_All_Samples_Clean.rds"))
  md_all <- obj@meta.data
  ids <- sort(unique(md_all$sample_id))
  if (!is.null(requested)) ids <- intersect(ids, requested)
  make_sample <- function(sid) {
    md <- md_all[md_all$sample_id == sid, , drop = FALSE]
    type <- canon_xen(md$cell_type)
    keep <- !is.na(type) & type != "Other" &
      is.finite(md$x_centroid) & is.finite(md$y_centroid)
    md <- md[keep, , drop = FALSE]
    cells <- data.frame(x_um = md$x_centroid,
      y_um = md$y_centroid, cell_type = type[keep])
    mask <- roiscope_coordinate_mask(cells$x_um, cells$y_um,
      resolution_um = mask_resolution, close_um = mask_close)
    sample_dir <- file.path(output_root, sid)
    if (cached_sample(sample_dir))
      return(write_sample(sid, cells, NULL, mask))
    expr <- SeuratObject::LayerData(obj[["RNA"]],
      layer = paste0("counts.", sid))
    expr <- expr[, rownames(md), drop = FALSE]
    path <- compute_pathway_scores(expr, gene_sets = genesets, ncores = 4)
    path <- path[rownames(md), , drop = FALSE]
    write_sample(sid, cells, path, mask)
  }
}

if (dataset == "ilc") {
  spot_all <- read.csv(file.path(data_root, "ILC", "ilc_data",
    "bc_spots_um.csv"), stringsAsFactors = FALSE)
  meta_all <- read.csv(file.path(data_root, "ILC", "ilc_data",
    "STutility_spot_metadata.csv"), stringsAsFactors = FALSE)
  ids <- sort(unique(spot_all$sample_id))
  if (!is.null(requested)) ids <- intersect(ids, requested)
  make_sample <- function(sid) {
    spots <- spot_all[spot_all$sample_id == sid &
      is.finite(spot_all$x_um) & is.finite(spot_all$y_um) &
      !is.na(spot_all$cell_type), ]
    meta <- meta_all[meta_all$ST == sid, c("raw_barcode", "morph_class")]
    morph <- meta$morph_class[match(spots$barcode, meta$raw_barcode)]
    morph[morph %in% c("Out", "Hole", "Artefact", "")] <- NA_character_
    spatial <- file.path(data_root, "ILC", "ilc_data",
      "spaceRanger_output", sid, "outs", "spatial")
    mask <- roiscope_ilc_image_mask(spots,
      file.path(spatial, "tissue_hires_image.png"),
      file.path(spatial, "tissue_positions_list.csv"),
      file.path(spatial, "scalefactors_json.json"),
      resolution_um = mask_resolution, close_um = mask_close)
    sample_dir <- file.path(output_root, sid)
    if (cached_sample(sample_dir))
      return(write_sample(sid, spots[, c("x_um", "y_um", "cell_type")],
        NULL, mask, morph))
    path_file <- file.path(data_root, "ILC", "ilc_data",
      "pathway_scores", paste0(sid, ".csv"))
    path <- read.csv(path_file, row.names = 1, check.names = FALSE)
    path <- as.matrix(path[spots$barcode, , drop = FALSE])
    if (anyNA(path)) {
      expr <- read_visium_counts(sid, spots$barcode)
      path <- compute_pathway_scores(expr, gene_sets = genesets, ncores = 4)
      path <- path[spots$barcode, , drop = FALSE]
    }
    write_sample(sid, spots[, c("x_um", "y_um", "cell_type")],
      path, mask, morph)
  }
}

status <- do.call(rbind, lapply(ids, function(sid) safe_sample(sid, make_sample)))
status_file <- file.path(output_root, "run_status.csv")
if (!is.null(requested) && file.exists(status_file)) {
  previous <- read.csv(status_file, stringsAsFactors = FALSE)
  status <- rbind(previous[!previous$sample_id %in% status$sample_id, ], status)
  status <- status[order(status$sample_id), , drop = FALSE]
}
write.csv(status, status_file, row.names = FALSE)
sample_dirs <- list.dirs(output_root, recursive = FALSE, full.names = TRUE)
best_files <- file.path(sample_dirs, "best_single_objectives.csv")
best_files <- best_files[file.exists(best_files)]
if (length(best_files)) {
  best_tables <- lapply(best_files, function(f) new_names(read.csv(f, check.names = FALSE)))
  columns <- unique(unlist(lapply(best_tables, names)))
  best_tables <- lapply(best_tables, function(x) {
    for (column in setdiff(columns, names(x))) x[[column]] <- NA
    x[, columns, drop = FALSE]
  })
  best_all <- do.call(rbind, best_tables)
  write.csv(best_all, file.path(output_root,
    "all_best_single_objectives.csv"), row.names = FALSE)
}
message("Completed ", sum(status$status %in% c("complete", "cached")),
  "/", nrow(status), " samples. Output: ", output_root)
