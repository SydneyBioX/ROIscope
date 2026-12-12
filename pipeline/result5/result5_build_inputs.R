suppressPackageStartupMessages({
  library(SeuratObject)
  library(Matrix)
})

source("paths.R")
ROOT <- data_root
OUT <- file.path(ROOT, "results_1_to_5", "result5", "source_current_core")
RAW <- file.path(ROOT, "impress", "impress_analysis", "impress_data", "impress_raw")
IMPRESS <- file.path(ROOT, "impress", "impress_lasso_analysis")
GRID_ROOT <- file.path(ROOT, "github", "local_data", "roiscope_grid_runs", "impress")
dir.create(OUT, recursive = TRUE, showWarnings = FALSE)
source("core/roiscope_objectives.R")
source("core/roiscope_grid.R")

MIN_CELLS <- 30L
METHODS <- c(
  "proliferation", "immune", "migration", "cell_adhesion",
  "inflammation", "metabolism", "D+Imol", "D+Bmol", "Random"
)
PATHWAY_OBJECTIVE <- c(
  proliferation = "Amol_proliferation", immune = "Amol_immune",
  migration = "Amol_migration", cell_adhesion = "Amol_cell_adhesion",
  inflammation = "Amol_inflammation", metabolism = "Amol_metabolism"
)

stable_seed <- function(text) {
  values <- utf8ToInt(text)
  as.integer((sum(values * seq_along(values)) + 20261013L) %% .Machine$integer.max)
}

# Current-core ROI coordinates. Random is sampled once, reproducibly, from the
# exact same eligible candidate windows; it is not imported from a legacy run.
roi_file <- file.path(OUT, "current_core_roi_coordinates.csv")
grid_files <- list.files(GRID_ROOT, pattern = "grid_scores[.]csv[.]gz$",
  recursive = TRUE, full.names = TRUE)
if (!length(grid_files)) stop("No IMPRESS grid files found in ", GRID_ROOT)

roi_rows <- list()
for (grid_file in grid_files) {
  sid <- basename(dirname(grid_file))
  grid <- new_names(read.csv(gzfile(grid_file), check.names = FALSE))
  for (method in names(PATHWAY_OBJECTIVE)) {
    selected <- roiscope_select_from_grid(grid, PATHWAY_OBJECTIVE[[method]], method = "euclidean")
    roi_rows[[paste(sid, method)]] <- data.frame(
      sid = sid, method = method, X_Coord_um = selected$X_Coord,
      Y_Coord_um = selected$Y_Coord, box_um = selected$box_um,
      tissue_coverage = selected$tissue_coverage, n_cells_grid = selected$D,
      selection_rule = selected$selection_rule
    )
  }
  for (method in c("D+Imol", "D+Bmol")) {
    selected <- roiscope_select_from_grid(
      grid, strsplit(method, "+", fixed = TRUE)[[1]], method = "euclidean"
    )
    roi_rows[[paste(sid, method)]] <- data.frame(
      sid = sid, method = method, X_Coord_um = selected$X_Coord,
      Y_Coord_um = selected$Y_Coord, box_um = selected$box_um,
      tissue_coverage = selected$tissue_coverage, n_cells_grid = selected$D,
      selection_rule = selected$selection_rule
    )
  }
  eligible <- which(as.logical(grid$eligible) & is.finite(grid$D) & grid$D >= MIN_CELLS)
  if (length(eligible)) {
    set.seed(stable_seed(sid))
    pick <- eligible[sample.int(length(eligible), 1L)]
    roi_rows[[paste(sid, "Random")]] <- data.frame(
      sid = sid, method = "Random", X_Coord_um = grid$X_Coord[pick],
      Y_Coord_um = grid$Y_Coord[pick], box_um = grid$box_um[pick],
      tissue_coverage = grid$tissue_coverage[pick], n_cells_grid = grid$D[pick],
      selection_rule = "Seeded uniform draw from current eligible grid"
    )
  }
}
rois <- do.call(rbind, roi_rows)
rownames(rois) <- NULL
write.csv(rois, roi_file, row.names = FALSE)

# The 24-feature model input. Marker thresholds are prespecified globally, and
# all summaries use the current-core windows above.
feature_cache <- file.path(OUT, "current_core_biological_features.rds")
threshold_file <- file.path(ROOT, "results_1_to_5", "result5", "source_current_core",
  "impress_global_marker_thresholds.rds")
if (!file.exists(threshold_file)) stop("Missing prespecified marker thresholds: ", threshold_file)
GLOBAL_THRESHOLD <- readRDS(threshold_file)
MARKERS <- list(CD8 = c("CD8A", "CD8B"), CD163 = "CD163", PDL1 = "CD274", MKI67 = "MKI67")
DENOM_GENES <- c("CD8A", "CD8B", "CD163", "CD274", "MKI67")
COMPARTMENTS <- c("Malignant", "Stromal", "Immune")
FINE_TYPES <- c(
  "Macrophage", "Firoblast", "VWF+ Endothelial", "ACTA2+ Myoepi",
  "ECM1+ Malignant", "CD4 T", "Plasma", "IRF7+ DC", "B Cells"
)
FINE_LABEL <- c(
  Macrophage = "Macrophage", Firoblast = "Fibroblast",
  `VWF+ Endothelial` = "Endothelial", `ACTA2+ Myoepi` = "Myoepithelial",
  `ECM1+ Malignant` = "Malignant", `CD4 T` = "CD4 T", Plasma = "Plasma",
  `IRF7+ DC` = "DC", `B Cells` = "B cell"
)
map_compartment <- function(cell_type) {
  ifelse(cell_type == "ECM1+ Malignant", "Malignant",
    ifelse(cell_type %in% c("ACTA2+ Myoepi", "Firoblast", "Fibroblast", "VWF+ Endothelial"), "Stromal",
      ifelse(cell_type %in% c("B Cells", "CD4 T", "IRF7+ DC", "Macrophage", "Plasma"), "Immune", NA_character_)))
}
marker_features <- function(marker_positive, denominator_positive, compartment, inside) {
  result <- list()
  comp_roi <- compartment[inside]
  for (marker in names(MARKERS)) {
    positive <- marker_positive[[marker]][inside]
    denominator <- (marker_positive[[marker]] | denominator_positive)[inside]
    total_positive <- sum(positive, na.rm = TRUE)
    for (compartment_name in COMPARTMENTS) {
      use <- comp_roi == compartment_name & !is.na(comp_roi)
      n_cells <- sum(use)
      n_positive <- sum(positive[use], na.rm = TRUE)
      n_denominator <- sum(denominator[use], na.rm = TRUE)
      result[[sprintf("%s_areaRatio_%s", marker, compartment_name)]] <-
        if (n_cells > 0) n_positive / n_cells else NA_real_
      result[[sprintf("%s_prop_%s", marker, compartment_name)]] <-
        if (total_positive > 0) n_positive / total_positive else 0
      result[[sprintf("%s_purity_%s", marker, compartment_name)]] <-
        if (n_denominator > 0) n_positive / n_denominator else NA_real_
    }
  }
  result
}

if (!file.exists(feature_cache)) {
  rds_files <- list.files(file.path(RAW, "seurat_objects"), "_Seurat[.]rds$", full.names = TRUE)
  sample_ids <- sub("^.*(HER2_[0-9]+)_Seurat[.]rds$", "\\1", basename(rds_files))
  keep <- sample_ids != "HER2_086"
  rds_files <- rds_files[keep]; sample_ids <- sample_ids[keep]
  order_index <- order(sample_ids)
  rds_files <- rds_files[order_index]; sample_ids <- sample_ids[order_index]
  clinical <- read.csv(file.path(IMPRESS, "cohort_meta.csv"), check.names = FALSE)
  clinical$sid <- sprintf("HER2_%03d", as.integer(clinical[["Unique ID"]]))
  response <- setNames(clinical$pCR, clinical$sid)

  biology_rows <- list(); model_rows <- list()
  for (i in seq_along(rds_files)) {
    sid <- sample_ids[i]
    object <- readRDS(rds_files[i])
    metadata <- object@meta.data
    counts <- GetAssayData(object, assay = "RNA", layer = "counts")
    counts <- counts[rownames(counts) != "cell-id", , drop = FALSE]
    library_size <- Matrix::colSums(counts)
    genes <- intersect(DENOM_GENES, rownames(counts))
    expression <- matrix(0, nrow = ncol(counts), ncol = length(DENOM_GENES),
      dimnames = list(colnames(counts), DENOM_GENES))
    if (length(genes)) {
      expression[, genes] <- t(log1p(sweep(as.matrix(counts[genes, , drop = FALSE]), 2, library_size / 1e4, "/")))
    }
    marker_positive <- lapply(MARKERS, function(marker_genes) {
      present <- intersect(marker_genes, colnames(expression))
      if (!length(present)) return(rep(FALSE, nrow(expression)))
      Reduce(`|`, lapply(present, function(gene) expression[, gene] >= GLOBAL_THRESHOLD[[gene]]))
    })
    denominator_positive <- Reduce(`|`, lapply(DENOM_GENES, function(gene) {
      expression[, gene] >= GLOBAL_THRESHOLD[[gene]]
    }))
    compartment <- map_compartment(metadata$cell_type)
    x_um <- metadata$x_centroid * 1.253
    y_um <- metadata$y_centroid * 1.253
    sample_rois <- rois[rois$sid == sid & rois$method %in% METHODS, ]

    for (j in seq_len(nrow(sample_rois))) {
      roi <- sample_rois[j, ]
      inside <- abs(x_um - roi$X_Coord_um) <= roi$box_um / 2 &
        abs(y_um - roi$Y_Coord_um) <= roi$box_um / 2
      if (sum(inside) < MIN_CELLS || sum(!inside) < MIN_CELLS) next
      fine_inside <- table(factor(metadata$cell_type[inside], levels = FINE_TYPES))
      fine_outside <- table(factor(metadata$cell_type[!inside], levels = FINE_TYPES))
      fine_inside_prop <- (as.numeric(fine_inside) + 0.5) / (sum(fine_inside) + 0.5 * length(FINE_TYPES))
      fine_outside_prop <- (as.numeric(fine_outside) + 0.5) / (sum(fine_outside) + 0.5 * length(FINE_TYPES))
      for (k in seq_along(FINE_TYPES)) {
        biology_rows[[length(biology_rows) + 1L]] <- data.frame(
          sid = sid, method = roi$method, truth = response[[sid]],
          feature = unname(FINE_LABEL[FINE_TYPES[k]]), feature_group = "Cell type",
          selected_value = fine_inside_prop[k], unselected_value = fine_outside_prop[k],
          log2_enrichment = log2(fine_inside_prop[k] / fine_outside_prop[k])
        )
      }
      comp_inside <- table(factor(compartment[inside], levels = COMPARTMENTS))
      comp_prop <- as.numeric(comp_inside) / sum(comp_inside)
      for (k in seq_along(COMPARTMENTS)) {
        biology_rows[[length(biology_rows) + 1L]] <- data.frame(
          sid = sid, method = roi$method, truth = response[[sid]],
          feature = paste0(COMPARTMENTS[k], " compartment"), feature_group = "Compartment",
          selected_value = comp_prop[k], unselected_value = NA_real_, log2_enrichment = NA_real_
        )
      }
      for (marker in names(MARKERS)) {
        selected_positive <- sum(marker_positive[[marker]][inside])
        outside_positive <- sum(marker_positive[[marker]][!inside])
        selected_fraction <- (selected_positive + 0.5) / (sum(inside) + 1)
        outside_fraction <- (outside_positive + 0.5) / (sum(!inside) + 1)
        biology_rows[[length(biology_rows) + 1L]] <- data.frame(
          sid = sid, method = roi$method, truth = response[[sid]],
          feature = paste0(ifelse(marker == "PDL1", "PD-L1", marker), "+ cells"),
          feature_group = "Marker", selected_value = selected_fraction,
          unselected_value = outside_fraction,
          log2_enrichment = log2(selected_fraction / outside_fraction)
        )
      }
      features <- marker_features(marker_positive, denominator_positive, compartment, inside)
      model_rows[[length(model_rows) + 1L]] <- data.frame(
        sid = sid, method = roi$method, truth = response[[sid]], n_cells = sum(inside),
        as.data.frame(features, check.names = FALSE), check.names = FALSE
      )
    }

    # The whole section contributes only to the pCR benchmark in Panel D.
    all_cells <- rep(TRUE, nrow(metadata))
    features <- marker_features(marker_positive, denominator_positive, compartment, all_cells)
    model_rows[[length(model_rows) + 1L]] <- data.frame(
      sid = sid, method = "whole_section", truth = response[[sid]], n_cells = nrow(metadata),
      as.data.frame(features, check.names = FALSE), check.names = FALSE
    )
    rm(object, counts, expression)
    gc(verbose = FALSE)
    message(sprintf("Biological features %d/%d: %s", i, length(rds_files), sid))
  }
  biology <- do.call(rbind, biology_rows)
  model_features <- do.call(rbind, model_rows)
  saveRDS(list(biology = biology, model_features = model_features), feature_cache, compress = TRUE)
} else {
  message("Using cached current-core biological features: ", feature_cache)
}
feature_data <- lapply(readRDS(feature_cache), new_names)
model_features <- feature_data$model_features
write.csv(model_features, file.path(OUT, "current_core_24_feature_model_input.csv"), row.names = FALSE)
