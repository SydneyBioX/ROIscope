# Grid-step sensitivity, step 2 (IMPRESS): 24 marker features for the Amol(metabolism) and random 1-mm ROIs of each
# window step (from grid_step_grids.R), then the Fig. 5 model (LASSO, leave-one-patient-out, 50 repeats) using exactly the
# functions of result5/result5_lasso_models.R. Feature code is that of result5_lasso_models.R / result5_tumour_roi.R.
# Writes grid_step/response_features.csv and grid_step/response_auc_by_repeat.csv.
suppressPackageStartupMessages({library(SeuratObject); library(Matrix); library(glmnet); library(pROC)})
source("paths.R")
ROOT <- data_root
OUT <- file.path(ROOT, "results_1_to_5", "sensitivity", "grid_step")
R5 <- file.path(ROOT, "results_1_to_5", "result5")
rois <- read.csv(file.path(OUT, "selected_rois.csv"))
rois <- rois[rois$dataset == "impress" & rois$method %in% c("metabolism", "Random"), ]
thresholds <- readRDS(file.path(R5, "source_current_core", "impress_global_marker_thresholds.rds"))
MARKERS <- list(CD8 = c("CD8A", "CD8B"), CD163 = "CD163", PDL1 = "CD274", MKI67 = "MKI67")
DENOM <- c("CD8A", "CD8B", "CD163", "CD274", "MKI67"); COMPARTMENTS <- c("Malignant", "Stromal", "Immune")
map_compartment <- function(x) ifelse(x == "ECM1+ Malignant", "Malignant",
  ifelse(x %in% c("ACTA2+ Myoepi", "Firoblast", "Fibroblast", "VWF+ Endothelial"), "Stromal",
    ifelse(x %in% c("B Cells", "CD4 T", "IRF7+ DC", "Macrophage", "Plasma"), "Immune", NA_character_)))
marker_features <- function(pos, denom, compartment, inside) {
  out <- list(); ct <- compartment[inside]
  for (marker in names(MARKERS)) {
    p <- pos[[marker]][inside]; ip <- (pos[[marker]] | denom)[inside]; n_all <- sum(p, na.rm = TRUE)
    for (comp in COMPARTMENTS) {
      use <- ct == comp & !is.na(ct); n <- sum(use); np <- sum(p[use]); ni <- sum(ip[use])
      out[[paste0(marker, "_areaRatio_", comp)]] <- if (n > 0) np / n else NA_real_
      out[[paste0(marker, "_purity_", comp)]] <- if (ni > 0) np / ni else NA_real_
      out[[paste0(marker, "_prop_", comp)]] <- if (n_all > 0) np / n_all else 0
    }
  }
  out
}
clinical <- read.csv(file.path(ROOT, "impress/impress_lasso_analysis/cohort_meta.csv"), check.names = FALSE)
clinical$sid <- sprintf("HER2_%03d", as.integer(clinical[["Unique ID"]])); truth <- setNames(clinical$pCR, clinical$sid)
rds <- list.files(file.path(ROOT, "impress/impress_analysis/impress_data/impress_raw/seurat_objects"), "_Seurat[.]rds$", full.names = TRUE)
names(rds) <- sub(".*(HER2_[0-9]+)_Seurat[.]rds$", "\\1", basename(rds))
feat_file <- file.path(OUT, "response_features.csv")
if (!file.exists(feat_file)) {
  rows <- list()
  for (sid in sort(unique(rois$sample_id))) {
    o <- readRDS(rds[[sid]]); md <- o@meta.data
    counts <- GetAssayData(o, assay = "RNA", layer = "counts"); counts <- counts[rownames(counts) != "cell-id", , drop = FALSE]
    lib <- Matrix::colSums(counts)
    expr <- matrix(0, ncol(counts), length(DENOM), dimnames = list(colnames(counts), DENOM)); have <- intersect(DENOM, rownames(counts))
    expr[, have] <- t(log1p(sweep(as.matrix(counts[have, , drop = FALSE]), 2, lib / 1e4, "/")))
    pos <- lapply(MARKERS, function(gs) Reduce(`|`, lapply(gs, function(g) expr[, g] >= thresholds[[g]])))
    denom <- Reduce(`|`, lapply(DENOM, function(g) expr[, g] >= thresholds[[g]]))
    comp <- map_compartment(md$cell_type); x <- md$x_centroid * 1.253; y <- md$y_centroid * 1.253
    rr <- rois[rois$sample_id == sid & is.finite(rois$X_Coord), ]
    for (i in seq_len(nrow(rr))) {
      h <- rr$box_um[i] / 2; ins <- abs(x - rr$X_Coord[i]) <= h & abs(y - rr$Y_Coord[i]) <= h
      rows[[length(rows) + 1]] <- data.frame(sid = sid, method = rr$method[i], step_um = rr$step_um[i], truth = truth[[sid]],
        n_cells = sum(ins), as.data.frame(marker_features(pos, denom, comp, ins), check.names = FALSE), check.names = FALSE)
    }
    rm(o, counts, expr); invisible(gc()); message("features ", sid)
  }
  write.csv(do.call(rbind, rows), feat_file, row.names = FALSE)
}
model_features <- read.csv(feat_file, check.names = FALSE)
L <- readLines("result5/result5_lasso_models.R")
eval(parse(text = L[grep("^candidate_features<-", L):(grep("^run_method<-function", L) - 1)]))
run <- function(key) {
  d <- model_features[paste(model_features$method, model_features$step_um) == key, ]; d <- d[order(d$sid), ]
  for (v in candidate_features) d[[v]][is.na(d[[v]])] <- 0
  x <- as.matrix(d[, candidate_features]); y <- as.integer(d$truth)
  do.call(rbind, lapply(1:50, function(r) {
    p <- vapply(seq_along(y), function(test) {tr <- setdiff(seq_along(y), test)
      tu <- tune_lambda(x[tr, , drop = FALSE], y[tr], r * 10000L + test)
      suppressWarnings(fit_predict(x[tr, , drop = FALSE], y[tr], x[test, , drop = FALSE], tu$lambda))}, numeric(1))
    data.frame(method = d$method[1], step_um = d$step_um[1], repeat_id = r, n = length(y), auc = auc_value(y, p))}))
}
keys <- unique(paste(model_features$method, model_features$step_um))
auc <- do.call(rbind, parallel::mclapply(keys, run, mc.cores = 4))
write.csv(auc, file.path(OUT, "response_auc_by_repeat.csv"), row.names = FALSE)
print(aggregate(auc ~ method + step_um, auc, function(a) round(quantile(a, c(.25, .5, .75)), 3)))
