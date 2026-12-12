# pCR prediction from ROIs selected by the non-pathway ROIscope objectives (Rmol, Imol, Bmol and density D),
# so every objective can be compared with the Amol (pathway) ROIs of Fig. 5c (Supplementary Fig. 7a).
# Same pipeline as result5/result5_lasso_models.R ("All 24: LASSO"): the same 24 prespecified marker features
# with the same global marker thresholds, undefined area ratios scored 0, leave-one-patient-out LASSO with inner
# five-fold penalty tuning (seed = repeat * 10000 + held-out index), 50 repeats.
# Outputs (supp_figures/data/): S7_objective_rois.csv, S7_objective_features.csv, S7_objective_auc_by_repeat.csv.
suppressPackageStartupMessages({library(SeuratObject); library(Matrix); library(glmnet); library(pROC)})
source("paths.R")
ROOT <- data_root
DATA <- file.path(ROOT, "results_1_to_5", "supp_figures", "data")
RAW <- file.path(ROOT, "impress", "impress_analysis", "impress_data", "impress_raw")
IMPRESS <- file.path(ROOT, "impress", "impress_lasso_analysis")
GRID_ROOT <- file.path(ROOT, "github", "local_data", "roiscope_grid_runs", "impress")
source("core/roiscope_objectives.R"); source("core/roiscope_grid.R")
N_REPEATS <- 50L
OBJECTIVES <- c("Rmol", "Imol", "Bmol", "D")

# 1. ROIs: the top window of each single objective on the same tissue-masked grids as Fig. 5.
roi_file <- file.path(DATA, "S7_objective_rois.csv")
if (!file.exists(roi_file)) {
  grids <- list.files(GRID_ROOT, "grid_scores[.]csv[.]gz$", recursive = TRUE, full.names = TRUE)
  rois <- do.call(rbind, lapply(grids, function(f) {
    g <- new_names(read.csv(gzfile(f), check.names = FALSE)); sid <- basename(dirname(f))
    do.call(rbind, lapply(OBJECTIVES, function(m) {b <- roiscope_select_from_grid(g, m, method = "euclidean")
      data.frame(sid = sid, method = m, X_Coord_um = b$X_Coord, Y_Coord_um = b$Y_Coord, box_um = b$box_um)}))}))
  write.csv(rois, roi_file, row.names = FALSE)
}
rois <- read.csv(roi_file)

# 2. The 24 marker features inside each ROI (as in result5_lasso_models.R).
feat_file <- file.path(DATA, "S7_objective_features.csv")
if (!file.exists(feat_file)) {
  thresholds <- readRDS(file.path(ROOT, "results_1_to_5", "result5", "source_current_core", "impress_global_marker_thresholds.rds"))
  MARKERS <- list(CD8 = c("CD8A", "CD8B"), CD163 = "CD163", PDL1 = "CD274", MKI67 = "MKI67")
  DENOM <- c("CD8A", "CD8B", "CD163", "CD274", "MKI67"); COMPARTMENTS <- c("Malignant", "Stromal", "Immune")
  map_compartment <- function(x) ifelse(x == "ECM1+ Malignant", "Malignant",
    ifelse(x %in% c("ACTA2+ Myoepi", "Firoblast", "Fibroblast", "VWF+ Endothelial"), "Stromal",
      ifelse(x %in% c("B Cells", "CD4 T", "IRF7+ DC", "Macrophage", "Plasma"), "Immune", NA_character_)))
  marker_features <- function(pos, compartment, inside) {
    out <- list(); ct <- compartment[inside]
    for (marker in names(MARKERS)) {p <- pos[[marker]][inside]; n_all <- sum(p, na.rm = TRUE)
      for (comp in COMPARTMENTS) {use <- ct == comp & !is.na(ct); n <- sum(use); np <- sum(p[use])
        out[[paste0(marker, "_areaRatio_", comp)]] <- if (n > 0) np / n else NA_real_
        out[[paste0(marker, "_prop_", comp)]] <- if (n_all > 0) np / n_all else 0}}
    out}
  clinical <- read.csv(file.path(IMPRESS, "cohort_meta.csv"), check.names = FALSE)
  truth <- setNames(clinical$pCR, sprintf("HER2_%03d", as.integer(clinical[["Unique ID"]])))
  rds <- list.files(file.path(RAW, "seurat_objects"), "_Seurat[.]rds$", full.names = TRUE)
  sid_rds <- sub("^.*(HER2_[0-9]+)_Seurat[.]rds$", "\\1", basename(rds)); keep <- sid_rds != "HER2_086"
  rds <- rds[keep]; sid_rds <- sid_rds[keep]; rows <- list()
  for (i in seq_along(rds)) {sid <- sid_rds[i]; rr <- rois[rois$sid == sid, ]; if (!nrow(rr)) next
    o <- readRDS(rds[i]); md <- o@meta.data
    counts <- GetAssayData(o, assay = "RNA", layer = "counts"); counts <- counts[rownames(counts) != "cell-id", , drop = FALSE]
    lib <- Matrix::colSums(counts)
    expr <- matrix(0, ncol(counts), length(DENOM), dimnames = list(colnames(counts), DENOM)); have <- intersect(DENOM, rownames(counts))
    expr[, have] <- t(log1p(sweep(as.matrix(counts[have, , drop = FALSE]), 2, lib / 1e4, "/")))
    pos <- lapply(MARKERS, function(gs) Reduce(`|`, lapply(gs, function(g) expr[, g] >= thresholds[[g]])))
    comp <- map_compartment(md$cell_type)
    for (j in seq_len(nrow(rr))) {
      inside <- abs(md$x_centroid * 1.253 - rr$X_Coord_um[j]) <= rr$box_um[j] / 2 & abs(md$y_centroid * 1.253 - rr$Y_Coord_um[j]) <= rr$box_um[j] / 2
      if (sum(inside) < 30) next
      rows[[length(rows) + 1L]] <- data.frame(sid = sid, method = rr$method[j], truth = truth[[sid]], n_cells = sum(inside),
        as.data.frame(marker_features(pos, comp, inside), check.names = FALSE), check.names = FALSE)}
    rm(o, counts, expr); gc(verbose = FALSE); message("features ", i, "/", length(rds), ": ", sid)}
  write.csv(do.call(rbind, rows), feat_file, row.names = FALSE)
}
features <- read.csv(feat_file, check.names = FALSE)

# 3. Leave-one-patient-out LASSO, 50 repeats (functions copied from result5_lasso_models.R).
candidate <- grep("_(areaRatio|prop)_", names(features), value = TRUE); stopifnot(length(candidate) == 24L)
lambda_grid <- 10^seq(-3, 1, length.out = 30)
weights_balanced <- function(y) {tab <- table(y); as.numeric(length(y) / (2 * tab[as.character(y)]))}
make_folds <- function(y, k, seed) {set.seed(seed); f <- integer(length(y)); for (v in sort(unique(y))) {z <- sample(which(y == v)); f[z] <- rep(seq_len(k), length.out = length(z))}; f}
fit_scaler <- function(x) {s <- apply(x, 2, sd); s[!is.finite(s) | s == 0] <- 1; list(mean = colMeans(x), sd = s)}
apply_scaler <- function(x, s) sweep(sweep(x, 2, s$mean, "-"), 2, s$sd, "/")
auc_value <- function(y, p) as.numeric(pROC::auc(pROC::roc(y, p, levels = c(0, 1), direction = "<", quiet = TRUE)))
tune_lambda <- function(x, y, seed) {fold <- make_folds(y, 5L, seed); pred <- matrix(NA_real_, nrow(x), length(lambda_grid))
  for (f in seq_len(max(fold))) {tr <- which(fold != f); va <- which(fold == f); sc <- fit_scaler(x[tr, , drop = FALSE])
    fit <- glmnet(apply_scaler(x[tr, , drop = FALSE], sc), y[tr], family = "binomial", alpha = 1, lambda = lambda_grid,
      weights = weights_balanced(y[tr]), standardize = FALSE)
    pred[va, ] <- predict(fit, apply_scaler(x[va, , drop = FALSE], sc), s = lambda_grid, type = "response")}
  score <- vapply(seq_along(lambda_grid), function(j) auc_value(y, pred[, j]), numeric(1))
  max(lambda_grid[which(score == max(score, na.rm = TRUE))])}
fit_predict <- function(xtr, ytr, xte, lambda) {sc <- fit_scaler(xtr)
  fit <- glmnet(apply_scaler(xtr, sc), ytr, family = "binomial", alpha = 1, lambda = lambda, weights = weights_balanced(ytr), standardize = FALSE)
  as.numeric(predict(fit, apply_scaler(xte, sc), s = lambda, type = "response"))}
run_method <- function(m) {
  cache <- file.path(DATA, paste0("S7_objective_checkpoint_", m, ".rds"))
  if (file.exists(cache)) {z <- readRDS(cache); if (max(z$repeat_id) >= N_REPEATS) return(z)}
  d <- features[features$method == m, ]; d <- d[order(d$sid), ]
  d[candidate] <- lapply(d[candidate], function(z) replace(z, is.na(z), 0))
  x <- as.matrix(d[, candidate]); storage.mode(x) <- "double"; y <- as.integer(d$truth); rows <- list()
  for (r in seq_len(N_REPEATS)) {p <- rep(NA_real_, nrow(x))
    for (test in seq_len(nrow(x))) {tr <- setdiff(seq_len(nrow(x)), test)
      p[test] <- fit_predict(x[tr, , drop = FALSE], y[tr], x[test, , drop = FALSE], tune_lambda(x[tr, , drop = FALSE], y[tr], r * 10000L + test))}
    rows[[r]] <- data.frame(method = m, repeat_id = r, n = length(y), model = "All 24: LASSO", auc = auc_value(y, p))
    saveRDS(do.call(rbind, rows), cache); message(m, " repeat ", r, "/", N_REPEATS)}
  do.call(rbind, rows)}
auc <- do.call(rbind, parallel::mclapply(OBJECTIVES, run_method, mc.cores = 4L))
write.csv(auc, file.path(DATA, "S7_objective_auc_by_repeat.csv"), row.names = FALSE)
print(aggregate(auc ~ method, auc, median))
