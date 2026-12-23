# Random comparator for the TransNEO pCR models (Supplementary Fig. 10a) drawn 20 times
# instead of once. Each draw picks one window per slide uniformly from the same eligible
# windows (at least 30 cells) as the Random ROI of transneo_roi_coordinates.R; the 24
# features and the LASSO are those of transneo_features.R and transneo_validation.R
# (scClassify labels), read from those scripts so that they cannot drift apart.
# Draw 0 is the published Random ROI and must reproduce its features.
# Output: transneo/ghist/validation_scc/random_draws/
#   random_windows.csv, random_features.csv, random_lasso_auc_by_repeat.csv
suppressPackageStartupMessages({ library(Matrix); library(glmnet); library(pROC); library(parallel) })
source("paths.R")
ROOT <- data_root
LABELS <- "scc"; SFX <- "_scc"
GH <- file.path(ROOT, "transneo", "ghist"); CELLS <- file.path(GH, "cells")
OUT <- file.path(GH, "validation_scc", "random_draws"); dir.create(OUT, recursive = TRUE, showWarnings = FALSE)
N_DRAWS <- 20L; N_REPEATS <- 50L; MIN_CELLS <- 30L
lines_between <- function(file, from, to) { L <- readLines(file); L[grep(from, L)[1]:(grep(to, L)[1] - 1)] }
eval(parse(text = lines_between("transneo/transneo_features.R", "^MARKERS <-", "^clin <-")))
thr <- readRDS(file.path(GH, "transneo_marker_thresholds_scc.rds"))
clin <- read.csv(file.path(ROOT, "transneo", "clinical", "her2pos_slides_with_pcr.csv"))
response <- setNames(as.integer(clin$pCR == "pCR"), as.character(clin$Slide.ID))
mf <- new_names(read.csv(file.path(GH, "transneo_24_feature_model_input_scc.csv"), check.names = FALSE))
mf <- mf[!is.na(mf$truth), ]
ids <- sort(unique(as.character(mf$sid)))
rois <- new_names(read.csv(file.path(GH, "transneo_roiscope_roi_coordinates_scc.csv")))
grid_root <- file.path(ROOT, "github", "local_data", "roiscope_grid_runs", "transneo_scc")
slide_seed <- function(sid) { v <- utf8ToInt(sid); 20261215L + sum(v * seq_along(v)) }

windows <- list(); rows <- list()
for (sid in ids) {
  grid <- new_names(read.csv(gzfile(file.path(grid_root, sid, "grid_scores.csv.gz")), check.names = FALSE))
  eligible <- which(as.logical(grid$eligible) & is.finite(grid$D) & grid$D >= MIN_CELLS)
  set.seed(slide_seed(sid))
  pick <- eligible[sample.int(length(eligible), N_DRAWS, replace = length(eligible) < N_DRAWS)]
  pub <- rois[rois$sid == sid & rois$method == "Random", ]
  w <- data.frame(sid = sid, draw = 0:N_DRAWS, n_eligible = length(eligible),
    X_Coord_um = c(pub$X_Coord_um, grid$X_Coord[pick]), Y_Coord_um = c(pub$Y_Coord_um, grid$Y_Coord[pick]),
    box_um = c(pub$box_um, grid$box_um[pick]))
  windows[[sid]] <- w
  md <- read_cells(sid); e <- read_markers(file.path(CELLS, sid), nrow(md))
  is_pos <- function(x) e[, x] >= thr[[x]] & e[, x] > 0
  marker_positive <- lapply(MARKERS, function(g) Reduce(`|`, lapply(g, is_pos)))
  comp <- map_compartment(md$cell_type)
  for (k in seq_len(nrow(w))) {
    inside <- abs(md$x_um - w$X_Coord_um[k]) <= w$box_um[k] / 2 & abs(md$y_um - w$Y_Coord_um[k]) <= w$box_um[k] / 2
    rows[[length(rows) + 1]] <- data.frame(sid = sid, draw = w$draw[k], truth = response[[sid]], n_cells = sum(inside),
      as.data.frame(marker_features(marker_positive, NULL, comp, inside), check.names = FALSE), check.names = FALSE)
  }
  message(sid)
}
feat <- do.call(rbind, rows)
write.csv(do.call(rbind, windows), file.path(OUT, "random_windows.csv"), row.names = FALSE)
write.csv(feat, file.path(OUT, "random_features.csv"), row.names = FALSE)

eval(parse(text = lines_between("transneo/transneo_validation.R", "^candidate_features <-", "^run_method <-")))
pub <- mf[mf$method == "Random", ]; pub <- pub[order(pub$sid), ]
d0 <- feat[feat$draw == 0, ]; d0 <- d0[match(pub$sid, d0$sid), ]
stopifnot(isTRUE(all.equal(as.matrix(pub[candidate_features]), as.matrix(d0[candidate_features]), check.attributes = FALSE)))

run_draw <- function(dr) {
  d <- feat[feat$draw == dr & feat$n_cells >= MIN_CELLS, ]; d <- d[order(d$sid), ]
  d[candidate_features] <- lapply(d[candidate_features], function(z) replace(z, is.na(z), 0))
  x <- as.matrix(d[, candidate_features]); storage.mode(x) <- "double"; y <- as.integer(d$truth)
  do.call(rbind, lapply(seq_len(N_REPEATS), function(r) {
    pred <- vapply(seq_len(nrow(x)), function(test) { tr <- setdiff(seq_len(nrow(x)), test)
      fit_predict(x[tr, , drop = FALSE], y[tr], x[test, , drop = FALSE], tune_lambda(x[tr, , drop = FALSE], y[tr], r * 10000L + test)) },
      numeric(1))
    data.frame(draw = dr, repeat_id = r, n = length(y), auc = auc_value(y, pred)) }))
}
auc <- do.call(rbind, mclapply(seq_len(N_DRAWS), run_draw, mc.cores = max(1L, detectCores() - 2L)))
write.csv(auc, file.path(OUT, "random_lasso_auc_by_repeat.csv"), row.names = FALSE)
m <- tapply(auc$auc, auc$draw, median)
cat(sprintf("Median AUC per draw: median %.3f, range %.3f-%.3f\n", median(m), min(m), max(m)))
