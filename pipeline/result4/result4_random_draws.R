#!/usr/bin/env Rscript

# Fig. 4c-e: the Random comparator drawn 20 times. Each draw picks one eligible window per section and goes
# through the same classifier (result4_noD_analysis.R) and SCAN-B C-index (result4_scanb_cindex.R).
# Output: results_1_to_5/result4/random_draws/

suppressPackageStartupMessages({
  library(rhdf5)
  library(Matrix)
  library(edgeR)
  library(randomForest)
  library(pROC)
  library(survival)
  library(parallel)
})

source("paths.R")
root <- data_root
out <- file.path(root, "results_1_to_5", "result4", "random_draws")
ilc <- file.path(root, "ILC")
sb <- file.path(ilc, "ilc_data")
grid_root <- file.path(root, "github", "local_data", "roiscope_grid_runs", "ilc")
dir.create(out, recursive = TRUE, showWarnings = FALSE)

N_DRAWS <- 20L
REPS <- 50L
NFOLD <- 3L
TOP_K <- 100L
class_levels <- c("NSE", "P")
cores <- max(1L, min(N_DRAWS, parallel::detectCores() - 2L))

gt <- read.csv(file.path(ilc, "ilc_subtype_ground_truth.csv"))
gt <- gt[gt$subtype %in% class_levels, ]
samples <- sort(gt$sample)
y <- factor(setNames(gt$subtype, gt$sample)[samples], levels = class_levels)

# 1. windows
draws <- do.call(rbind, lapply(samples, function(sid) {
  grid <- new_names(read.csv(gzfile(file.path(grid_root, sid, "grid_scores.csv.gz")),
    check.names = FALSE))
  eligible <- which(grid$eligible & is.finite(grid$D) & grid$tissue_coverage >= 1 - 1e-12)
  set.seed(20261215L + as.integer(sub("^ST", "", sid)))
  # ST50 has a single eligible window, so every draw reuses it
  pick <- eligible[sample.int(length(eligible), N_DRAWS,
    replace = length(eligible) < N_DRAWS)]
  data.frame(sample_id = sid, draw = seq_len(N_DRAWS), n_eligible = length(eligible),
    X_Coord = grid$X_Coord[pick], Y_Coord = grid$Y_Coord[pick], box_um = grid$box_um[pick])
}))
write.csv(draws, file.path(out, "random_windows.csv"), row.names = FALSE)

# 2. pseudobulk of every draw
spots <- read.csv(file.path(sb, "bc_spots_um.csv"))
genes <- rownames(new_names(readRDS(file.path(ilc, "surv_roi_pseudobulk.rds"))$pseudobulk)$whole_section)
read_h5_counts <- function(sid) {
  file <- file.path(sb, "h5_all", paste0(sid, "_filtered_feature_bc_matrix.h5"))
  Matrix::sparseMatrix(
    i = h5read(file, "matrix/indices") + 1L, p = h5read(file, "matrix/indptr"),
    x = as.numeric(h5read(file, "matrix/data")), dims = h5read(file, "matrix/shape"),
    dimnames = list(make.unique(h5read(file, "matrix/features/name")),
      h5read(file, "matrix/barcodes")))
}
pseudobulk <- replicate(N_DRAWS, matrix(0, length(genes), length(samples),
  dimnames = list(genes, samples)), simplify = FALSE)
for (sid in samples) {
  counts <- read_h5_counts(sid)
  sp <- spots[spots$sample_id == sid, ]
  for (d in seq_len(N_DRAWS)) {
    w <- draws[draws$sample_id == sid & draws$draw == d, ]
    keep <- abs(sp$x_um - w$X_Coord) <= w$box_um / 2 & abs(sp$y_um - w$Y_Coord) <= w$box_um / 2
    barcodes <- intersect(sp$barcode[keep], colnames(counts))
    if (length(barcodes) < 30) stop(sid, " draw ", d, ": fewer than 30 spots")
    total <- Matrix::rowSums(counts[, barcodes, drop = FALSE])[genes]
    total[is.na(total)] <- 0
    pseudobulk[[d]][, sid] <- total
  }
}

# 3. subtype classifier, on the folds of result4_noD_analysis.R
folds <- sapply(seq_len(REPS), function(r) {
  set.seed(710000L + r)
  f <- integer(length(y))
  for (level in class_levels) {
    index <- which(y == level)
    f[index] <- sample(rep(seq_len(NFOLD), length.out = length(index)))
  }
  f
})
f_stat <- function(x, g) {
  design <- model.matrix(~g)
  fit <- lm.fit(design, x)
  rss <- colSums(fit$residuals^2)
  total <- colSums(sweep(x, 2, colMeans(x))^2)
  ((total - rss) / (ncol(design) - 1)) / (rss / (nrow(x) - ncol(design)))
}
auc_of <- function(truth, p)
  as.numeric(auc(roc(truth, p, levels = class_levels, direction = "<", quiet = TRUE)))

cv_draw <- function(d) {
  m <- pseudobulk[[d]]
  do.call(rbind, lapply(seq_len(REPS), function(r) {
    probability <- rep(NA_real_, length(y))
    for (k in seq_len(NFOLD)) {
      test <- which(folds[, r] == k)
      train <- which(folds[, r] != k)
      keep <- filterByExpr(DGEList(m[, train], group = y[train]), group = y[train])
      train_x <- t(log2(cpm(m[keep, train]) + 1))
      test_x <- t(log2(cpm(m[keep, test, drop = FALSE]) + 1))
      top <- order(-f_stat(train_x, y[train]))[seq_len(min(TOP_K, ncol(train_x)))]
      set.seed(910000L + (100L + d) * 100000L + r * 100L + k)
      fit <- randomForest(train_x[, top], y[train], ntree = 500)
      probability[test] <- predict(fit, test_x[, top, drop = FALSE], type = "prob")[, "P"]
    }
    data.frame(draw = d, repeat_id = r, sample_id = samples, truth = as.character(y),
      probability = probability)
  }))
}
oof <- do.call(rbind, mclapply(seq_len(N_DRAWS), cv_draw, mc.cores = cores))
write.csv(oof, file.path(out, "random_oof_predictions.csv"), row.names = FALSE)
cv_auc <- do.call(rbind, lapply(split(oof, list(oof$draw, oof$repeat_id)), function(z)
  data.frame(draw = z$draw[1], repeat_id = z$repeat_id[1], AUC = auc_of(z$truth, z$probability))))
cv_auc <- cv_auc[order(cv_auc$draw, cv_auc$repeat_id), ]
write.csv(cv_auc, file.path(out, "random_cv_auc.csv"), row.names = FALSE)
message("Cross-validation done")

# 4. SCAN-B transfer and C-index
environment <- new.env()
load(file.path(sb, "SCANB.9206.genematrix_noNeg.Rdata"), envir = environment)
scanb <- get(ls(environment)[1], environment)
rm(environment)
annotation <- read.delim(file.path(sb, "Gene.ID.ann.txt"))
symbols <- annotation$HGNC[match(rownames(scanb), annotation$Gene.ID)]
valid <- !is.na(symbols) & symbols != "" & !duplicated(symbols)
scanb <- scanb[valid, ]
rownames(scanb) <- symbols[valid]
metadata <- read.csv(file.path(sb, "SCANB_ILC_853_metadata.csv"), check.names = FALSE)
scanb_log <- log2(scanb[, metadata$GEX.assay] + 1)
rm(scanb)
invisible(gc())
z_rows <- function(x) {
  z <- t(scale(t(x)))
  z[!is.finite(z)] <- 0
  z
}
transfer_draw <- function(d) {
  m <- pseudobulk[[d]]
  dge <- DGEList(m)
  candidate <- intersect(rownames(dge)[filterByExpr(dge)], rownames(scanb_log))
  train_z <- z_rows(log2(cpm(m[candidate, ]) + 1))
  test_z <- z_rows(scanb_log[candidate, ])
  selected <- rownames(train_z)[order(-f_stat(t(train_z), y))[seq_len(min(TOP_K, length(candidate)))]]
  sapply(1:10, function(block) {
    probability <- rep(0, ncol(test_z))
    for (forest_id in 1:50) {
      set.seed((block - 1L) * 50L + forest_id)
      fit <- randomForest(t(train_z[selected, ]), y, ntree = 1000)
      probability <- probability + predict(fit, t(test_z[selected, ]), type = "prob")[, "P"]
    }
    probability / 50
  })
}
transfer <- mclapply(seq_len(N_DRAWS), transfer_draw, mc.cores = cores)
endpoints <- list(OS = c("OS_days", "OS_event"), RFI = c("RFi_days", "RFi_event"))
cindex <- do.call(rbind, lapply(seq_len(N_DRAWS), function(d) do.call(rbind, lapply(1:10, function(block) {
  p <- transfer[[d]][, block]
  do.call(rbind, lapply(names(endpoints), function(ep) {
    time <- metadata[[endpoints[[ep]][1]]] / 365.25
    event <- metadata[[endpoints[[ep]][2]]]
    k <- is.finite(time) & is.finite(event) & is.finite(p) & time > 0
    g <- factor(ifelse(p >= 0.5, "P", "NSE"), levels = class_levels)
    data.frame(draw = d, repeat_id = block, endpoint = ep,
      cindex = as.numeric(summary(coxph(Surv(time[k], event[k]) ~ g[k]))$concordance[1]))
  }))
}))))
write.csv(cindex, file.path(out, "random_scanb_cindex.csv"), row.names = FALSE)

# 5. per-draw metrics of Fig. 4e: ensemble AUC and recall from the mean out-of-fold
# probability, median C-index over transfer blocks
ens <- aggregate(probability ~ draw + sample_id + truth, oof, mean)
metrics <- do.call(rbind, lapply(seq_len(N_DRAWS), function(d) {
  z <- ens[ens$draw == d, ]
  ci <- cindex[cindex$draw == d, ]
  data.frame(draw = d, AUC = auc_of(z$truth, z$probability),
    P_recall = mean(z$probability[z$truth == "P"] >= 0.5),
    NSE_recall = mean(z$probability[z$truth == "NSE"] < 0.5),
    C_OS = median(ci$cindex[ci$endpoint == "OS"]),
    C_RFI = median(ci$cindex[ci$endpoint == "RFI"]))
}))
write.csv(metrics, file.path(out, "random_draw_metrics.csv"), row.names = FALSE)
print(summary(metrics[-1]))
message("Saved Result 4 random draws to: ", out)
