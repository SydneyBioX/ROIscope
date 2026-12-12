#!/usr/bin/env Rscript

# Result 4 no-D validation.
# Uses the same settings as the established runs:
#   - top 100 genes selected inside each training fold
#   - random forest, 500 trees
#   - stratified 3-fold CV repeated with seeds 1:50
#   - SCAN-B transfer averaged over 10 blocks x 50 forests (1000 trees)

suppressPackageStartupMessages({
  library(edgeR)
  library(randomForest)
  library(pROC)
  library(parallel)
})

source("paths.R")
root <- data_root
out <- file.path(root, "results_1_to_5", "result4")
ilc <- file.path(root, "ILC")
sb <- file.path(ilc, "ilc_data")
dir.create(out, recursive = TRUE, showWarnings = FALSE)

PRIMARY <- "Imol"
METHODS <- c("Imol", "Rmol", "Rmorph", "Rmol+Rmorph",
  "whole_section", "S2omics", "Random")
REPS <- 50L
NFOLD <- 3L
TOP_K <- 100L
force_rebuild <- identical(tolower(Sys.getenv("RESULT4_FORCE_REBUILD", "false")),
  "true")

base_pb <- new_names(readRDS(file.path(ilc, "surv_roi_pseudobulk.rds"))$pseudobulk)
masked_pb_file <- file.path(out, "masked_roi_pseudobulk.rds")
if (!file.exists(masked_pb_file))
  stop("Run result4_masked_rebuild.R before Result 4 validation")
nod_pb <- new_names(readRDS(masked_pb_file))
method_matrix <- list(
  Imol = nod_pb$Imol,
  Rmol = nod_pb$Rmol,
  Rmorph = nod_pb$Rmorph,
  `Rmol+Rmorph` = nod_pb$`Rmol+Rmorph`,
  whole_section = base_pb$whole_section,
  S2omics = nod_pb$S2omics,
  Random = nod_pb$Random)

gt <- read.csv(file.path(ilc, "ilc_subtype_ground_truth.csv"),
  stringsAsFactors = FALSE)
gt <- gt[gt$subtype %in% c("NSE", "P"), ]
label_map <- setNames(gt$subtype, gt$sample)
class_levels <- c("NSE", "P")

# Every method is evaluated on the identical patient set and identical folds.
# The current tissue-covered Random control restores ST50, so this must be all
# 22 published NSE/P samples.
available_by_method <- lapply(method_matrix, function(x)
  intersect(colnames(x)[colSums(x) > 0], names(label_map)))
common_samples <- sort(Reduce(intersect, available_by_method))
if (length(common_samples) != 22L)
  stop("Matched Panel C cohort has ", length(common_samples),
    " patients; expected 22. Missing: ",
    paste(setdiff(names(label_map), common_samples), collapse = ", "))
common_y <- factor(label_map[common_samples], levels = class_levels)
fold_assignments <- matrix(NA_integer_, nrow = length(common_samples),
  ncol = REPS, dimnames = list(common_samples, paste0("run", seq_len(REPS))))
for (repeat_id in seq_len(REPS)) {
  # Each run has its own independent RNG seed, while the resulting partition
  # is shared across all ROI methods for a paired method comparison.
  set.seed(710000L + repeat_id)
  for (level in class_levels) {
    index <- which(common_y == level)
    fold_assignments[index, repeat_id] <- sample(rep(seq_len(NFOLD),
      length.out = length(index)))
  }
}
write.csv(data.frame(sample_id = common_samples, subtype = common_y,
  fold_assignments, check.names = FALSE),
  file.path(out, "matched_nested_cv_fold_assignments.csv"), row.names = FALSE)

f_stat <- function(x, y) {
  design <- model.matrix(~y)
  n <- nrow(x)
  k <- ncol(design)
  fit <- lm.fit(design, x)
  rss <- colSums(fit$residuals^2)
  total <- colSums(sweep(x, 2, colMeans(x))^2)
  ((total - rss) / (k - 1)) / (rss / (n - k))
}
auprc <- function(y, probability) {
  order_index <- order(probability, decreasing = TRUE)
  positive <- y[order_index] == "P"
  tp <- cumsum(positive)
  fp <- cumsum(!positive)
  precision <- tp / (tp + fp)
  recall <- tp / sum(positive)
  recall <- c(0, recall)
  precision <- c(precision[1], precision)
  sum(diff(recall) * (head(precision, -1) + tail(precision, -1)) / 2)
}
metrics <- function(y, probability) {
  predicted <- factor(ifelse(probability >= 0.5, "P", "NSE"),
    levels = class_levels)
  tp <- sum(y == "P" & predicted == "P")
  tn <- sum(y == "NSE" & predicted == "NSE")
  fp <- sum(y == "NSE" & predicted == "P")
  fn <- sum(y == "P" & predicted == "NSE")
  sensitivity <- tp / (tp + fn)
  specificity <- tn / (tn + fp)
  precision <- ifelse(tp + fp == 0, 0, tp / (tp + fp))
  f1 <- ifelse(precision + sensitivity == 0, 0,
    2 * precision * sensitivity / (precision + sensitivity))
  denominator <- sqrt((tp + fp) * (tp + fn) * (tn + fp) * (tn + fn))
  mcc <- ifelse(denominator == 0, 0,
    (tp * tn - fp * fn) / denominator)
  c(
    AUC = as.numeric(pROC::auc(pROC::roc(y, probability,
      levels = class_levels, direction = "<", quiet = TRUE))),
    AUPRC = auprc(y, probability),
    bAcc = (sensitivity + specificity) / 2,
    Sens = sensitivity,
    Spec = specificity,
    F1 = f1,
    MCC = mcc)
}

cv_one <- function(method) {
  matrix_counts <- method_matrix[[method]]
  samples <- common_samples
  y <- common_y
  matrix_counts <- matrix_counts[, samples, drop = FALSE]
  result <- matrix(NA_real_, REPS, 7L,
    dimnames = list(NULL,
      c("AUC", "AUPRC", "bAcc", "Sens", "Spec", "F1", "MCC")))
  prediction_rows <- vector("list", REPS)

  for (repeat_id in seq_len(REPS)) {
    fold <- fold_assignments[, repeat_id]
    probability <- rep(NA_real_, length(y))
    for (fold_id in seq_len(NFOLD)) {
      test <- which(fold == fold_id)
      train <- which(fold != fold_id)
      # All filtering and supervised feature ranking are fitted using the
      # training patients only. Held-out counts are transformed only after the
      # retained training-gene set has been fixed.
      train_counts <- matrix_counts[, train, drop = FALSE]
      test_counts <- matrix_counts[, test, drop = FALSE]
      train_dge <- edgeR::DGEList(train_counts, group = y[train])
      keep_gene <- edgeR::filterByExpr(train_dge, group = y[train])
      if (sum(keep_gene) < 2L)
        stop(method, " run ", repeat_id, " fold ", fold_id,
          ": fewer than two training-filtered genes")
      train_x <- t(log2(edgeR::cpm(train_counts[keep_gene, , drop = FALSE]) + 1))
      test_x <- t(log2(edgeR::cpm(test_counts[keep_gene, , drop = FALSE]) + 1))
      ranking <- order(-f_stat(train_x, y[train]))
      genes <- ranking[seq_len(min(TOP_K, ncol(train_x)))]
      set.seed(910000L + match(method, METHODS) * 100000L +
        repeat_id * 100L + fold_id)
      fit <- randomForest::randomForest(
        train_x[, genes, drop = FALSE], y[train], ntree = 500)
      probability[test] <- predict(fit, test_x[, genes, drop = FALSE],
        type = "prob")[, "P"]
    }
    result[repeat_id, ] <- metrics(y, probability)
    prediction_rows[[repeat_id]] <- data.frame(
      method = method, repeat_id = repeat_id, sample_id = samples,
      truth = as.character(y), probability = probability)
  }
  message(method, ": internal validation complete (n = ", length(y), ")")
  list(
    metrics = data.frame(method = method, repeat_id = seq_len(REPS),
      as.data.frame(result), check.names = FALSE),
    predictions = do.call(rbind, prediction_rows))
}

metrics_file <- file.path(out, "matched_nested_internal_cv_metrics.csv")
predictions_file <- file.path(out, "matched_nested_internal_oof_predictions.csv")
if (force_rebuild || !file.exists(metrics_file) || !file.exists(predictions_file)) {
  detected_cores <- suppressWarnings(parallel::detectCores())
  if (!is.finite(detected_cores)) detected_cores <- 2L
  n_cores <- min(length(METHODS), max(1L, detected_cores - 1L))
  validation <- parallel::mclapply(METHODS, cv_one, mc.cores = n_cores)
  write.csv(do.call(rbind, lapply(validation, `[[`, "metrics")),
    metrics_file, row.names = FALSE)
  write.csv(do.call(rbind, lapply(validation, `[[`, "predictions")),
    predictions_file, row.names = FALSE)
}

# Patient-bootstrap uncertainty for the ensemble out-of-fold prediction. The
# same stratified patient resamples are used for every method.
prediction_data <- new_names(read.csv(predictions_file, stringsAsFactors = FALSE))
mean_oof <- aggregate(probability ~ method + sample_id + truth,
  prediction_data, mean)
set.seed(20261013)
bootstrap_indices <- replicate(5000L, unlist(lapply(class_levels, function(level) {
  rows <- which(common_y == level)
  sample(rows, length(rows), replace = TRUE)
})), simplify = FALSE)
bootstrap_rows <- lapply(METHODS, function(method) {
  z <- mean_oof[mean_oof$method == method, ]
  z <- z[match(common_samples, z$sample_id), ]
  estimate <- as.numeric(pROC::auc(pROC::roc(common_y, z$probability,
    levels = class_levels, direction = "<", quiet = TRUE)))
  values <- vapply(bootstrap_indices, function(index)
    as.numeric(pROC::auc(pROC::roc(common_y[index], z$probability[index],
      levels = class_levels, direction = "<", quiet = TRUE))), numeric(1))
  data.frame(method = method, n = length(common_samples), AUC = estimate,
    lower_95 = unname(quantile(values, 0.025, na.rm = TRUE)),
    upper_95 = unname(quantile(values, 0.975, na.rm = TRUE)))
})
write.csv(do.call(rbind, bootstrap_rows),
  file.path(out, "matched_nested_patient_bootstrap_auc.csv"), row.names = FALSE)

# Stable full-cohort features for the primary-method heatmap and audit trail.
primary_counts <- method_matrix[[PRIMARY]]
primary_samples <- intersect(colnames(primary_counts)[colSums(primary_counts) > 0],
  names(label_map))
primary_y <- factor(label_map[primary_samples], levels = class_levels)
primary_dge <- edgeR::DGEList(primary_counts[, primary_samples, drop = FALSE])
primary_dge <- primary_dge[edgeR::filterByExpr(primary_dge), ]
primary_logcpm <- log2(edgeR::cpm(primary_dge) + 1)
primary_ranking <- order(-f_stat(t(primary_logcpm), primary_y))
primary_genes <- rownames(primary_logcpm)[
  primary_ranking[seq_len(min(TOP_K, nrow(primary_logcpm)))]]
write.csv(data.frame(rank = seq_along(primary_genes), gene = primary_genes),
  file.path(out, "masked_primary_I_top100_genes.csv"), row.names = FALSE)
saveRDS(list(expression = primary_logcpm, subtype = primary_y,
  top_genes = primary_genes),
  file.path(out, "masked_primary_I_heatmap_data.rds"))

# Reuse the established SCAN-B run only for the whole section; every ROI strategy, S2omics
# included, is retrained here. Strategies already in the cache are not rerun.
base_scanb <- new_names(readRDS(file.path(ilc, "scanb_pprob_reps.rds")))
masked_scanb_file <- file.path(out,
  "masked_roiscope_scanb_reps_matched_random.rds")

roi_methods <- c("Imol", "Rmol", "Rmorph", "Rmol+Rmorph", "Random", "S2omics")
masked_scanb <- if (!force_rebuild && file.exists(masked_scanb_file)) new_names(readRDS(masked_scanb_file))
todo <- setdiff(roi_methods, dimnames(masked_scanb)[[2]])

if (length(todo)) {
  message("Loading SCAN-B expression matrix for masked ROI transfer...")
  environment <- new.env()
  load(file.path(sb, "SCANB.9206.genematrix_noNeg.Rdata"), envir = environment)
  scanb <- get(ls(environment)[1], environment)
  rm(environment)
  annotation <- read.delim(file.path(sb, "Gene.ID.ann.txt"),
    stringsAsFactors = FALSE)
  symbols <- annotation$HGNC[match(rownames(scanb), annotation$Gene.ID)]
  valid <- !is.na(symbols) & symbols != "" & !duplicated(symbols)
  scanb <- scanb[valid, ]
  rownames(scanb) <- symbols[valid]
  metadata <- read.csv(file.path(sb, "SCANB_ILC_853_metadata.csv"),
    check.names = FALSE)
  scanb <- scanb[, metadata$GEX.assay]
  scanb_log <- log2(scanb + 1)
  z_rows <- function(x) {
    z <- t(scale(t(x)))
    z[!is.finite(z)] <- 0
    z
  }

  transfer_one <- function(method) {
    matrix_counts <- method_matrix[[method]]
    samples <- intersect(colnames(matrix_counts)[colSums(matrix_counts) > 0],
      gt$sample)
    dge <- edgeR::DGEList(matrix_counts[, samples, drop = FALSE])
    dge <- dge[edgeR::filterByExpr(dge), ]
    candidate <- intersect(rownames(dge), rownames(scanb_log))
    train_z <- z_rows(log2(edgeR::cpm(
      matrix_counts[candidate, samples, drop = FALSE]) + 1))
    test_z <- z_rows(scanb_log[candidate, , drop = FALSE])
    y <- factor(label_map[samples], levels = class_levels)
    selected <- rownames(train_z)[order(-f_stat(t(train_z), y))[
      seq_len(min(TOP_K, length(candidate)))]]
    write.csv(data.frame(rank = seq_along(selected), gene = selected),
      file.path(out, paste0("masked_", gsub("[+]", "_plus_", method),
        "_SCANB_top100_genes.csv")), row.names = FALSE)
    result <- matrix(NA_real_, ncol(test_z), 10L,
      dimnames = list(colnames(test_z), paste0("rep", 1:10)))
    for (block in 1:10) {
      probability <- rep(0, ncol(test_z))
      for (forest_id in 1:50) {
        seed <- (block - 1L) * 50L + forest_id
        set.seed(seed)
        fit <- randomForest::randomForest(
          t(train_z[selected, , drop = FALSE]), y, ntree = 1000)
        probability <- probability + predict(fit,
          t(test_z[selected, , drop = FALSE]), type = "prob")[, "P"]
      }
      result[, block] <- probability / 50
      message(method, " SCAN-B block ", block, "/10 complete")
    }
    result
  }
  detected_cores <- suppressWarnings(parallel::detectCores())
  if (!is.finite(detected_cores)) detected_cores <- 2L
  transfer <- parallel::mclapply(todo, transfer_one,
    mc.cores = min(length(todo), max(1L, detected_cores - 1L)))
  names(transfer) <- todo
  previous <- masked_scanb
  masked_scanb <- array(NA_real_, c(ncol(scanb_log), length(roi_methods), 10L),
    dimnames = list(colnames(scanb_log), roi_methods, paste0("rep", 1:10)))
  for (method in setdiff(roi_methods, todo))
    masked_scanb[, method, ] <- previous[colnames(scanb_log), method, ]
  for (method in todo) masked_scanb[, method, ] <- transfer[[method]]
  saveRDS(masked_scanb, masked_scanb_file)
  rm(scanb, scanb_log, transfer)
  gc()
}

metadata <- read.csv(file.path(sb, "SCANB_ILC_853_metadata.csv"),
  check.names = FALSE)
combined <- array(NA_real_, c(nrow(metadata), length(METHODS), 10L),
  dimnames = list(metadata$GEX.assay, METHODS, paste0("rep", 1:10)))
combined[, roi_methods, ] <- masked_scanb[metadata$GEX.assay, roi_methods, ]
combined[, "whole_section", ] <- base_scanb[metadata$GEX.assay, "whole_section", ]
saveRDS(combined, file.path(out, "masked_scanb_probabilities_reps.rds"))
saveRDS(apply(combined, c(1, 2), mean),
  file.path(out, "masked_scanb_probabilities_mean.rds"))

message("Masked Result 4 validation complete: ", out)
