# TransNEO HER2+ validation of Result 5, with the IMPRESS procedures.
# Part 1 (prespecified, no model): stromal CD8+ fraction by pCR in the metabolism ROI and the whole section
#   (Wilcoxon rank-sum, Holm over the two tests, as Fig. 5e); AUC of the stromal CD8+ fraction alone per ROI
#   method with 95% DeLong CI (as Supplementary Fig. 4e,h).
# Part 2: 24-feature LASSO, leave-one-patient-out, inner 5-fold lambda tuning, balanced weights, 50 repeats
#   (functions copied from results_1_to_5/result5/result5_lasso_models.R; "All 24" model only), as Fig. 5c.
# Input: transneo_24_feature_model_input.csv. Output: transneo/ghist/validation/
suppressPackageStartupMessages({ library(glmnet); library(pROC); library(parallel) })
source("paths.R")
GH <- file.path(data_root, "transneo/ghist")
LABELS <- Sys.getenv("TRANSNEO_LABELS", "ghist")   # "ghist" = GHIST+ 9 classes; "scc" = scClassify 17 types
SFX <- if (LABELS == "scc") "_scc" else ""
OUT <- file.path(GH, paste0("validation", SFX)); dir.create(OUT, showWarnings = FALSE)
N_REPEATS <- as.integer(Sys.getenv("TRANSNEO_REPEATS", "50"))
mf <- new_names(read.csv(file.path(GH, paste0("transneo_24_feature_model_input", SFX, ".csv")), check.names = FALSE))
mf <- mf[!is.na(mf$truth), ]
cat("Slides with pCR labels:", length(unique(mf$sid)), "; pCR =", sum(tapply(mf$truth, mf$sid, `[`, 1)), "\n")

# Part 1
f <- "CD8_areaRatio_Stromal"
med <- aggregate(mf[[f]], list(method = mf$method, pCR = mf$truth), median, na.rm = TRUE)
print(reshape(med, idvar = "method", timevar = "pCR", direction = "wide"))
p <- sapply(c("metabolism", "whole_section"), function(m) { d <- mf[mf$method == m, ]
  wilcox.test(d[[f]] ~ d$truth, exact = FALSE)$p.value })
cat("\nStromal CD8+ fraction, pCR vs RD (Wilcoxon): raw P", signif(p, 3), "; Holm", signif(p.adjust(p, "holm"), 3), "\n")
auc_tab <- do.call(rbind, lapply(sort(unique(mf$method)), function(m) {
  d <- mf[mf$method == m & is.finite(mf[[f]]), ]
  r <- roc(d$truth, d[[f]], levels = c(0, 1), direction = "<", quiet = TRUE); ci <- ci.auc(r, method = "delong")
  data.frame(method = m, n = nrow(d), auc = as.numeric(auc(r)), lo = ci[1], hi = ci[3]) }))
auc_tab <- auc_tab[order(-auc_tab$auc), ]; print(auc_tab, digits = 3, row.names = FALSE)
write.csv(auc_tab, file.path(OUT, "stromal_cd8_auc_by_method.csv"), row.names = FALSE)
write.csv(mf[mf$method %in% c("metabolism", "whole_section"), c("sid", "cohort", "method", "truth", f)],
  file.path(OUT, "stromal_cd8_metabolism_vs_wsi.csv"), row.names = FALSE)

# Part 2 (identical functions to result5_lasso_models.R)
candidate_features <- grep("_(areaRatio|prop)_", names(mf), value = TRUE)
lambda_grid <- 10^seq(-3, 1, length.out = 30)
weights_balanced <- function(y) { tab <- table(y); as.numeric(length(y) / (2 * tab[as.character(y)])) }
make_folds <- function(y, k, seed) { set.seed(seed); f <- integer(length(y))
  for (v in sort(unique(y))) { z <- sample(which(y == v)); f[z] <- rep(seq_len(k), length.out = length(z)) }; f }
fit_scaler <- function(x) { s <- apply(x, 2, sd); s[!is.finite(s) | s == 0] <- 1; list(mean = colMeans(x), sd = s) }
apply_scaler <- function(x, s) sweep(sweep(x, 2, s$mean, "-"), 2, s$sd, "/")
auc_value <- function(y, p) as.numeric(pROC::auc(pROC::roc(y, p, levels = c(0, 1), direction = "<", quiet = TRUE)))
tune_lambda <- function(x, y, seed) { fold <- make_folds(y, 5L, seed); pred <- matrix(NA_real_, nrow(x), length(lambda_grid))
  for (f in seq_len(max(fold))) { tr <- which(fold != f); va <- which(fold == f); sc <- fit_scaler(x[tr, , drop = FALSE])
    fit <- glmnet(apply_scaler(x[tr, , drop = FALSE], sc), y[tr], family = "binomial", alpha = 1, lambda = lambda_grid,
      weights = weights_balanced(y[tr]), standardize = FALSE)
    pred[va, ] <- predict(fit, apply_scaler(x[va, , drop = FALSE], sc), s = lambda_grid, type = "response") }
  score <- vapply(seq_along(lambda_grid), function(j) auc_value(y, pred[, j]), numeric(1))
  max(lambda_grid[which(score == max(score, na.rm = TRUE))]) }
fit_predict <- function(xtr, ytr, xte, lambda) { sc <- fit_scaler(xtr)
  fit <- glmnet(apply_scaler(xtr, sc), ytr, family = "binomial", alpha = 1, lambda = lambda,
    weights = weights_balanced(ytr), standardize = FALSE)
  as.numeric(predict(fit, apply_scaler(xte, sc), s = lambda, type = "response")) }
run_method <- function(method) {
  cache <- file.path(OUT, paste0("lasso_", gsub("[^A-Za-z0-9]", "_", method), ".rds"))
  if (file.exists(cache)) { z <- new_names(readRDS(cache)); if (max(z$repeat_id) >= N_REPEATS) return(z) }
  d <- mf[mf$method == method, ]; d <- d[order(d$sid), ]
  d[candidate_features] <- lapply(d[candidate_features], function(z) replace(z, is.na(z), 0))
  x <- as.matrix(d[, candidate_features]); storage.mode(x) <- "double"; y <- as.integer(d$truth)
  rows <- list()
  for (r in seq_len(N_REPEATS)) {
    pred <- vapply(seq_len(nrow(x)), function(test) { tr <- setdiff(seq_len(nrow(x)), test)
      fit_predict(x[tr, , drop = FALSE], y[tr], x[test, , drop = FALSE], tune_lambda(x[tr, , drop = FALSE], y[tr], r * 10000L + test)) },
      numeric(1))
    rows[[r]] <- data.frame(method = method, repeat_id = r, n = length(y), auc = auc_value(y, pred))
  }
  z <- do.call(rbind, rows); saveRDS(z, cache); z
}
lasso <- do.call(rbind, mclapply(sort(unique(mf$method)), run_method, mc.cores = 6))
write.csv(lasso, file.path(OUT, "lasso_auc_by_repeat.csv"), row.names = FALSE)
s <- aggregate(auc ~ method, lasso, function(z) round(quantile(z, c(.25, .5, .75)), 3))
s <- s[order(-s$auc[, 2]), ]; print(s, row.names = FALSE)
