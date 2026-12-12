# Fig. 5d: how often each feature has a non-zero coefficient in the "All 24: LASSO" model of Fig. 5c.
# Refits that model with the same functions, seeds and cohort as result5_lasso_models.R
# (leave-one-patient-out, inner 5-fold penalty tuning, seed = repeat * 10000 + held-out index, 50 repeats)
# and records the non-zero coefficients of each outer fit. Output: nonzero_frequency.csv.
suppressPackageStartupMessages({library(glmnet); library(pROC)})
source("paths.R")
OUT <- file.path(data_root, "results_1_to_5/result5")
N_REPEATS <- 50L
src <- readLines("result5/result5_lasso_models.R")
eval(parse(text = src[grep("^lambda_grid<-", src):(grep("^select_top<-", src) - 1)]))   # shared helpers
mf <- read.csv(file.path(OUT, "all_method_24_feature_model_input.csv"), check.names = FALSE)
cf <- grep("_(areaRatio|prop)_", names(mf), value = TRUE); stopifnot(length(cf) == 24L)
run <- function(method) {
  d <- mf[mf$method == method, ]; d <- d[order(d$sid), ]
  d[cf] <- lapply(d[cf], function(z) replace(z, is.na(z), 0)); d <- d[complete.cases(d[, c("truth", cf)]), ]
  x <- as.matrix(d[, cf]); storage.mode(x) <- "double"; y <- as.integer(d$truth)
  counts <- Reduce(`+`, parallel::mclapply(seq_len(N_REPEATS), function(r) {
    m <- matrix(FALSE, nrow(x), ncol(x))
    for (t in seq_len(nrow(x))) {tr <- setdiff(seq_len(nrow(x)), t); tu <- tune_lambda(x[tr, ], y[tr], r * 10000L + t)
      sc <- fit_scaler(x[tr, ]); fit <- glmnet(apply_scaler(x[tr, ], sc), y[tr], family = "binomial", alpha = 1,
        lambda = tu$lambda, weights = weights_balanced(y[tr]), standardize = FALSE)
      m[t, ] <- abs(as.numeric(coef(fit, s = tu$lambda))[-1]) > 1e-8}
    colSums(m)}, mc.cores = 6L))
  data.frame(method = method, feature = cf, nonzero_count = counts, fits = N_REPEATS * nrow(x),
    nonzero_frequency = counts / (N_REPEATS * nrow(x)))
}
res <- run("metabolism")
write.csv(res, file.path(OUT, "nonzero_frequency.csv"), row.names = FALSE)
print(res[order(-res$nonzero_frequency), c("feature", "nonzero_frequency")][1:8, ], row.names = FALSE)
