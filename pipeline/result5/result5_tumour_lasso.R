# pCR prediction from the pathologist-like tumour ROIs (result5_tumour_roi.R), using exactly the model
# functions of result5_lasso_models.R (24 features, LASSO, leave-one-patient-out, 50 repeats, same seeds).
suppressPackageStartupMessages({library(glmnet); library(pROC)})
source("paths.R")
OUT <- file.path(data_root, "results_1_to_5/result5")
TOP_K <- 5L; N_REPEATS <- 50L
model_features <- read.csv(file.path(OUT, "tumour_roi", "tumour_roi_24_feature_model_input.csv"), check.names = FALSE)
L <- readLines("result5/result5_lasso_models.R")
eval(parse(text = L[grep("^candidate_features<-", L):(grep("^run_method<-function", L) - 1)]))
run <- function(method) {
  d <- model_features[model_features$method == method, ]; d <- d[order(d$sid), ]
  for (v in candidate_features) d[[v]][is.na(d[[v]])] <- 0
  x <- as.matrix(d[, candidate_features]); y <- as.integer(d$truth)
  do.call(rbind, lapply(seq_len(N_REPEATS), function(r) {
    p <- vapply(seq_along(y), function(test) {tr <- setdiff(seq_along(y), test)
      tu <- tune_lambda(x[tr, , drop = FALSE], y[tr], r * 10000L + test)
      suppressWarnings(fit_predict(x[tr, , drop = FALSE], y[tr], x[test, , drop = FALSE], tu$lambda))}, numeric(1))
    data.frame(method = method, repeat_id = r, n = length(y), auc = auc_value(y, p))}))
}
res <- do.call(rbind, parallel::mclapply(c("Tumour", "D+Tumour"), run, mc.cores = 2))
write.csv(res, file.path(OUT, "tumour_roi", "tumour_roi_auc_by_repeat.csv"), row.names = FALSE)
print(aggregate(auc ~ method, res, function(a) round(quantile(a, c(.25, .5, .75)), 3)))
