#!/usr/bin/env Rscript
# Chance level of the Fig. 5b pipeline (Supplementary Fig. 9c): the same nested leave-one-patient-out LASSO as result5_lasso_models.R, run on shuffled pCR
# labels. Leave-one-out AUC is biased below 0.5 when features carry no signal, so the null median, not 0.5, is the fair chance line.
# Features from two strategies (S2omics, metabolism); NPERM permutations each. Writes null_auc_shuffled_labels.csv.
suppressPackageStartupMessages({library(glmnet); library(pROC)})
source("paths.R")
OUT <- file.path(data_root, "results_1_to_5/result5")
TOP_K <- 5L
model_features <- new_names(read.csv(file.path(OUT, "all_method_24_feature_model_input.csv"), check.names = FALSE))
# reuse the model functions exactly as defined in result5_lasso_models.R
L <- readLines("result5/result5_lasso_models.R")
eval(parse(text = L[grep("^candidate_features<-", L):(grep("^run_method<-function", L) - 1)]))
prep <- function(method) {d <- model_features[model_features$method == method, ]; d <- d[order(d$sid), ]
  for (v in candidate_features) d[[v]][is.na(d[[v]])] <- 0
  list(x = as.matrix(d[, candidate_features]), y = as.integer(d$truth))}
loo_auc <- function(x, y, r) {p <- numeric(length(y))
  for (test in seq_along(y)) {tr <- setdiff(seq_along(y), test); tu <- tune_lambda(x[tr, , drop = FALSE], y[tr], r * 10000L + test)
    p[test] <- suppressWarnings(fit_predict(x[tr, , drop = FALSE], y[tr], x[test, , drop = FALSE], tu$lambda))}
  auc_value(y, p)}
NPERM <- as.integer(Sys.getenv("NPERM", "50")); set.seed(20261027)
null <- do.call(rbind, lapply(c("S2omics", "metabolism"), function(m) {z <- prep(m)
  data.frame(features = m, perm = seq_len(NPERM), auc = sapply(seq_len(NPERM), function(i) suppressWarnings(loo_auc(z$x, sample(z$y), i))))}))
write.csv(null, file.path(OUT, "null_auc_shuffled_labels.csv"), row.names = FALSE)
q <- quantile(null$auc, c(.05, .25, .5, .75, .95))
cat("shuffled-label AUC (pooled):", paste(names(q), round(q, 3), collapse = "  "), "\n")
a <- new_names(read.csv(file.path(OUT, "auc_by_repeat.csv"))); a <- a[a$model == "All 24: LASSO", ]
med <- tapply(a$auc, a$method, median)
cat("share of null AUCs at or below each strategy's median AUC:\n"); print(round(sapply(med, function(v) mean(null$auc <= v)), 3))
