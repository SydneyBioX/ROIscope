# Grid-step sensitivity, step 3 (IMPRESS): the step-2 model refitted on the patients with an eligible window at every step, with the whole-section features of Fig. 5
# on the same patients for reference. Writes grid_step/response_auc_common_patients.csv.
suppressPackageStartupMessages({library(glmnet); library(pROC)})
source("paths.R")
ROOT <- data_root
OUT <- file.path(ROOT, "results_1_to_5", "sensitivity", "grid_step"); R5 <- file.path(ROOT, "results_1_to_5", "result5")
f <- read.csv(file.path(OUT, "response_features.csv"), check.names = FALSE)
common <- Reduce(intersect, split(f$sid, paste(f$method, f$step_um)))
whole <- new_names(read.csv(file.path(R5, "all_method_24_feature_model_input.csv"), check.names = FALSE)); whole <- whole[whole$method == "whole_section", ]
whole$step_um <- NA
model_features <- f; L <- readLines("result5/result5_lasso_models.R")
eval(parse(text = L[grep("^candidate_features<-", L):(grep("^run_method<-function", L) - 1)]))
cols <- c("sid", "method", "step_um", "truth", candidate_features)
d_all <- rbind(f[f$sid %in% common, cols], whole[whole$sid %in% common, cols])
run <- function(key) {
  d <- d_all[paste(d_all$method, d_all$step_um) == key, ]; d <- d[order(d$sid), ]
  for (v in candidate_features) d[[v]][is.na(d[[v]])] <- 0
  x <- as.matrix(d[, candidate_features]); y <- as.integer(d$truth)
  do.call(rbind, lapply(1:50, function(r) {
    p <- vapply(seq_along(y), function(test) {tr <- setdiff(seq_along(y), test)
      tu <- tune_lambda(x[tr, , drop = FALSE], y[tr], r * 10000L + test)
      suppressWarnings(fit_predict(x[tr, , drop = FALSE], y[tr], x[test, , drop = FALSE], tu$lambda))}, numeric(1))
    data.frame(method = d$method[1], step_um = d$step_um[1], repeat_id = r, n = length(y), n_pcr = sum(y), auc = auc_value(y, p))}))
}
auc <- do.call(rbind, parallel::mclapply(unique(paste(d_all$method, d_all$step_um)), run, mc.cores = 5))
write.csv(auc, file.path(OUT, "response_auc_common_patients.csv"), row.names = FALSE)
print(aggregate(auc ~ method + step_um, transform(auc, step_um = ifelse(is.na(step_um), "whole section", step_um)), function(a) round(quantile(a, c(.25, .5, .75)), 3)))
cat("patients:", length(common), "\n")
