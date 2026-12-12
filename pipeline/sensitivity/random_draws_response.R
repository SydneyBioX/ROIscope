# Random comparator, IMPRESS pCR: for each setting and each of the 20 random draws, the Fig. 5 LASSO (leave-one-patient-out,
# 50 repeats; functions of result5_lasso_models.R) and the AUC of the stromal CD8+ fraction alone (Supplementary Fig. 4e,h).
# Patients: ROI size (0.5-2 mm at 100 um) uses the 52 patients with an eligible window at every size (as roi_size_common_patients.R);
# grid step (50-250 um at 1 mm) uses all 61. A patient with fewer than 20 eligible windows reuses its draws in turn.
# Writes random_draws/response_auc_by_repeat.csv and random_draws/stromal_cd8_auc.csv.
suppressPackageStartupMessages({library(glmnet); library(pROC)})
source("paths.R")
ROOT <- data_root
OUT <- file.path(ROOT, "results_1_to_5", "sensitivity", "random_draws"); R5 <- file.path(ROOT, "results_1_to_5", "result5")
fe <- read.csv(file.path(OUT, "features.csv"), check.names = FALSE)
rs <- read.csv(file.path(ROOT, "results_1_to_5", "sensitivity", "roi_size", "response_features.csv"), check.names = FALSE)
common52 <- Reduce(intersect, split(rs$sid, paste(rs$method, rs$box_um)))
model_features <- fe; L <- readLines("result5/result5_lasso_models.R")
eval(parse(text = L[grep("^candidate_features<-", L):(grep("^run_method<-function", L) - 1)]))
jobs <- rbind(data.frame(analysis = "ROI size", box_um = c(500, 1000, 1500, 2000), step_um = 100),
              data.frame(analysis = "Grid step", box_um = 1000, step_um = c(50, 100, 200, 250)))
jobs <- merge(jobs, data.frame(draw = 1:20))
pick <- function(j) {
  pts <- if (j$analysis == "ROI size") common52 else sort(unique(fe$sid))
  z <- fe[fe$box_um == j$box_um & fe$step_um == j$step_um & fe$sid %in% pts, ]
  d <- do.call(rbind, lapply(split(z, z$sid), function(q) {q <- q[order(q$draw), ]; q[((j$draw - 1) %% nrow(q)) + 1, ]}))
  stopifnot(nrow(d) == length(pts)); d[order(d$sid), ]
}
run <- function(i) {
  j <- jobs[i, ]; d <- pick(j)
  for (v in candidate_features) d[[v]][is.na(d[[v]])] <- 0
  x <- as.matrix(d[, candidate_features]); y <- as.integer(d$truth)
  cd8 <- as.numeric(pROC::auc(pROC::roc(y, d$CD8_areaRatio_Stromal, levels = c(0, 1), direction = "<", quiet = TRUE)))
  a <- do.call(rbind, lapply(1:50, function(r) {
    p <- vapply(seq_along(y), function(test) {tr <- setdiff(seq_along(y), test)
      tu <- tune_lambda(x[tr, , drop = FALSE], y[tr], r * 10000L + test)
      suppressWarnings(fit_predict(x[tr, , drop = FALSE], y[tr], x[test, , drop = FALSE], tu$lambda))}, numeric(1))
    data.frame(j, repeat_id = r, n = length(y), auc = auc_value(y, p))}))
  list(auc = a, cd8 = data.frame(j, n = length(y), auc = cd8))
}
res <- parallel::mclapply(seq_len(nrow(jobs)), run, mc.cores = 8)
auc <- do.call(rbind, lapply(res, `[[`, "auc")); cd8 <- do.call(rbind, lapply(res, `[[`, "cd8"))
write.csv(auc, file.path(OUT, "response_auc_by_repeat.csv"), row.names = FALSE)
write.csv(cd8, file.path(OUT, "stromal_cd8_auc.csv"), row.names = FALSE)
per_draw <- aggregate(auc ~ analysis + box_um + step_um + draw, auc, median)
print(aggregate(auc ~ analysis + box_um + step_um, per_draw, function(a) round(quantile(a, c(.25, .5, .75)), 3)))
print(aggregate(auc ~ analysis + box_um + step_um, cd8, function(a) round(quantile(a, c(.25, .5, .75)), 3)))
