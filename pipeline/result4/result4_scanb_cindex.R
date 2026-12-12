#!/usr/bin/env Rscript
# SCAN-B C-index of the predicted subtype for each ROI strategy and transfer block (Fig. 4d).
# Per transfer block: threshold the block's P probability at 0.5; Harrell C-index of the Cox model on the
# predicted group, for overall survival and relapse-free interval. Input: masked_scanb_probabilities_reps.rds
# (result4_noD_analysis.R). Writes result4_scanb_cindex.csv.
suppressPackageStartupMessages(library(survival))
source("paths.R")
R4 <- file.path(data_root, "results_1_to_5/result4")
SB <- file.path(data_root, "ILC/ilc_data")
scanb_reps <- new_names(readRDS(file.path(R4, "masked_scanb_probabilities_reps.rds")))             # SCAN-B P probability per transfer block
metadata <- read.csv(file.path(SB, "SCANB_ILC_853_metadata.csv"), check.names = FALSE) # SCAN-B survival
cidx <- do.call(rbind, lapply(dimnames(scanb_reps)[[2]], function(m) do.call(rbind, lapply(seq_len(dim(scanb_reps)[3]), function(r) {
  pr <- scanb_reps[metadata$GEX.assay, m, r]
  do.call(rbind, lapply(c("OS", "RFI"), function(ep) {
    time <- metadata[[if (ep == "OS") "OS_days" else "RFi_days"]] / 365.25; ev <- metadata[[if (ep == "OS") "OS_event" else "RFi_event"]]
    k <- is.finite(time) & is.finite(ev) & is.finite(pr) & time > 0
    g <- factor(ifelse(pr >= 0.5, "P", "NSE"), levels = c("NSE", "P"))
    data.frame(method = m, repeat_id = r, endpoint = ep,
      cindex = as.numeric(summary(coxph(Surv(time[k], ev[k]) ~ g[k]))$concordance[1])) })) }))))
write.csv(cidx, file.path(R4, "result4_scanb_cindex.csv"), row.names = FALSE)
