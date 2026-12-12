#!/usr/bin/env Rscript
# Cell-type enrichment in P vs NSE inside each ROI and the whole slide (22 classified patients), for Result 4 panel b.
# Cell types: CARD deconvolution classes; LEVEL = "minor" (18 types, default) or "major" (9 types).
# Share = mean CARD proportion of the spots in the ROI or the whole section; ROIs from masked_result4_rois.csv
# (S2omics as returned, a rotated square).
# Effect: Cohen's d (mean share in P minus NSE, pooled SD; log2 fold change also saved); test: two-sided Wilcoxon rank-sum, BH over
# the nine cell types within each strategy. Agreement with the whole slide: Pearson r between the strategy's and the whole section's d across cell types.
# Writes result4_celltype_subtype_enrichment.csv.
source("paths.R")
R4 <- file.path(data_root, "results_1_to_5/result4")
LEVEL <- Sys.getenv("R4_CARD_LEVEL", "minor")
SB <- file.path(data_root, "ILC/ilc_data")
fa <- read.csv(file.path(R4, "matched_nested_cv_fold_assignments.csv")); y <- setNames(fa$subtype, fa$sample_id)
spots <- read.csv(file.path(SB, "bc_spots_um.csv"), stringsAsFactors = FALSE)
meta <- read.csv(file.path(SB, "STutility_spot_metadata.csv"), stringsAsFactors = FALSE)
cols <- grep(paste0("^CARD_", LEVEL, "_"), names(meta), value = TRUE); CT <- sub(paste0("^CARD_", LEVEL, "_"), "", cols)
mi <- match(paste(spots$sample_id, spots$barcode), paste(meta$ST, meta$raw_barcode)); ok <- !is.na(mi) & spots$sample_id %in% names(y)
spots <- cbind(spots[ok, c("sample_id", "x_um", "y_um")], setNames(meta[mi[ok], cols], CT))
rois <- new_names(read.csv(file.path(R4, "masked_result4_rois.csv")))   # S2omics: rotated polygon as returned (corners x0..y3)
point_in_polygon <- function(x, y, px, py) {
  inside <- rep(FALSE, length(x)); j <- length(px)
  for (i in seq_along(px)) {
    crosses <- ((py[i] > y) != (py[j] > y)) &
      (x < (px[j] - px[i]) * (y - py[i]) / (py[j] - py[i] + .Machine$double.eps) + px[i])
    inside <- xor(inside, crosses); j <- i
  }
  inside
}
rc <- do.call(rbind, lapply(names(y), function(sid) {sp <- spots[spots$sample_id == sid, ]
  rbind(data.frame(sample_id = sid, method = "whole_section", t(colMeans(sp[, CT]))),
    do.call(rbind, lapply(c("Imol", "Rmol+Rmorph", "Rmol", "Rmorph", "S2omics", "Random"), function(m) {r <- rois[rois$sample_id == sid & rois$method == m, ]
      if (nrow(r) != 1) return(NULL)
      k <- if (is.finite(r$x0)) point_in_polygon(sp$x_um, sp$y_um, unlist(r[c("x0", "x1", "x2", "x3")]), unlist(r[c("y0", "y1", "y2", "y3")])) else
        abs(sp$x_um - r$X_Coord) <= 500 & abs(sp$y_um - r$Y_Coord) <= 500
      data.frame(sample_id = sid, method = m, t(colMeans(sp[k, CT, drop = FALSE])))})))}))
names(rc) <- c("sample_id", "method", CT)
METHODS <- c("whole_section", "Imol", "Rmol+Rmorph", "Rmol", "Rmorph", "S2omics", "Random")
en <- do.call(rbind, lapply(METHODS, function(m) {r <- rc[rc$method == m & rc$sample_id %in% names(y), ]; g <- y[r$sample_id]
  res <- do.call(rbind, lapply(CT, function(ct) {v <- r[[ct]]
    data.frame(method = m, cell_type = ct, n = nrow(r), mean_NSE = mean(v[g == "NSE"]), mean_P = mean(v[g == "P"]),
      log2fc = log2((mean(v[g == "P"]) + 1e-3) / (mean(v[g == "NSE"]) + 1e-3)),
      d = (mean(v[g == "P"]) - mean(v[g == "NSE"])) / sqrt((var(v[g == "P"]) + var(v[g == "NSE"])) / 2),
      p = wilcox.test(v[g == "P"], v[g == "NSE"], exact = FALSE)$p.value)}))
  res$q <- p.adjust(res$p, "BH"); res}))
whole <- en[en$method == "whole_section", ]
agree <- sapply(METHODS, function(m) cor(en$d[en$method == m], whole$d[match(en$cell_type[en$method == m], whole$cell_type)]))
en$r_vs_whole_section <- agree[en$method]
write.csv(en, file.path(R4, paste0("result4_celltype_subtype_enrichment", if (LEVEL == "minor") "" else "_major", ".csv")), row.names = FALSE)
w <- reshape(en[, c("cell_type", "method", "d")], idvar = "cell_type", timevar = "method", direction = "wide")
names(w) <- sub("d.", "", names(w), fixed = TRUE); w[METHODS] <- round(w[METHODS], 2)
options(width = 200); print(w[, c("cell_type", METHODS)], row.names = FALSE)
cat("\nsignificant (BH q < 0.05):\n"); print(en[en$q < 0.05, c("method", "cell_type", "d", "log2fc", "q")], digits = 2, row.names = FALSE)
cat("\nagreement with the whole-section pattern (Pearson r):\n"); print(round(agree, 2))

# ROI vs whole slide: is the subtype difference stronger or weaker?
# delta = |d_ROI| - |d_whole| per cell type (positive = the ROI separates P from NSE more strongly than the whole slide);
# 95% CI from a stratified patient bootstrap (2,000; the same resampled patients for ROI and whole section); sig = CI excludes 0.
dd <- function(v, g) (mean(v[g == "P"]) - mean(v[g == "NSE"])) / sqrt((var(v[g == "P"]) + var(v[g == "NSE"])) / 2)
ids <- names(y); yy <- factor(y[ids], levels = c("NSE", "P"))
set.seed(20261027)
boots <- replicate(2000, unlist(lapply(levels(yy), function(l) sample(which(yy == l), replace = TRUE))), simplify = FALSE)
whole_rc <- rc[rc$method == "whole_section", ]; whole_rc <- whole_rc[match(ids, whole_rc$sample_id), ]
vs <- do.call(rbind, lapply(setdiff(METHODS, "whole_section"), function(m) {R <- rc[rc$method == m, ]; R <- R[match(ids, R$sample_id), ]
  ok <- !is.na(R$sample_id)
  do.call(rbind, lapply(CT, function(ct) {r <- R[[ct]]; w <- whole_rc[[ct]]
    est <- abs(dd(r[ok], yy[ok])) - abs(dd(w[ok], yy[ok]))
    bt <- sapply(boots, function(i) {i <- i[ok[i]]; abs(dd(r[i], yy[i])) - abs(dd(w[i], yy[i]))})
    data.frame(method = m, cell_type = ct, d_roi = dd(r[ok], yy[ok]), d_whole_section = dd(w[ok], yy[ok]), delta = est,
      lo = quantile(bt, .025, na.rm = TRUE), hi = quantile(bt, .975, na.rm = TRUE))}))}))
vs$sig <- vs$lo > 0 | vs$hi < 0
write.csv(vs, file.path(R4, paste0("result4_celltype_vs_wsi", if (LEVEL == "minor") "" else "_major", ".csv")), row.names = FALSE)
cat("\nROI minus whole section |d| (significant only):\n"); print(vs[vs$sig, c("method", "cell_type", "d_whole_section", "d_roi", "delta", "lo", "hi")], digits = 2, row.names = FALSE)
cat("\nnumber of cell types stronger / weaker than the whole section (significant):\n")
print(do.call(rbind, lapply(split(vs, vs$method), function(z) data.frame(method = z$method[1], stronger = sum(z$sig & z$delta > 0), weaker = sum(z$sig & z$delta < 0), mean_delta = round(mean(z$delta), 2)))), row.names = FALSE)
