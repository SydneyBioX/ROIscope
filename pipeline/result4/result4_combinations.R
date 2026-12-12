#!/usr/bin/env Rscript
# Result 4 panel e: objective combinations (plots saved for result4_figure.R).
# Every combination of up to three of Imol, Rmol, Rmorph and Bmol (cell-type balance); D (spot density)
# is not used. Same pipeline as result4_masked_rebuild.R + result4_noD_analysis.R:
#   ROI      github/core roiscope_select_from_grid on the masked grids, euclidean rule
#   CV       the saved matched folds (matched_nested_cv_fold_assignments.csv), top-100 F genes per training fold, RF 500 trees
#   ensemble AUC, P recall, NSE recall from the mean held-out probability over the 50 runs (threshold 0.5)
#   SCAN-B   10 blocks x 50 forests (1,000 trees); binary call at 0.5; Harrell C-index, median over blocks
# Existing strategies (Imol, Rmol, Rmorph, Rmol+Rmorph, whole section, S2omics, Random) are read from the saved Result 4 outputs.
# Every stage is cached as result4_combo_*; delete a cache file to recompute that stage.
suppressPackageStartupMessages({library(edgeR); library(randomForest); library(pROC); library(survival); library(parallel)
  library(ggplot2); library(patchwork)})
source("paths.R")
ROOT <- data_root; R4 <- file.path(ROOT, "results_1_to_5/result4")
ILC <- file.path(ROOT, "ILC"); SB <- file.path(ILC, "ilc_data"); GITHUB <- file.path(ROOT, "github")
GRID <- file.path(GITHUB, "local_data/roiscope_grid_runs/ilc")
source("core/roiscope_objectives.R"); source("core/roiscope_grid.R")
EXISTING <- list(Imol = "Imol", Rmol = "Rmol", Rmorph = "Rmorph", `Rmol+Rmorph` = c("Rmol", "Rmorph"))
ALL <- unlist(lapply(1:3, function(k) combn(c("Imol", "Rmol", "Rmorph", "Bmol"), k, simplify = FALSE)), recursive = FALSE)
names(ALL) <- vapply(ALL, paste, "", collapse = "+"); COMBOS <- ALL[!names(ALL) %in% names(EXISTING)]
existing_rois <- new_names(read.csv(file.path(R4, "masked_result4_rois.csv")))

# 1. ROIs
roi_file <- file.path(R4, "result4_combo_rois.csv")
if (!file.exists(roi_file)) {
  rows <- list()
  for (sid in list.files(GRID)) {f <- file.path(GRID, sid, "grid_scores.csv.gz"); if (!file.exists(f)) next
    g <- new_names(read.csv(gzfile(f), check.names = FALSE))
    for (m in names(c(COMBOS, EXISTING))) {b <- tryCatch(roiscope_select_from_grid(g, c(COMBOS, EXISTING)[[m]], method = "euclidean"), error = function(e) NULL)
      if (!is.null(b)) rows[[length(rows) + 1]] <- data.frame(sample_id = sid, method = m, X_Coord = b$X_Coord, Y_Coord = b$Y_Coord,
        box_um = b$box_um, tissue_coverage = b$tissue_coverage)}}
  rr <- do.call(rbind, rows)
  # the re-selected existing strategies must match the saved Result 4 ROIs exactly
  chk <- merge(rr[rr$method %in% names(EXISTING), ], existing_rois, by = c("sample_id", "method"))
  if (nrow(chk) != sum(existing_rois$method %in% names(EXISTING)) || any(abs(chk$X_Coord.x - chk$X_Coord.y) > 1e-6 | abs(chk$Y_Coord.x - chk$Y_Coord.y) > 1e-6))
    stop("Re-selected Imol/Rmol/Rmorph/Rmol+Rmorph ROIs differ from masked_result4_rois.csv")
  message("Check passed: re-selected existing ROIs match masked_result4_rois.csv (", nrow(chk), " ROIs)")
  write.csv(rr[rr$method %in% names(COMBOS), ], roi_file, row.names = FALSE)
}
rois <- new_names(read.csv(roi_file, check.names = FALSE))

# 2. pseudobulk (as result4_masked_rebuild.R)
pb_file <- file.path(R4, "result4_combo_pseudobulk.rds")
if (!file.exists(pb_file)) {
  suppressPackageStartupMessages({library(rhdf5); library(Matrix)})
  base <- new_names(readRDS(file.path(ILC, "surv_roi_pseudobulk.rds"))$pseudobulk); genes <- rownames(base$whole_section)
  spots <- read.csv(file.path(SB, "bc_spots_um.csv"), stringsAsFactors = FALSE)
  sids <- sort(unique(rois$sample_id))
  pb <- setNames(lapply(names(COMBOS), function(m) matrix(0, length(genes), length(sids), dimnames = list(genes, sids))), names(COMBOS))
  for (sid in sids) {f <- file.path(SB, "h5_all", paste0(sid, "_filtered_feature_bc_matrix.h5"))
    counts <- Matrix::sparseMatrix(i = h5read(f, "matrix/indices") + 1L, p = h5read(f, "matrix/indptr"), x = as.numeric(h5read(f, "matrix/data")),
      dims = h5read(f, "matrix/shape"), dimnames = list(make.unique(h5read(f, "matrix/features/name")), h5read(f, "matrix/barcodes")))
    sp <- spots[spots$sample_id == sid, ]
    for (m in names(COMBOS)) {r <- rois[rois$sample_id == sid & rois$method == m, ]; if (nrow(r) != 1) next
      bc <- intersect(sp$barcode[abs(sp$x_um - r$X_Coord) <= r$box_um / 2 & abs(sp$y_um - r$Y_Coord) <= r$box_um / 2], colnames(counts))
      if (length(bc) < 30) stop(sid, "/", m, " has fewer than 30 matched spots")
      tot <- Matrix::rowSums(counts[, bc, drop = FALSE]); tot <- tot[match(genes, names(tot))]; tot[is.na(tot)] <- 0; pb[[m]][, sid] <- tot}
    message("pseudobulk ", sid)}
  saveRDS(pb, pb_file)
}
pb <- new_names(readRDS(pb_file))

# 3. matched CV (as result4_noD_analysis.R)
gt <- read.csv(file.path(ILC, "ilc_subtype_ground_truth.csv")); gt <- gt[gt$subtype %in% c("NSE", "P"), ]
fa <- read.csv(file.path(R4, "matched_nested_cv_fold_assignments.csv"), check.names = FALSE)
cs <- fa$sample_id; cy <- factor(fa$subtype, levels = c("NSE", "P")); folds <- as.matrix(fa[, -(1:2)])
fF <- function(X, y) {mm <- model.matrix(~y); n <- nrow(X); kk <- ncol(mm); fit <- lm.fit(mm, X); rss <- colSums(fit$residuals^2)
  tot <- colSums(sweep(X, 2, colMeans(X))^2); ((tot - rss) / (kk - 1)) / (rss / (n - kk))}
oof_file <- file.path(R4, "result4_combo_oof_predictions.csv")
if (!file.exists(oof_file)) {
  cv_one <- function(m) {M <- pb[[m]][, cs]; idx <- 7L + match(m, names(COMBOS))  # seed index continues after the 7 existing strategies
    do.call(rbind, lapply(seq_len(ncol(folds)), function(r) {p <- rep(NA_real_, length(cs))
      for (f in 1:3) {te <- which(folds[, r] == f); tr <- which(folds[, r] != f)
        keep <- filterByExpr(DGEList(M[, tr], group = cy[tr]), group = cy[tr])
        xtr <- t(log2(cpm(M[keep, tr, drop = FALSE]) + 1)); xte <- t(log2(cpm(M[keep, te, drop = FALSE]) + 1))
        g <- order(-fF(xtr, cy[tr]))[1:100]; set.seed(910000L + idx * 100000L + r * 100L + f)
        p[te] <- predict(randomForest(xtr[, g], cy[tr], ntree = 500), xte[, g, drop = FALSE], type = "prob")[, "P"]}
      data.frame(method = m, repeat_id = r, sample_id = cs, truth = as.character(cy), probability = p)}))}
  write.csv(do.call(rbind, mclapply(names(COMBOS), cv_one, mc.cores = length(COMBOS))), oof_file, row.names = FALSE)
}
oof <- rbind(new_names(read.csv(file.path(R4, "matched_nested_internal_oof_predictions.csv"))), new_names(read.csv(oof_file)))

# 4. SCAN-B transfer (as result4_noD_analysis.R)
md <- read.csv(file.path(SB, "SCANB_ILC_853_metadata.csv"), check.names = FALSE)
sb_file <- file.path(R4, "result4_combo_scanb_reps.rds")
if (!file.exists(sb_file)) {
  e <- new.env(); load(file.path(SB, "SCANB.9206.genematrix_noNeg.Rdata"), envir = e); X <- get(ls(e)[1], e); rm(e)
  ann <- read.delim(file.path(SB, "Gene.ID.ann.txt"), stringsAsFactors = FALSE); sym <- ann$HGNC[match(rownames(X), ann$Gene.ID)]
  k <- !is.na(sym) & sym != "" & !duplicated(sym); X <- X[k, ]; rownames(X) <- sym[k]; X <- log2(X[, md$GEX.assay] + 1)
  zr <- function(x) {z <- t(scale(t(x))); z[!is.finite(z)] <- 0; z}
  transfer_one <- function(m) {M <- pb[[m]]; s <- intersect(colnames(M)[colSums(M) > 0], gt$sample)
    d <- DGEList(M[, s]); d <- d[filterByExpr(d), ]; cand <- intersect(rownames(d), rownames(X))
    trz <- zr(log2(cpm(M[cand, s]) + 1)); tez <- zr(X[cand, ]); y <- factor(gt$subtype[match(s, gt$sample)], levels = c("NSE", "P"))
    sel <- rownames(trz)[order(-fF(t(trz), y))[1:100]]
    sapply(1:10, function(b) {p <- 0; for (j in 1:50) {set.seed((b - 1L) * 50L + j)
      p <- p + predict(randomForest(t(trz[sel, ]), y, ntree = 1000), t(tez[sel, ]), type = "prob")[, "P"]}; p / 50})}
  res <- mclapply(names(COMBOS), transfer_one, mc.cores = length(COMBOS))
  A <- array(NA_real_, c(nrow(md), length(COMBOS), 10), dimnames = list(md$GEX.assay, names(COMBOS), paste0("rep", 1:10)))
  for (i in seq_along(COMBOS)) A[, i, ] <- res[[i]]
  saveRDS(A, sb_file)
}
existing_sb <- new_names(readRDS(file.path(R4, "masked_scanb_probabilities_reps.rds"))); combo_sb <- new_names(readRDS(sb_file))

# 5. metrics
METHODS <- c(names(EXISTING), names(COMBOS), "whole_section", "S2omics", "Random")
ens <- aggregate(probability ~ method + sample_id + truth, oof, mean)
set.seed(20261013)  # same stratified patient resamples as matched_nested_patient_bootstrap_auc.csv
boots <- replicate(5000L, unlist(lapply(c("NSE", "P"), function(l) sample(which(cy == l), length(which(cy == l)), replace = TRUE))), simplify = FALSE)
AUC <- function(y, p) as.numeric(pROC::auc(roc(y, p, levels = c("NSE", "P"), direction = "<", quiet = TRUE)))
cls <- do.call(rbind, lapply(METHODS, function(m) {z <- ens[ens$method == m, ]; z <- z[match(cs, z$sample_id), ]
  bt <- sapply(boots, function(i) AUC(cy[i], z$probability[i]))
  data.frame(method = m, AUC = AUC(cy, z$probability), AUC_lo = quantile(bt, .025), AUC_hi = quantile(bt, .975),
    P_recall = mean(z$probability[cy == "P"] >= .5), NSE_recall = mean(z$probability[cy == "NSE"] < .5))}))
EP <- list(OS = c("OS_days", "OS_event"), RFI = c("RFi_days", "RFi_event"))
cidx <- do.call(rbind, lapply(METHODS, function(m) {A <- if (m %in% names(COMBOS)) combo_sb[md$GEX.assay, m, ] else existing_sb[md$GEX.assay, m, ]
  do.call(rbind, lapply(names(EP), function(ep) {t <- md[[EP[[ep]][1]]] / 365.25; ev <- md[[EP[[ep]][2]]]; k <- is.finite(t) & is.finite(ev) & t > 0
    v <- apply(A, 2, function(p) {g <- factor(ifelse(p[k] >= .5, "P", "NSE"), levels = c("NSE", "P"))
      as.numeric(summary(coxph(Surv(t[k], ev[k]) ~ g))$concordance[1])})
    data.frame(method = m, endpoint = ep, cindex = median(v))}))}))
cw <- reshape(cidx, idvar = "method", timevar = "endpoint", direction = "wide")
S <- merge(cls, cw, by = "method"); names(S) <- sub("cindex.", "C_", names(S))
write.csv(S, file.path(R4, "result4_combo_metrics.csv"), row.names = FALSE)

# 6. figure (draft of Fig. 4e)
OBJ <- c("Imol", "Rmol", "Rmorph", "Bmol")
lab <- function(m) if (m %in% c("whole_section", "S2omics", "Random")) c(whole_section = "Whole section", S2omics = "S2omics", Random = "Random")[[m]] else
  gsub("+", " + ", m, fixed = TRUE)
S$label <- vapply(S$method, lab, ""); S$ref <- S$method %in% c("whole_section", "S2omics", "Random")
S <- S[order(S$ref, -S$AUC), ]; S$row <- factor(S$label, levels = rev(S$label))
FONT <- "Arial"; for (g in c("text", "label")) update_geom_defaults(g, list(family = FONT))
th <- theme_minimal(base_size = 17) + theme(text = element_text(family = FONT), panel.grid = element_blank(),
  axis.text = element_text(colour = "black", size = 15), axis.text.x = element_text(angle = 35, hjust = 1), plot.margin = margin(4, 4, 4, 4))
mem <- do.call(rbind, lapply(seq_len(nrow(S)), function(i) data.frame(row = S$row[i], obj = factor(OBJ, levels = OBJ),
  on = !S$ref[i] & OBJ %in% strsplit(S$method[i], "+", fixed = TRUE)[[1]], ref = S$ref[i])))
# objectives used by each strategy (grey); the matrix width is set in inches by the caller so tiles are square
pMem <- ggplot(mem, aes(obj, row)) + geom_tile(aes(fill = ifelse(ref, "ref", ifelse(on, "on", "off"))), colour = "white", linewidth = 1.2) +
  scale_fill_manual(values = c(on = "#4D4D4D", off = "#EDEDED", ref = "white"), guide = "none") +
  labs(x = "Objectives", y = NULL) + th + theme(axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5))
COLS <- c(AUC = "AUC", P_recall = "P recall", NSE_recall = "NSE recall", C_OS = "C-index OS", C_RFI = "C-index RFI")
hm <- do.call(rbind, lapply(names(COLS), function(k) {v <- S[[k]]
  data.frame(row = S$row, metric = factor(COLS[[k]], levels = COLS), value = v, scaled = (v - min(v)) / diff(range(v)),
    family = ifelse(k %in% c("C_OS", "C_RFI"), "surv", "cls"))}))
# colour = min-max normalised value within each column (0 = column lowest, white; 1 = column highest, full colour);
# values printed in the cells (white on dark cells, black on light).
# classification (AUC, P / NSE recall) = white-red, survival (C-index) = white-blue.
HEAT <- c(cls = "#B2182B", surv = "#2166AC")
ramp <- function(col) scales::seq_gradient_pal("white", col)
hm$fill <- ifelse(hm$family == "cls", ramp(HEAT[["cls"]])(hm$scaled), ramp(HEAT[["surv"]])(hm$scaled))
# box the best value in every column (ties are all boxed)
best <- do.call(rbind, lapply(split(hm, hm$metric, drop = TRUE), function(z) z[z$value == max(z$value), ]))
pHm <- ggplot(hm, aes(metric, row)) + geom_tile(aes(fill = fill), colour = "grey80", linewidth = 0.4) +   # grey outline so white (lowest) cells stay visible
  geom_text(aes(label = ifelse(family == "surv", sprintf("%.3f", value), sprintf("%.2f", value)), colour = ifelse(scaled > 0.55, "white", "black")), size = 4.4) +   # white on dark cells
  geom_hline(yintercept = sum(S$ref) + .5, colour = "grey30", linewidth = .6) +
  scale_fill_identity() + scale_colour_identity() + coord_fixed(ratio = 1 / 1.9) + labs(x = NULL, y = NULL) + th +   # cells 1.9x as wide as tall, room for the values
  theme(axis.text.y = element_blank(), axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5))   # row labels shown once, on the side matrix
# key, vertical: two white-to-colour bars stacked, each with its label; one min-max (0-1) scale:
# (value - column min) / (column max - column min)
vbar <- function(col, y0, label) {y <- seq(0, 1, length.out = 60); h <- .13
  list(annotate("tile", x = .1, y = y0 + h * y, width = .1, height = h / 59, fill = ramp(col)(y)),
    annotate("rect", xmin = .05, xmax = .15, ymin = y0, ymax = y0 + h, fill = NA, colour = "grey60", linewidth = .3),
    annotate("text", x = .19, y = y0 + h * c(0, 1), label = c("0", "1"), hjust = 0, size = 4.2, colour = "grey30", family = FONT),
    annotate("text", x = .32, y = y0 + h / 2, label = label, hjust = 0, size = 4.6, family = FONT))}
leg <- ggplot() +
  annotate("text", x = .05, y = .78, label = "Min-max scaled (0-1)\nwithin column", hjust = 0, vjust = 0, size = 4.6, fontface = "bold", lineheight = .9, family = FONT) +
  vbar(HEAT[["cls"]], .6, "Classification") + vbar(HEAT[["surv"]], .41, "C-index") +
  theme_void() + coord_cartesian(xlim = c(0, 1.1), ylim = c(0, 1), expand = FALSE, clip = "off")
# option 2: two sidebar columns instead of four, Mol (any molecular objective: Imol, Rmol, Bmol) and Morph (Rmorph)
side <- do.call(rbind, lapply(seq_len(nrow(S)), function(i) {o <- strsplit(S$method[i], "+", fixed = TRUE)[[1]]
  data.frame(row = S$row[i], obj = factor(c("Mol", "Morph"), levels = c("Mol", "Morph")),
    on = !S$ref[i] & c(any(o %in% c("Imol", "Rmol", "Bmol")), "Rmorph" %in% o), ref = S$ref[i])}))
pSide <- ggplot(side, aes(obj, row)) + geom_tile(aes(fill = ifelse(ref, "ref", ifelse(on, "on", "off"))), colour = "white", linewidth = 1.2) +
  scale_fill_manual(values = c(on = "#4D4D4D", off = "#EDEDED", ref = "white"), guide = "none") +
  coord_fixed() + labs(x = NULL, y = NULL) + th + theme(axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5))
legSide <- leg
saveRDS(list(pMem = pMem, pHm = pHm, leg = leg, pSide = pSide, legSide = legSide), file.path(R4, "result4_combo_heatmap_plots.rds"))   # panel e of result4_figure.R
print(S[, c("label", "AUC", "AUC_lo", "AUC_hi", "P_recall", "NSE_recall", "C_OS", "C_RFI")], digits = 3, row.names = FALSE)
message("Saved result4_combo_metrics.csv and result4_combo_heatmap_plots.rds")
