# IMPRESS example, not shown in the paper (counterpart of result2_s1top_panels.R): one IMPRESS section with its top-3 Rmol windows.
#   - windows: eligible 1-mm windows of the saved HER2_105 grid ranked by Rmol; three highest-ranked non-overlapping
#   - map: H&E-predicted cell types of every cell (no H&E image of IMPRESS is available locally); zooms show the windows
#   - balanced accuracy: random forest as in Fig. 2g (log1p CP10k; scaling and 30-PC PCA fitted on training cells;
#     200 trees) trained on a random 80% of the cells in the window and tested outside it (<=2,000 per type); 20 repeats
# Writes impress_he105_panels_w.rds, read by result2.R.
suppressPackageStartupMessages({library(ggplot2); library(patchwork); library(SeuratObject); library(Matrix); library(randomForest)})
source("paths.R")
ROOT <- data_root; SID <- "HER2_105"; HALF <- 500; UM <- 1.253
RANK_COL <- c(`1` = "#2a78d6", `2` = "#eb6834", `3` = "#1baf7a")
g <- new_names(read.csv(gzfile(file.path(ROOT, "github/local_data/roiscope_grid_runs/impress", SID, "grid_scores.csv.gz"))))
g <- g[as.logical(g$eligible) & is.finite(g$Rmol), ]; g <- g[order(-g$Rmol), ]
top <- g[0, ]
for (k in seq_len(nrow(g))) {if (!nrow(top) || all(abs(top$X_Coord - g$X_Coord[k]) >= 2 * HALF | abs(top$Y_Coord - g$Y_Coord[k]) >= 2 * HALF)) top <- rbind(top, g[k, ])
  if (nrow(top) == 3) break}
top$rank <- 1:3; top$label_y <- top$Y_Coord - HALF - 450
o <- readRDS(list.files(file.path(ROOT, "impress/impress_analysis/impress_data/impress_raw/seurat_objects"), paste0(SID, "_Seurat[.]rds$"), full.names = TRUE))
cn <- LayerData(o[["RNA"]], layer = "counts"); cn <- cn[rownames(cn) != "cell-id", , drop = FALSE]
md <- o@meta.data[match(colnames(cn), rownames(o@meta.data)), ]; rm(o); invisible(gc())
lib <- Matrix::colSums(cn); keep <- lib > 0 & is.finite(md$x_centroid)
cells <- data.frame(x = md$x_centroid[keep] * UM, y = md$y_centroid[keep] * UM, type = md$cell_type[keep])
cells$type[cells$type == "Firoblast"] <- "Fibroblast"; cells$type[cells$type == "unassigned"] <- "Unassigned"
TYPES <- sort(setdiff(unique(cells$type), "Unassigned"))
TCOL <- setNames(c("#332288", "#88CCEE", "#44AA99", "#117733", "#999933", "#DDCC77", "#CC6677", "#882255", "#AA4499", "#667780")[seq_along(TYPES)], TYPES)
TCOL <- c(TCOL, Unassigned = "#E3E3E3")
poly <- do.call(rbind, lapply(seq_len(nrow(top)), function(i) data.frame(rank_f = factor(i), x = top$X_Coord[i] + c(-HALF, HALF, HALF, -HALF), y = top$Y_Coord[i] + c(-HALF, -HALF, HALF, HALF))))
xr <- range(cells$x) + c(-200, 200); yr <- range(cells$y) + c(-200, 200)
# unassigned cells are drawn first (underneath); plot order only, the analysis below uses `cells` unchanged
pA <- ggplot(cells[order(cells$type != "Unassigned"), ], aes(x, y, colour = type)) + scattermore::geom_scattermore(pointsize = 2.2, pixels = c(1400, 1400)) +
  geom_polygon(data = poly, aes(x, y, group = rank_f), inherit.aes = FALSE, fill = NA, colour = RANK_COL[as.character(poly$rank_f)], linewidth = 1.1) +
  geom_label(data = top, aes(X_Coord, label_y, label = rank), inherit.aes = FALSE, colour = RANK_COL[as.character(top$rank)], fill = "white", fontface = "bold", size = 4) +
  scale_colour_manual(values = TCOL, name = NULL, guide = guide_legend(override.aes = list(size = 5), ncol = 3)) + scale_y_reverse() +
  coord_fixed(xlim = xr, ylim = rev(yr), expand = FALSE) + theme_void()
insets <- lapply(seq_len(nrow(top)), function(i) {z <- cells[abs(cells$x - top$X_Coord[i]) <= HALF & abs(cells$y - top$Y_Coord[i]) <= HALF, ]
  ggplot(z, aes(x, y, colour = type)) + geom_point(size = .7) + scale_colour_manual(values = TCOL, guide = "none") +
    annotate("rect", xmin = top$X_Coord[i] - HALF, xmax = top$X_Coord[i] + HALF, ymin = top$Y_Coord[i] - HALF, ymax = top$Y_Coord[i] + HALF, fill = NA, colour = RANK_COL[[i]], linewidth = 1.3) +
    scale_y_reverse() + coord_fixed(xlim = top$X_Coord[i] + c(-HALF, HALF), ylim = top$Y_Coord[i] + c(HALF, -HALF), expand = FALSE) +
    labs(title = paste("Rank", i)) + theme_void() + theme(plot.title = element_text(colour = RANK_COL[[i]], face = "bold"))})
insets <- wrap_plots(insets, nrow = 1)
# balanced accuracy per window
X <- as(Diagonal(x = 1e4 / lib[keep]) %*% t(cn[, keep]), "CsparseMatrix"); X@x <- log1p(X@x); bt <- cells$type
acc <- do.call(rbind, lapply(seq_len(nrow(top)), function(rk) {ins <- abs(cells$x - top$X_Coord[rk]) <= HALF & abs(cells$y - top$Y_Coord[rk]) <= HALF
  do.call(rbind, lapply(1:20, function(r) {set.seed(100 * rk + r); tr <- sample(which(ins), round(.8 * sum(ins)))
    te <- unlist(lapply(setdiff(sort(unique(bt[!ins])), "Unassigned"), function(t) {w <- which(!ins & bt == t); if (length(w) > 2000) w <- sample(w, 2000); w}))
    xtr <- as.matrix(X[tr, ]); xte <- as.matrix(X[te, ]); mu <- colMeans(xtr); sdv <- apply(xtr, 2, sd); gg <- is.finite(sdv) & sdv > 0
    ztr <- sweep(sweep(xtr[, gg], 2, mu[gg]), 2, sdv[gg], "/"); pc <- prcomp(ztr, center = FALSE, scale. = FALSE, rank. = min(30, nrow(ztr) - 1))
    pte <- sweep(sweep(xte[, gg], 2, mu[gg]), 2, sdv[gg], "/") %*% pc$rotation
    pred <- as.character(predict(randomForest(pc$x, factor(bt[tr]), ntree = 200), pte)); yt <- bt[te]
    data.frame(rank = rk, rep = r, n_in = sum(ins), balanced_accuracy = mean(tapply(pred == yt, yt, mean)))}))}))
saveRDS(list(pA = pA, insets = insets, acc = acc, top = top[c("X_Coord", "Y_Coord", "D", "Rmol", "rank")], sample_id = SID),
  file.path(ROOT, "results_1_to_5/result2/impress_he105_panels_w.rds"))
print(top[c("rank", "X_Coord", "Y_Coord", "D", "Rmol")]); print(aggregate(balanced_accuracy ~ rank, acc, mean))
