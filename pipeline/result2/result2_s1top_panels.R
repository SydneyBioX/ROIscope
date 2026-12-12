# S1_Top cell map (Fig. 2a) and its top-3 Rmol windows from the core ROIscope pipeline.
#   - windows: eligible 1-mm windows of the saved S1_Top grid ranked by Rmol; the three highest-ranked non-overlapping windows
#   - balanced accuracy: random forest as in Fig. 2g (log1p CP10k; scaling and 30-PC PCA fitted on training cells only;
#     200 trees) trained on a random 80% of the cells in the window and tested outside it (<=2,000 cells per type); 20 repeats
# Writes xenium_s1top_he_panels_w.rds and xenium_s1top_roi_classifier_acc_w.rds, read by result2.R.
suppressPackageStartupMessages({library(ggplot2); library(SeuratObject); library(Matrix); library(randomForest)})
source("paths.R")
ROOT <- data_root; SID <- "S1_Top"; HALF <- 500
RANK_COL <- c(`1` = "#2a78d6", `2` = "#eb6834", `3` = "#1baf7a")
g <- new_names(read.csv(gzfile(file.path(ROOT, "github/local_data/roiscope_grid_runs/xenium", SID, "grid_scores.csv.gz"))))
g <- g[as.logical(g$eligible) & is.finite(g$Rmol), ]; g <- g[order(-g$Rmol), ]
top <- g[0, ]
for (k in seq_len(nrow(g))) {if (!nrow(top) || all(abs(top$X_Coord - g$X_Coord[k]) >= 2 * HALF | abs(top$Y_Coord - g$Y_Coord[k]) >= 2 * HALF)) top <- rbind(top, g[k, ])
  if (nrow(top) == 3) break}
top$rank <- 1:3; top$rank_f <- factor(top$rank); top$label_y <- top$Y_Coord - 620
# H&E raster in um coordinates (taken from the registered S1_Top image used previously)
old <- readRDS(file.path(ROOT, "results_1_to_5/result2/source/xenium_s1top_he_panels_w_before_core_w.rds"))
k <- which(vapply(old$insets[[1]]$layers, function(l) inherits(l$geom, "GeomRasterAnn"), logical(1)))
gp <- old$insets[[1]]$layers[[k]]$geom_params
poly <- do.call(rbind, lapply(seq_len(nrow(top)), function(i) data.frame(rank_f = top$rank_f[i],
  x = top$X_Coord[i] + c(-HALF, HALF, HALF, -HALF), y = top$Y_Coord[i] + c(-HALF, -HALF, HALF, HALF))))
pA <- ggplot() + annotation_raster(gp$raster, xmin = gp$xmin, xmax = gp$xmax, ymin = gp$ymin, ymax = gp$ymax) +
  geom_polygon(data = poly, aes(x, y, group = rank_f, colour = rank_f), fill = NA, linewidth = 1.1) +
  geom_label(data = top, aes(X_Coord, label_y, label = rank, colour = rank_f), fill = "white", fontface = "bold", size = 4) +
  scale_colour_manual(values = RANK_COL, guide = "none") + scale_y_reverse() +
  coord_fixed(xlim = c(gp$xmin, gp$xmax), ylim = c(gp$ymax, gp$ymin), expand = FALSE) + theme_void()
insets <- lapply(seq_len(nrow(top)), function(i) {pz <- poly[poly$rank_f == i, ]
  ggplot() + annotation_raster(gp$raster, xmin = gp$xmin, xmax = gp$xmax, ymin = gp$ymin, ymax = gp$ymax) +
    geom_polygon(data = pz, aes(x, y), fill = NA, colour = RANK_COL[[i]], linewidth = 1.3) + scale_y_reverse() +
    coord_fixed(xlim = top$X_Coord[i] + c(-HALF, HALF), ylim = top$Y_Coord[i] + c(HALF, -HALF), expand = FALSE) +
    labs(title = paste("Rank", i)) + theme_void() + theme(plot.title = element_text(colour = RANK_COL[[i]], face = "bold"))})
insets <- patchwork::wrap_plots(insets, nrow = 1)   # result2.R expects a patchwork of the three zooms
saveRDS(list(pA = pA, insets = insets, top = top[c("X_Coord", "Y_Coord", "D", "Rmol", "rank")]), file.path(ROOT, "results_1_to_5/result2/xenium_s1top_he_panels_w.rds"))

# balanced accuracy for each window
xen_broad_labels <- function(g) {g <- sub("^[0-9]+_", "", g); out <- rep("Other", length(g)); available <- function(pattern) out == "Other" & grepl(pattern, g)
  out[grepl("Myoepi", g)] <- "Myoepithelial"; out[available("Tumor|Necrotic")] <- "Tumor"; out[available("Epithelial|Alveolar")] <- "Normal Epithelial"
  out[available("CAF|Stromal")] <- "CAF/Stromal"; out[available("Perivascular")] <- "Perivascular"; out[available("Endothelial")] <- "Endothelial"
  out[available("Macrophage|Myeloid|Dendritic")] <- "Myeloid"; out[available("Lymphocyte|Lymphoid")] <- "Lymphocyte"; out[available("Plasma")] <- "Plasma"; out}
xen <- readRDS(file.path(ROOT, "xenium", "Xenium_Breast_Cancer_All_Samples_Clean.rds"))
cn <- LayerData(xen[["RNA"]], layer = paste0("counts.", SID)); md <- xen@meta.data[colnames(cn), ]; rm(xen); invisible(gc())
lib <- Matrix::colSums(cn); keep <- lib > 0
X <- as(Diagonal(x = 1e4 / lib[keep]) %*% t(cn[, keep]), "CsparseMatrix"); X@x <- log1p(X@x)
bt <- xen_broad_labels(md$cell_type[keep]); xc <- md$x_centroid[keep]; yc <- md$y_centroid[keep]
acc <- do.call(rbind, lapply(seq_len(nrow(top)), function(rk) {ins <- abs(xc - top$X_Coord[rk]) <= HALF & abs(yc - top$Y_Coord[rk]) <= HALF
  do.call(rbind, lapply(1:20, function(r) {set.seed(100 * rk + r); tr <- sample(which(ins), round(.8 * sum(ins)))
    te <- unlist(lapply(sort(unique(bt[!ins])), function(t) {w <- which(!ins & bt == t); if (length(w) > 2000) w <- sample(w, 2000); w}))
    xtr <- as.matrix(X[tr, ]); xte <- as.matrix(X[te, ]); mu <- colMeans(xtr); sdv <- apply(xtr, 2, sd); gg <- is.finite(sdv) & sdv > 0
    ztr <- sweep(sweep(xtr[, gg], 2, mu[gg]), 2, sdv[gg], "/"); pc <- prcomp(ztr, center = FALSE, scale. = FALSE, rank. = 30)
    pte <- sweep(sweep(xte[, gg], 2, mu[gg]), 2, sdv[gg], "/") %*% pc$rotation
    pred <- as.character(predict(randomForest(pc$x, factor(bt[tr]), ntree = 200), pte)); yt <- bt[te]
    data.frame(rank = rk, rep = r, n_in = sum(ins), balanced_accuracy = mean(tapply(pred == yt, yt, mean)))}))}))
saveRDS(acc, file.path(ROOT, "results_1_to_5/result2/xenium_s1top_roi_classifier_acc_w.rds"))
# cell positions and broad types for the spatial cell-type map in Fig. 2a
h <- readRDS(file.path(ROOT, "results_1_to_5/result2/xenium_s1top_he_panels_w.rds")); h$cells <- data.frame(x = xc, y = yc, type = bt)
saveRDS(h, file.path(ROOT, "results_1_to_5/result2/xenium_s1top_he_panels_w.rds"))
print(top[c("rank", "X_Coord", "Y_Coord", "D", "Rmol")]); print(aggregate(balanced_accuracy ~ rank, acc, mean))
