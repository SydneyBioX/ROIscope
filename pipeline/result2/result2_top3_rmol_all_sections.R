# Sensitivity of cell-type classification to the choice of Rmol window, in all 12 BCxenium sections
# (Supplementary Fig. 5). Extends result2_s1top_panels.R from S1_Top to every section, with the same design:
#   - windows: eligible 1-mm windows of each saved grid ranked by Rmol; the three highest-ranked non-overlapping windows
#   - random forest as in Fig. 2g (log1p CP10k; scaling and 30-PC PCA fitted on training cells only; 200 trees),
#     trained on a random 80% of the cells in the window and tested on cells outside it (<=2,000 per type); 20 repeats
# Writes top3_rmol_windows_all_sections.csv, top3_rmol_balanced_accuracy_all_sections.csv and
# top3_rmol_cells_all_sections.rds (cell positions and broad types, for the maps).
suppressPackageStartupMessages({library(SeuratObject); library(Matrix); library(randomForest)})
source("paths.R")
ROOT <- data_root; HALF <- 500; NREP <- 20L
OUT <- file.path(ROOT, "results_1_to_5", "result2")
G <- file.path(ROOT, "github/local_data/roiscope_grid_runs/xenium")
xen_broad_labels <- function(g) {g <- sub("^[0-9]+_", "", g); out <- rep("Other", length(g)); available <- function(pattern) out == "Other" & grepl(pattern, g)
  out[grepl("Myoepi", g)] <- "Myoepithelial"; out[available("Tumor|Necrotic")] <- "Tumor"; out[available("Epithelial|Alveolar")] <- "Normal Epithelial"
  out[available("CAF|Stromal")] <- "CAF/Stromal"; out[available("Perivascular")] <- "Perivascular"; out[available("Endothelial")] <- "Endothelial"
  out[available("Macrophage|Myeloid|Dendritic")] <- "Myeloid"; out[available("Lymphocyte|Lymphoid")] <- "Lymphocyte"; out[available("Plasma")] <- "Plasma"; out}
top3 <- function(sid) {
  g <- new_names(read.csv(gzfile(file.path(G, sid, "grid_scores.csv.gz"))))
  g <- g[as.logical(g$eligible) & is.finite(g$Rmol), ]; g <- g[order(-g$Rmol), ]
  top <- g[0, ]
  for (k in seq_len(nrow(g))) {
    if (!nrow(top) || all(abs(top$X_Coord - g$X_Coord[k]) >= 2 * HALF | abs(top$Y_Coord - g$Y_Coord[k]) >= 2 * HALF)) top <- rbind(top, g[k, ])
    if (nrow(top) == 3) break
  }
  data.frame(sample_id = sid, rank = seq_len(nrow(top)), X_Coord = top$X_Coord, Y_Coord = top$Y_Coord, D = top$D, Rmol = top$Rmol,
    js_similarity = 1 + top$Rmol / log(2))
}
xen <- readRDS(file.path(ROOT, "xenium", "Xenium_Breast_Cancer_All_Samples_Clean.rds"))
sids <- sort(unique(xen$orig.ident))
data <- lapply(sids, function(sid) {
  cn <- LayerData(xen[["RNA"]], layer = paste0("counts.", sid)); md <- xen@meta.data[colnames(cn), ]
  lib <- Matrix::colSums(cn); keep <- lib > 0
  X <- as(Diagonal(x = 1e4 / lib[keep]) %*% t(cn[, keep]), "CsparseMatrix"); X@x <- log1p(X@x)
  list(sid = sid, X = X, bt = xen_broad_labels(md$cell_type[keep]), x = md$x_centroid[keep], y = md$y_centroid[keep])
})
rm(xen); invisible(gc())
windows <- do.call(rbind, lapply(sids, top3))
one_section <- function(d) {
  w <- windows[windows$sample_id == d$sid, ]
  do.call(rbind, lapply(seq_len(nrow(w)), function(rk) {
    ins <- abs(d$x - w$X_Coord[rk]) <= HALF & abs(d$y - w$Y_Coord[rk]) <= HALF
    do.call(rbind, lapply(seq_len(NREP), function(r) {set.seed(100 * rk + r); tr <- sample(which(ins), round(.8 * sum(ins)))
      te <- unlist(lapply(sort(unique(d$bt[!ins])), function(t) {z <- which(!ins & d$bt == t); if (length(z) > 2000) z <- sample(z, 2000); z}))
      xtr <- as.matrix(d$X[tr, ]); xte <- as.matrix(d$X[te, ]); mu <- colMeans(xtr); sdv <- apply(xtr, 2, sd); gg <- is.finite(sdv) & sdv > 0
      ztr <- sweep(sweep(xtr[, gg], 2, mu[gg]), 2, sdv[gg], "/"); pc <- prcomp(ztr, center = FALSE, scale. = FALSE, rank. = 30)
      pte <- sweep(sweep(xte[, gg], 2, mu[gg]), 2, sdv[gg], "/") %*% pc$rotation
      pred <- as.character(predict(randomForest(pc$x, factor(d$bt[tr]), ntree = 200), pte)); yt <- d$bt[te]
      data.frame(sample_id = d$sid, rank = rk, rep = r, n_in = sum(ins), balanced_accuracy = mean(tapply(pred == yt, yt, mean)))}))
  }))
}
acc <- parallel::mclapply(data, one_section, mc.cores = 6L)
bad <- vapply(acc, inherits, logical(1), "try-error"); if (any(bad)) stop("failed: ", paste(sids[bad], collapse = ", "))
acc <- do.call(rbind, acc)
write.csv(windows, file.path(OUT, "top3_rmol_windows_all_sections.csv"), row.names = FALSE)
write.csv(acc, file.path(OUT, "top3_rmol_balanced_accuracy_all_sections.csv"), row.names = FALSE)
saveRDS(do.call(rbind, lapply(data, function(d) data.frame(sample_id = d$sid, x = d$x, y = d$y, type = d$bt))),
  file.path(OUT, "top3_rmol_cells_all_sections.rds"))
print(aggregate(balanced_accuracy ~ sample_id + rank, acc, mean))
message("done")
