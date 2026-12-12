# scClassify cell-type annotation of the TransNEO GHIST+ predictions, following the GHIST annotation script
# (pretrained breast Xenium reference, 17 types; file name says "brain" but it is breast cancer):
#   log1p(CP10k) of the predicted scaled expression (negatives clamped to 0) -> predict with the reference
#   -> Level 2 and Level 3 self-training on the slide's own confident cells to relabel "unassigned"
#   -> fine labels + the 9-group collapse.
# Input genes: the 397 IMPRESS panel genes (transneo/ghist/cells/<slide>/expr_*.bin), as for the IMPRESS model.
# Local changes that do not change labels: test cells are predicted in chunks of ~2000 on SCC_CORES (default 4) cores (scClassify
# predicts each cell independently) instead of cvTools 10 folds on 10 cores.
# Usage: Rscript annotate_scclassify.R [slide ...]   (default: all slides in cells/)
# Output: transneo/ghist/scclassify/<slide>.csv.gz with cell_id, ct_fine, ct9
suppressPackageStartupMessages({ library(Matrix); library(SingleCellExperiment); library(scClassify); library(pbmcapply) })
source("paths.R")
ROOT <- data_root
CELLS <- file.path(ROOT, "transneo", "ghist", "cells")
OUT <- file.path(ROOT, "transneo", "ghist", "scclassify"); dir.create(OUT, showWarnings = FALSE)
train_obj <- readRDS(file.path(ROOT, "results_1_to_5", "xenium_brain_scClassify_train_obj.rds"))
CORES <- as.integer(Sys.getenv("SCC_CORES", "4")); CHUNK <- 2000L

read_expr <- function(dir, n_cells) {
  genes <- readLines(file.path(dir, "genes.txt"))
  p <- readBin(file.path(dir, "expr_p.bin"), "double", n = n_cells + 1); nnz <- p[length(p)]
  i <- readBin(file.path(dir, "expr_i.bin"), "integer", n = nnz, size = 2, signed = FALSE)
  x <- readBin(file.path(dir, "expr_x.bin"), "double", n = nnz, size = 4)
  sparseMatrix(i = i, p = as.integer(p), x = x, index1 = FALSE, dims = c(length(genes), n_cells),
    dimnames = list(genes, NULL))
}
collapse_res <- function(r) { r <- unlist(r$pearson_WKNN_limma$predRes)
  r[lengths(strsplit(r, "_")) >= 2] <- "unassigned"; r }
self_train <- function(lc, pred_res, min_n, ...) {          # Level 2 / Level 3 of the GHIST script
  keep <- names(which(table(pred_res) >= min_n))
  train_idx <- which(pred_res %in% keep & !pred_res %in% "unassigned")
  train_idx <- train_idx[sample.int(length(train_idx), min(20000, length(train_idx)))]
  train_idx <- sort(c(train_idx, which(!pred_res %in% keep)))
  train_idx <- train_idx[pred_res[train_idx] != "unassigned"]
  tab <- table(pred_res[train_idx]); train_idx <- train_idx[pred_res[train_idx] %in% names(tab)[tab >= 2]]
  test_idx <- which(pred_res %in% "unassigned")
  if (!length(test_idx)) return(pred_res)
  tr <- scClassify::train_scClassify(as.matrix(lc[, train_idx, drop = FALSE]), pred_res[train_idx], topN = 10, verbose = FALSE)
  chunks <- split(test_idx, ceiling(seq_along(test_idx) / CHUNK))
  res <- unlist(unname(pbmclapply(chunks, function(ix) collapse_res(scClassify::predict_scClassify(
    as.matrix(lc[, ix, drop = FALSE]), tr, ...)), mc.cores = CORES)))
  pred_res[names(res)] <- res; pred_res
}
lut <- c("B Cells" = "B", "CD4 T" = "T", "CD8 T" = "T", "Plasma" = "Plasma", "Macrophage" = "Macrophage",
  "CD163+ Macrophage" = "Macrophage", "IRF7+ DC" = "Myeloid (excluding macrophage)",
  "LAMP3+ DC" = "Myeloid (excluding macrophage)", "Mast cells" = "Myeloid (excluding macrophage)",
  "Firoblast" = "Stromal", "STAB2+ Endothelial" = "Stromal", "VWF+ Endothelial" = "Stromal",
  "ACTA2+ Myoepi" = "Epithelial", "KRT15+ Myoepi" = "Epithelial", "CRABP2+ Malignant" = "Malignant",
  "ECM1+ Malignant" = "Malignant", "SCGB2A2+ Malignant" = "Malignant", "unassigned" = "Unassigned")

args <- commandArgs(trailingOnly = TRUE)
slides <- if (length(args)) args else sort(list.files(CELLS))
for (sid in slides) {
  out_file <- file.path(OUT, paste0(sid, ".csv.gz"))
  if (file.exists(out_file)) { message(sid, " exists, skipped"); next }
  t0 <- Sys.time()
  md <- read.csv(gzfile(file.path(CELLS, sid, "cells.csv.gz")))
  m <- read_expr(file.path(CELLS, sid), nrow(md)); m@x[m@x < 0] <- 0
  colnames(m) <- paste0("cell", md$cell_id)
  libsz <- colSums(m); libsz[libsz <= 0] <- 1
  lc <- m %*% Diagonal(x = 1e4 / libsz); lc@x <- log1p(lc@x); colnames(lc) <- colnames(m)
  # kept sparse; each chunk is made dense only inside its worker (same values as the GHIST script's dense matrix)
  set.seed(2023)
  chunks <- split(sample(ncol(lc)), rep_len(seq_len(ceiling(ncol(lc) / CHUNK)), ncol(lc)))
  pred_res <- unlist(unname(pbmclapply(chunks, function(ix) collapse_res(scClassify::predict_scClassify(
    as.matrix(lc[, ix, drop = FALSE]), train_obj)), mc.cores = CORES)))
  pred_res <- pred_res[colnames(lc)]; message("Level1"); print(table(pred_res))
  pred_res <- self_train(lc, pred_res, 5, k = 5); message("Level2"); print(table(pred_res))
  pred_res <- self_train(lc, pred_res, 20, k = 5, cutoff_method = "static", cor_threshold_static = 0.3,
    prob_threshold = 0.5); message("Level3"); print(table(pred_res))
  ct9 <- unname(lut[pred_res]); ct9[is.na(ct9)] <- "Unassigned"
  write.csv(data.frame(cell_id = md$cell_id, ct_fine = unname(pred_res), ct9 = ct9), gzfile(out_file), row.names = FALSE)
  rm(m, lc); gc(verbose = FALSE)
  message(sprintf("%s done: %d cells, %.1f min", sid, nrow(md), as.numeric(difftime(Sys.time(), t0, units = "mins"))))
}
