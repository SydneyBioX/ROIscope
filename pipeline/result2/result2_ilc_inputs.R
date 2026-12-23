# Data_ILC inputs for Fig. 2c-f: Visium spots of the 42 sections, each labelled with its dominant
# deconvolved cell type. ROIs as in Fig. 3i (Rmol, S2omics as returned, Random from the eligible grid).
# Genes for Fig. 2f: the 2,000 most variable across whole-section pseudobulks (log2 CPM + 1).
# Output: result2/result2_ilc_cache.rds (read by result2.R).
suppressPackageStartupMessages(library(Matrix))
source("paths.R")
OUT <- file.path(data_root, "results_1_to_5")
HERE <- file.path(OUT, "result2")
ILC <- file.path(data_root, "ILC", "ilc_data")
N_GENES <- 2000L

spots_all <- read.csv(file.path(ILC, "bc_spots_um.csv"), stringsAsFactors = FALSE)
rois <- new_names(read.csv(file.path(OUT, "result3", "result3_cohort_roi_wsi_correlations", "selected_rois.csv"),
  stringsAsFactors = FALSE))
rois <- rois[rois$method %in% c("Rmol", "S2omics", "Random"), ]
samples <- sort(unique(rois$sample_id))
stopifnot(length(samples) == 42L)

point_in_polygon <- function(x, y, px, py) {
  inside <- rep(FALSE, length(x)); j <- length(px)
  for (i in seq_along(px)) {
    crosses <- ((py[i] > y) != (py[j] > y)) &
      (x < (px[j] - px[i]) * (y - py[i]) / (py[j] - py[i] + .Machine$double.eps) + px[i])
    inside <- xor(inside, crosses); j <- i
  }
  inside
}
# Spots inside one ROI row (box or polygon), as in result3_cohort_roi_whole_section.R.
roi_mask <- function(sp, r) {
  if (r$roi_shape == "polygon")
    point_in_polygon(sp$x_um, sp$y_um, as.numeric(r[c("x0", "x1", "x2", "x3")]), as.numeric(r[c("y0", "y1", "y2", "y3")]))
  else abs(sp$x_um - r$X_Coord) <= r$box_um / 2 & abs(sp$y_um - r$Y_Coord) <= r$box_um / 2
}
read_h5_counts <- function(sid) {
  f <- file.path(ILC, "h5_all", paste0(sid, "_filtered_feature_bc_matrix.h5"))
  sparseMatrix(i = rhdf5::h5read(f, "matrix/indices") + 1L, p = rhdf5::h5read(f, "matrix/indptr"),
    x = as.numeric(rhdf5::h5read(f, "matrix/data")), dims = rhdf5::h5read(f, "matrix/shape"),
    dimnames = list(make.unique(rhdf5::h5read(f, "matrix/features/name")), rhdf5::h5read(f, "matrix/barcodes")))
}
log2cpm <- function(counts) log2(counts / sum(counts) * 1e6 + 1)

comp <- list(); pw <- list(); bulk <- list()
for (s in samples) {
  sp <- spots_all[spots_all$sample_id == s & !is.na(spots_all$cell_type), ]
  path <- read.csv(file.path(ILC, "pathway_scores", paste0(s, ".csv")), check.names = FALSE)
  pmat <- as.matrix(path[match(sp$barcode, path[[1]]), -1, drop = FALSE])
  counts <- read_h5_counts(s)
  stopifnot(all(sp$barcode %in% colnames(counts)), !anyNA(pmat))
  counts <- counts[, sp$barcode]
  masks <- c(list(whole_section = rep(TRUE, nrow(sp))),
    setNames(lapply(c("Rmol", "S2omics", "Random"), function(m) roi_mask(sp, rois[rois$sample_id == s & rois$method == m, ])),
      c("Rmol", "S2omics", "Random")))
  for (m in names(masks)) {
    inside <- masks[[m]]; stopifnot(sum(inside) > 0)
    tab <- prop.table(table(sp$cell_type[inside]))
    comp[[length(comp) + 1]] <- data.frame(region = m, cell_type = names(tab), prop = as.numeric(tab),
      n = sum(inside), sample_id = s)
    pw[[length(pw) + 1]] <- data.frame(region = m, pathway = colnames(pmat),
      score = colMeans(pmat[inside, , drop = FALSE]), sample_id = s)
    bulk[[paste(s, m)]] <- Matrix::rowSums(counts[, inside, drop = FALSE])
  }
  message(s, ": ", nrow(sp), " spots")
}
comp <- do.call(rbind, comp); pw <- do.call(rbind, pw); rownames(comp) <- rownames(pw) <- NULL
comp$cell_type <- gsub(".", " ", comp$cell_type, fixed = TRUE)   # B.cells -> B cells (display only)

# Gene set: most variable whole-section genes across patients.
common <- Reduce(intersect, lapply(bulk, names))   # genes present in every section's matrix
bulk <- lapply(bulk, function(v) v[common])
section_bulk <- sapply(samples, function(s) bulk[[paste(s, "whole_section")]])
section_expr <- apply(section_bulk, 2, log2cpm)
detected <- rowSums(section_bulk > 0) == ncol(section_bulk)
genes <- names(sort(apply(section_expr[detected, ], 1, var), decreasing = TRUE))[seq_len(N_GENES)]
metrics <- list(); profiles <- list()
for (s in samples) for (m in c("Rmol", "S2omics", "Random")) {
  w <- log2cpm(bulk[[paste(s, "whole_section")]])[genes]; r <- log2cpm(bulk[[paste(s, m)]])[genes]
  n_units <- comp$n[comp$sample_id == s & comp$region == m][1]
  metrics[[length(metrics) + 1]] <- data.frame(dataset = "Data_ILC", sample_id = s, method = m,
    rho = cor(w, r, method = "spearman"), n_genes = length(genes), n_units = n_units)
  profiles[[length(profiles) + 1]] <- data.frame(dataset = "Data_ILC", sample_id = s, method = m, gene = genes,
    section_expr = unname(w), roi_expr = unname(r))
}
cache <- list(comp = comp, pw = pw, gene_metrics = do.call(rbind, metrics), gene_profiles = do.call(rbind, profiles),
  settings = list(units = "Visium spots (dominant deconvolved cell type)", n_genes = N_GENES,
    gene_selection = "top variance of whole-section log2(CPM + 1) across the 42 sections; genes detected in all sections",
    rois = "result3/result3_cohort_roi_wsi_correlations/selected_rois.csv (Rmol box, S2omics polygon, Random eligible-grid draw)"))
saveRDS(cache, file.path(HERE, "result2_ilc_cache.rds"))
message("Saved result2_ilc_cache.rds")
