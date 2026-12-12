# Random-ROI comparator for the ROI-size and grid-step sensitivity analyses: 20 seeded random windows per section and
# setting, drawn uniformly without replacement from the eligible windows (same rules as roi_size_grids.R / grid_step_grids.R).
# Settings: 0.5, 1, 1.5 and 2 mm at the 100-um step, and 1 mm at 50, 200 and 250 um (1 mm / 100 um is shared).
# For every draw: cell-type concordance with the whole section (all datasets) and, for IMPRESS, the 24 marker features
# of the Fig. 5 model (code of roi_size_response.R). Per-section cache in random_draws/sections/.
# PART: xenium_ilc | impress1 | impress2 | combine. Writes random_draws/{composition,features}.csv.
suppressPackageStartupMessages({library(SeuratObject); library(Matrix)})
source("paths.R")
ROOT <- data_root
source("core/roiscope_objectives.R"); source("core/roiscope_grid.R"); source("core/roiscope_masks.R")
OUT <- file.path(ROOT, "results_1_to_5", "sensitivity", "random_draws"); SEC <- file.path(OUT, "sections")
dir.create(SEC, recursive = TRUE, showWarnings = FALSE)
G <- file.path(ROOT, "github", "local_data", "roiscope_grid_runs"); R5 <- file.path(ROOT, "results_1_to_5", "result5")
SETTINGS <- data.frame(box_um = c(500, 1000, 1500, 2000, 1000, 1000, 1000), step_um = c(100, 100, 100, 100, 50, 200, 250))
NDRAW <- 20
args <- commandArgs(trailingOnly = TRUE); PART <- if (length(args)) args[1] else "all"
cached <- function(ds, sid) file.path(SEC, paste0(ds, "_", sid, ".rds"))
canon_xen <- function(ct) {out <- rep("Other", length(ct)); mapping <- list(
  Tumor = "Tumor_Cell|Proliferating_Tumor|Proliferative_Tumor|Inflammatory_Tumor", `T cells` = "T_Lymphocyte|Effector_T",
  `B cells` = "B_Lymphocyte", Macrophage = "Macrophage", Myeloid = "Myeloid|Dendritic", CAFs = "CAF", Endothelial = "Endothelial",
  Myoepithelial = "Myoepithelial", Epithelial = "Epithelial", Plasma = "Plasma", Stromal = "Stromal|Perivascular")
  for (label in names(mapping)) out[grepl(mapping[[label]], ct)] <- label; out}
xen_broad_labels <- function(g) {g <- sub("^[0-9]+_", "", g); out <- rep("Other", length(g)); available <- function(p) out == "Other" & grepl(p, g)
  out[grepl("Myoepi", g)] <- "Myoepithelial"; out[available("Tumor|Necrotic")] <- "Tumor"; out[available("Epithelial|Alveolar")] <- "Normal Epithelial"
  out[available("CAF|Stromal")] <- "CAF/Stromal"; out[available("Perivascular")] <- "Perivascular"; out[available("Endothelial")] <- "Endothelial"
  out[available("Macrophage|Myeloid|Dendritic")] <- "Myeloid"; out[available("Lymphocyte|Lymphoid")] <- "Lymphocyte"; out[available("Plasma")] <- "Plasma"; out}
stable_seed <- function(text) {v <- utf8ToInt(text); as.integer((sum(v * seq_along(v)) + 20261126L) %% .Machine$integer.max)}
js_sim <- function(p, q) {p <- p / sum(p); q <- q / sum(q); m <- (p + q) / 2
  kl <- function(a, b) sum(ifelse(a > 0, a * log(a / b), 0)); 1 - (0.5 * kl(p, m) + 0.5 * kl(q, m)) / log(2)}
thresholds <- readRDS(file.path(R5, "source_current_core", "impress_global_marker_thresholds.rds"))
MARKERS <- list(CD8 = c("CD8A", "CD8B"), CD163 = "CD163", PDL1 = "CD274", MKI67 = "MKI67")
DENOM <- c("CD8A", "CD8B", "CD163", "CD274", "MKI67"); COMPARTMENTS <- c("Malignant", "Stromal", "Immune")
map_compartment <- function(x) ifelse(x == "ECM1+ Malignant", "Malignant",
  ifelse(x %in% c("ACTA2+ Myoepi", "Firoblast", "Fibroblast", "VWF+ Endothelial"), "Stromal",
    ifelse(x %in% c("B Cells", "CD4 T", "IRF7+ DC", "Macrophage", "Plasma"), "Immune", NA_character_)))
marker_features <- function(pos, denom, compartment, inside) {
  out <- list(); ct <- compartment[inside]
  for (marker in names(MARKERS)) {
    p <- pos[[marker]][inside]; ip <- (pos[[marker]] | denom)[inside]; n_all <- sum(p, na.rm = TRUE)
    for (comp in COMPARTMENTS) {
      use <- ct == comp & !is.na(ct); n <- sum(use); np <- sum(p[use]); ni <- sum(ip[use])
      out[[paste0(marker, "_areaRatio_", comp)]] <- if (n > 0) np / n else NA_real_
      out[[paste0(marker, "_purity_", comp)]] <- if (ni > 0) np / ni else NA_real_
      out[[paste0(marker, "_prop_", comp)]] <- if (n_all > 0) np / n_all else 0
    }
  }
  out
}

# cells: selection units (x_um, y_um, cell_type); ev: evaluation labels; fx: optional function(inside) -> feature list (IMPRESS)
run_section <- function(ds, sid, cells, ev, fx = NULL) {
  f <- cached(ds, sid); if (file.exists(f)) return(invisible(NULL))
  mask <- readRDS(file.path(G, ds, sid, "tissue_mask.rds"))
  lev <- sort(unique(ev$type)); whole <- tabulate(match(ev$type, lev), length(lev))
  comp <- feats <- list()
  for (i in seq_len(nrow(SETTINGS))) {
    b <- SETTINGS$box_um[i]; st <- SETTINGS$step_um[i]
    g <- tryCatch(roiscope_score_grid(cells, NULL, NULL, mask, box_um = b, step_um = st, min_units = 30),
      error = function(e) {message(ds, " ", sid, " ", b, "/", st, ": ", conditionMessage(e)); NULL})
    if (is.null(g) || !any(g$eligible)) next
    el <- which(g$eligible); set.seed(stable_seed(paste(ds, sid, b, st, "draws")))
    k <- el[sample.int(length(el), min(NDRAW, length(el)))]
    for (d in seq_along(k)) {
      x0 <- g$X_Coord[k[d]]; y0 <- g$Y_Coord[k[d]]; h <- b / 2
      ins <- abs(ev$x - x0) <= h & abs(ev$y - y0) <= h
      comp[[length(comp) + 1]] <- data.frame(dataset = ds, sample_id = sid, box_um = b, step_um = st, draw = d, X_Coord = x0, Y_Coord = y0,
        n_eligible = length(el), js_similarity = if (any(ins)) js_sim(tabulate(match(ev$type[ins], lev), length(lev)), whole) else NA)
      if (!is.null(fx)) feats[[length(feats) + 1]] <- data.frame(sid = sid, box_um = b, step_um = st, draw = d, fx(x0, y0, h), check.names = FALSE)
    }
  }
  saveRDS(list(comp = do.call(rbind, comp), feats = if (length(feats)) do.call(rbind, feats)), f)
}

if (PART %in% c("all", "xenium_ilc")) {
xen <- readRDS(file.path(ROOT, "xenium", "Xenium_Breast_Cancer_All_Samples_Clean.rds")); md_all <- xen@meta.data; rm(xen); invisible(gc())
for (sid in sort(unique(md_all$sample_id))) {
  md <- md_all[md_all$sample_id == sid & is.finite(md_all$x_centroid) & is.finite(md_all$y_centroid), ]
  type <- canon_xen(md$cell_type); keep <- type != "Other"; broad <- xen_broad_labels(md$cell_type)
  run_section("xenium", sid, data.frame(x_um = md$x_centroid[keep], y_um = md$y_centroid[keep], cell_type = type[keep]),
    data.frame(x = md$x_centroid[broad != "Other"], y = md$y_centroid[broad != "Other"], type = broad[broad != "Other"]))
  message("xenium ", sid)
}
spot_all <- read.csv(file.path(ROOT, "ILC", "ilc_data", "bc_spots_um.csv"), stringsAsFactors = FALSE)
for (sid in sort(list.dirs(file.path(G, "ilc"), full.names = FALSE, recursive = FALSE))) {
  if (!file.exists(file.path(G, "ilc", sid, "tissue_mask.rds"))) next
  sp <- spot_all[spot_all$sample_id == sid & is.finite(spot_all$x_um) & is.finite(spot_all$y_um) & !is.na(spot_all$cell_type), ]
  run_section("ilc", sid, sp[, c("x_um", "y_um", "cell_type")], data.frame(x = sp$x_um, y = sp$y_um, type = sp$cell_type))
  message("ilc ", sid)
}
}
rds <- list.files(file.path(ROOT, "impress/impress_analysis/impress_data/impress_raw/seurat_objects"), "_Seurat[.]rds$", full.names = TRUE)
names(rds) <- sub(".*(HER2_[0-9]+)_Seurat[.]rds$", "\\1", basename(rds))
imp_ids <- setdiff(names(rds), "HER2_086"); imp_ids <- imp_ids[order(-file.size(rds[imp_ids]))]
todo <- switch(PART, all = imp_ids, impress1 = imp_ids[c(TRUE, FALSE)], impress2 = imp_ids[c(FALSE, TRUE)], character(0))
for (sid in todo) {
  if (file.exists(cached("impress", sid))) next
  o <- readRDS(rds[[sid]]); md_full <- o@meta.data
  counts <- GetAssayData(o, assay = "RNA", layer = "counts"); counts <- counts[rownames(counts) != "cell-id", , drop = FALSE]; rm(o)
  lib <- Matrix::colSums(counts)
  expr <- matrix(0, ncol(counts), length(DENOM), dimnames = list(colnames(counts), DENOM)); have <- intersect(DENOM, rownames(counts))
  expr[, have] <- t(log1p(sweep(as.matrix(counts[have, , drop = FALSE]), 2, lib / 1e4, "/"))); rm(counts); invisible(gc())
  pos <- lapply(MARKERS, function(gs) Reduce(`|`, lapply(gs, function(g) expr[, g] >= thresholds[[g]])))
  denom <- Reduce(`|`, lapply(DENOM, function(g) expr[, g] >= thresholds[[g]]))
  cmp <- map_compartment(md_full$cell_type); fxx <- md_full$x_centroid * 1.253; fyy <- md_full$y_centroid * 1.253
  fx <- function(x0, y0, h) {ins <- abs(fxx - x0) <= h & abs(fyy - y0) <= h
    data.frame(n_cells = sum(ins), as.data.frame(marker_features(pos, denom, cmp, ins), check.names = FALSE), check.names = FALSE)}
  md <- md_full[!is.na(md_full$cell_type) & md_full$cell_type != "unassigned" & is.finite(md_full$x_centroid) & is.finite(md_full$y_centroid), ]
  cells <- data.frame(x_um = md$x_centroid * 1.253, y_um = md$y_centroid * 1.253, cell_type = md$cell_type)
  run_section("impress", sid, cells, data.frame(x = cells$x_um, y = cells$y_um, type = cells$cell_type), fx)
  message("impress ", sid)
}
if (!PART %in% c("all", "combine")) quit(save = "no")
res <- lapply(list.files(SEC, full.names = TRUE), readRDS)
write.csv(do.call(rbind, lapply(res, `[[`, "comp")), file.path(OUT, "composition.csv"), row.names = FALSE)
clinical <- read.csv(file.path(ROOT, "impress/impress_lasso_analysis/cohort_meta.csv"), check.names = FALSE)
clinical$sid <- sprintf("HER2_%03d", as.integer(clinical[["Unique ID"]])); truth <- setNames(clinical$pCR, clinical$sid)
fe <- do.call(rbind, lapply(res, `[[`, "feats")); fe$truth <- truth[fe$sid]
write.csv(fe, file.path(OUT, "features.csv"), row.names = FALSE)
message("done: ", length(res), " sections")
