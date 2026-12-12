# Grid-step sensitivity, step 1: score grids and select 1-mm ROIs with window steps of 50, 100, 200 and 250 um.
# Inputs and rules are those of github/roi_generation/run_all_objectives.R (same cell labels, saved tissue masks,
# 1-mm window, >= 30 units, window fully inside the mask); pathway scores are the saved per-cell AUCell scores
# (IMPRESS only, for Amol(metabolism); recomputed with AUCell for every kept cell and cached in grid_step/metab/).
# Random ROIs are a seeded uniform draw from the eligible windows of each step. The 100-um run must reproduce the paper's Rmol (all datasets) and Amol(metabolism) (IMPRESS) ROIs.
# Writes grid_step/selected_rois.csv and grid_step/composition.csv (column box_um is the window side, 1000 throughout).
suppressPackageStartupMessages({library(SeuratObject); library(Matrix)})
source("paths.R")
ROOT <- data_root
source("core/roiscope_objectives.R"); source("core/roiscope_grid.R"); source("core/roiscope_masks.R")
OUT <- file.path(ROOT, "results_1_to_5", "sensitivity", "grid_step"); dir.create(OUT, recursive = TRUE, showWarnings = FALSE)
G <- file.path(ROOT, "github", "local_data", "roiscope_grid_runs")
STEPS <- c(50, 100, 200, 250); BOX <- 1000
SEC <- file.path(OUT, "sections"); dir.create(SEC, showWarnings = FALSE)
args <- commandArgs(trailingOnly = TRUE); PART <- if (length(args)) args[1] else "all"   # xenium_ilc | impress1 | impress2 | combine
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

# One section: cells (selection labels), eval (evaluation labels for every evaluated unit), optional metabolism score.
run_section <- function(ds, sid, cells, ev, metab = NULL) {
  f <- cached(ds, sid); if (file.exists(f)) return(readRDS(f))
  mask <- readRDS(file.path(G, ds, sid, "tissue_mask.rds"))
  lev <- sort(unique(ev$type)); whole <- tabulate(match(ev$type, lev), length(lev))
  rows <- list(); comp <- list()
  for (st in STEPS) {b <- BOX
    pw <- if (is.null(metab)) NULL else matrix(metab, ncol = 1, dimnames = list(NULL, "metabolism"))
    g <- tryCatch(roiscope_score_grid(cells, pw, NULL, mask, box_um = b, step_um = st, min_units = 30), error = function(e) {message(ds, " ", sid, " ", st, " um: ", conditionMessage(e)); NULL})
    if (is.null(g) || !any(g$eligible)) {rows[[length(rows) + 1]] <- data.frame(dataset = ds, sample_id = sid, step_um = st, box_um = b,
      method = NA, X_Coord = NA, Y_Coord = NA, n_units = NA, n_eligible = 0); next}
    sel <- list(Rmol = roiscope_select_from_grid(g, "Rmol", method = "euclidean"))
    if (!is.null(metab)) sel$metabolism <- roiscope_select_from_grid(g, "Amol_metabolism", method = "euclidean")
    el <- which(g$eligible); set.seed(stable_seed(paste(ds, sid, "step", st))); k <- el[sample.int(length(el), 1L)]
    sel$Random <- g[k, ]
    for (m in names(sel)) {
      s <- sel[[m]]; h <- b / 2; ins <- abs(ev$x - s$X_Coord) <= h & abs(ev$y - s$Y_Coord) <= h
      rows[[length(rows) + 1]] <- data.frame(dataset = ds, sample_id = sid, step_um = st, box_um = b, method = m, X_Coord = s$X_Coord,
        Y_Coord = s$Y_Coord, n_units = s$D, n_eligible = length(el))
      if (any(ins)) comp[[length(comp) + 1]] <- data.frame(dataset = ds, sample_id = sid, step_um = st, box_um = b, method = m,
        js_similarity = js_sim(tabulate(match(ev$type[ins], lev), length(lev)), whole))
    }
  }
  out <- list(rois = do.call(rbind, rows), comp = do.call(rbind, comp)); saveRDS(out, f); out
}

res <- list()
if (PART %in% c("all", "xenium_ilc")) {
# BCxenium (selection: 11 canonical groups; evaluation: nine broad classes, as Fig. 2)
xen <- readRDS(file.path(ROOT, "xenium", "Xenium_Breast_Cancer_All_Samples_Clean.rds")); md_all <- xen@meta.data; rm(xen); invisible(gc())
for (sid in sort(unique(md_all$sample_id))) {
  md <- md_all[md_all$sample_id == sid & is.finite(md_all$x_centroid) & is.finite(md_all$y_centroid), ]
  type <- canon_xen(md$cell_type); keep <- type != "Other"
  broad <- xen_broad_labels(md$cell_type)
  res[[length(res) + 1]] <- run_section("xenium", sid, data.frame(x_um = md$x_centroid[keep], y_um = md$y_centroid[keep], cell_type = type[keep]),
    data.frame(x = md$x_centroid[broad != "Other"], y = md$y_centroid[broad != "Other"], type = broad[broad != "Other"]))
  message("xenium ", sid)
}
# Data_ILC (dominant CARD cell type per spot)
spot_all <- read.csv(file.path(ROOT, "ILC", "ilc_data", "bc_spots_um.csv"), stringsAsFactors = FALSE)
for (sid in sort(list.dirs(file.path(G, "ilc"), full.names = FALSE, recursive = FALSE))) {
  if (!file.exists(file.path(G, "ilc", sid, "tissue_mask.rds"))) next
  sp <- spot_all[spot_all$sample_id == sid & is.finite(spot_all$x_um) & is.finite(spot_all$y_um) & !is.na(spot_all$cell_type), ]
  res[[length(res) + 1]] <- run_section("ilc", sid, sp[, c("x_um", "y_um", "cell_type")], data.frame(x = sp$x_um, y = sp$y_um, type = sp$cell_type))
  message("ilc ", sid)
}
}
# IMPRESS (cell types without unassigned; Amol(metabolism) from the saved per-cell AUCell scores)
rds <- list.files(file.path(ROOT, "impress/impress_analysis/impress_data/impress_raw/seurat_objects"), "_Seurat[.]rds$", full.names = TRUE)
names(rds) <- sub(".*(HER2_[0-9]+)_Seurat[.]rds$", "\\1", basename(rds))
GENESETS <- readRDS("core/Hs_bp_genesets.rds")
imp_ids <- setdiff(names(rds), "HER2_086"); imp_ids <- imp_ids[order(-file.size(rds[imp_ids]))]   # largest first, alternated
todo <- switch(PART, all = imp_ids, impress1 = imp_ids[c(TRUE, FALSE)], impress2 = imp_ids[c(FALSE, TRUE)], character(0))
for (sid in todo) {
  if (file.exists(cached("impress", sid))) next
  obj <- readRDS(rds[[sid]]); md <- obj@meta.data
  md <- md[!is.na(md$cell_type) & md$cell_type != "unassigned" & is.finite(md$x_centroid) & is.finite(md$y_centroid), ]
  # AUCell on every kept cell, as run_all_objectives.R (the saved pathway_scores CSVs cover only a subset of cells)
  expr <- SeuratObject::GetAssayData(obj, assay = "RNA", layer = "counts")[, rownames(md), drop = FALSE]; rm(obj)
  mf <- file.path(OUT, "metab", paste0(sid, ".rds")); dir.create(dirname(mf), showWarnings = FALSE)
  if (file.exists(mf)) metab <- readRDS(mf) else {
    metab <- compute_pathway_scores(expr, gene_sets = GENESETS, ncores = 3)[rownames(md), "metabolism"]; saveRDS(metab, mf)}
  rm(expr); invisible(gc())
  cells <- data.frame(x_um = md$x_centroid * 1.253, y_um = md$y_centroid * 1.253, cell_type = md$cell_type)
  res[[length(res) + 1]] <- run_section("impress", sid, cells, data.frame(x = cells$x_um, y = cells$y_um, type = cells$cell_type), metab)
  message("impress ", sid)
}
if (!PART %in% c("all", "combine")) quit(save = "no")
res <- lapply(list.files(SEC, full.names = TRUE), readRDS)
rois <- do.call(rbind, lapply(res, `[[`, "rois")); comp <- do.call(rbind, lapply(res, `[[`, "comp"))
write.csv(rois, file.path(OUT, "selected_rois.csv"), row.names = FALSE)
write.csv(comp, file.path(OUT, "composition.csv"), row.names = FALSE)

# check: the 100-um step reproduces the paper's ROIs
chk <- function(ds, m, ref) {a <- rois[rois$dataset == ds & rois$step_um == 100 & rois$method %in% m, ]; x <- merge(a, ref, by = "sample_id")
  cat(ds, m, ": 1-mm ROI identical in", sum(abs(x$X_Coord - x$rx) < 1 & abs(x$Y_Coord - x$ry) < 1), "of", nrow(x), "\n")}
r2 <- read.csv(file.path(ROOT, "results_1_to_5/result2/result2_core_w_rois.csv"))
for (ds in c("xenium", "impress")) chk(ds, "Rmol", transform(r2[r2$dataset == ds, ], rx = X_um, ry = Y_um)[, c("sample_id", "rx", "ry")])
ilcref <- do.call(rbind, lapply(unique(rois$sample_id[rois$dataset == "ilc"]), function(s) {g <- new_names(read.csv(gzfile(file.path(G, "ilc", s, "grid_scores.csv.gz"))))
  g$eligible <- as.logical(g$eligible); b <- tryCatch(roiscope_select_from_grid(g, "Rmol"), error = function(e) NULL)
  if (is.null(b)) return(NULL); data.frame(sample_id = s, rx = b$X_Coord, ry = b$Y_Coord)}))
chk("ilc", "Rmol", ilcref)
r5 <- read.csv(file.path(ROOT, "results_1_to_5/result5/current_core_and_s2omics_roi_coordinates.csv"))
chk("impress", "metabolism", transform(r5[r5$method == "metabolism", ], sample_id = sid, rx = X_Coord_um, ry = Y_Coord_um)[, c("sample_id", "rx", "ry")])
message("done")
