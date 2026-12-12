# Data for Supplementary Fig. S1: ROIscope scores of every 1-mm window (100-um step) in BCxenium S2_Top, including
# windows that are not fully inside the tissue mask (the selector only uses fully covered ones).
# Same inputs and core code as github/roi_generation/run_all_objectives.R (cells, cell types, AUCell pathway scores
# recomputed from counts with core/Hs_bp_genesets.rds, coordinate tissue mask); the only change is min_coverage = 0. Run once; writes data/S1_s2top_full_grid.csv.gz.
# Check: with min_coverage = 1, D, Rmol and Bmol must equal the saved grid (github/local_data/roiscope_grid_runs/xenium/S2_Top).
# Imol and Amol_* depend on AUCell, which breaks tied ranks at random (the original run set no seed), so they are compared
# by correlation and by the selected window instead. Result (10 Nov 2026): Imol r = 0.996, selected window 220 um from the
# saved one; Amol_immune r = 0.999, same window. The figure keeps the saved (pipeline) selections.
source("paths.R")
ROOT <- data_root; GH <- file.path(ROOT, "github"); SID <- "S2_Top"
source("core/roiscope_objectives.R"); source("core/roiscope_grid.R"); source("core/roiscope_masks.R")
canon_xen <- function(ct) {   # copied from run_all_objectives.R
  out <- rep("Other", length(ct))
  mapping <- list(Tumor = "Tumor_Cell|Proliferating_Tumor|Proliferative_Tumor|Inflammatory_Tumor",
    `T cells` = "T_Lymphocyte|Effector_T", `B cells` = "B_Lymphocyte", Macrophage = "Macrophage",
    Myeloid = "Myeloid|Dendritic", CAFs = "CAF", Endothelial = "Endothelial", Myoepithelial = "Myoepithelial",
    Epithelial = "Epithelial", Plasma = "Plasma", Stromal = "Stromal|Perivascular")
  for (label in names(mapping)) out[grepl(mapping[[label]], ct)] <- label
  out
}
suppressPackageStartupMessages({library(SeuratObject); library(Matrix)})
obj <- readRDS(file.path(ROOT, "xenium/Xenium_Breast_Cancer_All_Samples_Clean.rds"))
md <- obj@meta.data
md <- md[md$sample_id == SID, , drop = FALSE]
type <- canon_xen(md$cell_type)
keep <- !is.na(type) & type != "Other" & is.finite(md$x_centroid) & is.finite(md$y_centroid)
md <- md[keep, , drop = FALSE]
cells <- data.frame(x_um = md$x_centroid, y_um = md$y_centroid, cell_type = type[keep])
expr <- SeuratObject::LayerData(obj[["RNA"]], layer = paste0("counts.", SID))[, rownames(md), drop = FALSE]
rm(obj); invisible(gc())
pw <- compute_pathway_scores(expr, gene_sets = readRDS("core/Hs_bp_genesets.rds"), ncores = 4)
pw <- pw[rownames(md), , drop = FALSE]
mask <- roiscope_coordinate_mask(cells$x_um, cells$y_um, resolution_um = 20, close_um = 80)

saved <- new_names(read.csv(gzfile(file.path(GH, "local_data/roiscope_grid_runs/xenium", SID, "grid_scores.csv.gz"))))
check <- roiscope_score_grid(cells, pw, NULL, mask, box_um = 1000, step_um = 100, min_units = 30, min_coverage = 1)
for (v in c("D", "Rmol", "Bmol")) {
  d <- max(abs(check[[v]] - saved[[v]]), na.rm = TRUE)
  if (!identical(is.na(check[[v]]), is.na(saved[[v]])) || d > 1e-8) stop("Recomputed grid differs from saved grid in ", v, " (", d, ")")
}
saved$eligible <- as.logical(saved$eligible)
for (v in c("Imol", "Amol_immune")) {
  r <- cor(check[[v]], saved[[v]], use = "complete.obs")
  a <- roiscope_select_from_grid(check, v); b <- roiscope_select_from_grid(saved, v)
  message(sprintf("%s: r = %.4f with the saved grid; selected window %s", v, r,
    if (abs(a$X_Coord - b$X_Coord) < 1e-6 && abs(a$Y_Coord - b$Y_Coord) < 1e-6) "identical" else sprintf("differs (%g,%g vs %g,%g)", a$X_Coord, a$Y_Coord, b$X_Coord, b$Y_Coord)))
}
message("D, Rmol and Bmol reproduce the saved grid exactly")
full <- roiscope_score_grid(cells, pw, NULL, mask, box_um = 1000, step_um = 100, min_units = 30, min_coverage = 0)
full$selector_eligible <- saved$eligible
con <- gzfile(file.path(ROOT, "results_1_to_5/supp_figures/data/S1_s2top_full_grid.csv.gz"), "wt")
write.csv(full[c("X_Coord", "Y_Coord", "tissue_coverage", "D", "eligible", "selector_eligible", "Rmol", "Bmol", "Imol", "Amol_immune")], con, row.names = FALSE)
close(con)
message(sprintf("Scored %d windows (%d fully inside the tissue mask)", sum(full$eligible), sum(saved$eligible)))
