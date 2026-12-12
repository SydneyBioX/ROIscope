# Check that the released ROIscope package reproduces the ROIs used in the
# paper. BCxenium: all 12 sections for D, Rmol and Bmol; S2_Top also for Imol
# and Amol (metabolism), which need pathway scores.
#
# Paper ROIs: local_data/roiscope_grid_runs/xenium/all_best_single_objectives.csv
# (the Rmol ROIs of Fig. 2 are the Rmol rows of this file).

library(ROIscope)
library(SeuratObject)

source("paths.R")
paper <- new_names(read.csv(file.path(data_root, "github/local_data/roiscope_grid_runs/xenium",
                                      "all_best_single_objectives.csv")))
paper$objective[paper$objective == "Amol_metabolism"] <- "Amol"

# 11 cell groups used for selection (Methods, BCxenium)
xenium_groups <- function(type) {
  out <- rep("Other", length(type))
  map <- c(Tumor = "Tumor_Cell|Proliferating_Tumor|Proliferative_Tumor|Inflammatory_Tumor",
           `T cells` = "T_Lymphocyte|Effector_T", `B cells` = "B_Lymphocyte",
           Macrophage = "Macrophage", Myeloid = "Myeloid|Dendritic", CAFs = "CAF",
           Endothelial = "Endothelial", Myoepithelial = "Myoepithelial",
           Epithelial = "Epithelial", Plasma = "Plasma",
           Stromal = "Stromal|Perivascular")
  for (g in names(map)) out[grepl(map[[g]], type)] <- g
  out
}

obj <- readRDS(file.path(data_root, "xenium", "Xenium_Breast_Cancer_All_Samples_Clean.rds"))
meta <- obj@meta.data

check <- list()
for (sid in sort(unique(meta$sample_id))) {
  md <- meta[meta$sample_id == sid, ]
  md$group <- xenium_groups(md$cell_type)
  md <- md[md$group != "Other" & is.finite(md$x_centroid) & is.finite(md$y_centroid), ]
  cells <- data.frame(x = md$x_centroid, y = md$y_centroid, cell_type = md$group)

  objectives <- c("D", "Rmol", "Bmol")
  pw <- NULL
  if (sid == "S2_Top") {
    counts <- LayerData(obj[["RNA"]], layer = paste0("counts.", sid))[, rownames(md)]
    pw <- pathway_scores(counts, cores = 4)[rownames(md), ]
    objectives <- c(objectives, "Imol", "Amol")
  }
  w <- score_windows(cells, pathways = pw)
  for (o in objectives) {
    roi <- select_roi(w, o, pathway = if (o == "Amol") "metabolism")
    ref <- paper[paper$sample_id == sid & paper$objective == o, ]
    check[[length(check) + 1]] <- data.frame(
      section = sid, objective = o, dx_um = roi$x - ref$X_Coord,
      dy_um = roi$y - ref$Y_Coord)
  }
  message(sid, " done")
}
check <- do.call(rbind, check)
check$same <- abs(check$dx_um) < 1e-6 & abs(check$dy_um) < 1e-6
print(check, row.names = FALSE)
cat(sprintf("\n%d of %d ROIs identical to the paper\n", sum(check$same), nrow(check)))
write.csv(check, "00_check_package.csv", row.names = FALSE)
