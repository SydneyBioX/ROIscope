suppressPackageStartupMessages({ library(ggplot2); library(patchwork); library(SeuratObject) })
source("paths.R")
DATA <- data_root
OUT  <- file.path(data_root, "results_1_to_5")
# Typography: every text element in Arial; FONT_SCALE enlarges all text sizes (points and lines unchanged).
FONT <- "Arial"; FONT_SCALE <- 1.6
for (g in c("text", "label")) ggplot2::update_geom_defaults(g, list(family=FONT))
source("s2omics/s2omics_rois.R")   # S2omics ROIs as returned (rotated polygons)
# Rmol ROIs come from the core ROIscope pipeline (result2_rmol_rois.R): the same tissue-masked grids and
# roiscope_select_from_grid() used in Results 1 and 3-5. Coordinates are in the units used below (IMPRESS: raw / 1.253 um).
rmol_table <- new_names(read.csv(file.path(DATA, "results_1_to_5/result2/result2_core_w_rois.csv")))
core_rmol <- function(sample_id) {r <- rmol_table[rmol_table$sample_id == sample_id, ]
  if (nrow(r) != 1) stop("No Rmol ROI for ", sample_id)
  list(best = data.frame(X_Coord = r$X_Coord, Y_Coord = r$Y_Coord))}
# IMPRESS comparator ROIs: S2omics from s2omics_rotated/ (high-resolution re-run, 4 Dec 2026); Random = the Fig. 5 random ROI (seeded uniform draw from
# the eligible core grid, result5/result5_build_inputs.R), converted from um to the raw IMPRESS units used here (um / 1.253).
# BCxenium comparator ROIs: S2omics from the Xenium ROI table; Random = eligible-grid draw (result2/result2_bcxenium_random_rois.R).
xenium_roi_table <- function() {
  r <- new_names(read.csv(file.path(DATA, "xenium", "xenium_all_rois.csv")))
  r <- r[r$method != "Random", c("sample_id", "method", "X_Coord", "Y_Coord", "box_um")]
  rr <- read.csv(file.path(DATA, "results_1_to_5", "result2", "result2_bcxenium_random_rois.csv"))
  rbind(r, rr[c("sample_id", "method", "X_Coord", "Y_Coord", "box_um")])}
impress_roi_table <- function() {
  r <- new_names(read.csv(file.path(DATA, "impress", "impress_lasso_analysis", "impress_all_rois.csv")))
  r <- r[!r$method %in% c("Random", "S2omics"), c("sample_id", "method", "X_Coord", "Y_Coord", "box_um")]
  s2 <- S2_ROTATED[S2_ROTATED$dataset == "impress", ]   # S2omics: high-resolution re-run (s2omics_rotated/), raw IMPRESS units
  r <- rbind(r, data.frame(sample_id = s2$sample_id, method = "S2omics", X_Coord = s2$cx_um / 1.253,
    Y_Coord = s2$cy_um / 1.253, box_um = s2$side_um))
  f5 <- new_names(read.csv(file.path(DATA, "results_1_to_5", "result5", "current_core_and_s2omics_roi_coordinates.csv")))
  f5 <- f5[f5$method == "Random", ]
  rbind(r, data.frame(sample_id = f5$sid, method = "Random", X_Coord = f5$X_Coord_um / 1.253,
    Y_Coord = f5$Y_Coord_um / 1.253, box_um = f5$box_um))}

theme_set(theme_bw() +
  theme(panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(),
        panel.background = element_rect(colour = "black", linewidth = 1),
        axis.text.x = element_text(color = "black", angle = 45, hjust = 1),
        axis.text.y = element_text(color = "black")))

xen_broad_labels <- function(g) {
  g <- sub("^[0-9]+_", "", g)
  out <- rep("Other", length(g))
  available <- function(pattern) out == "Other" & grepl(pattern, g)
  out[grepl("Myoepi", g)] <- "Myoepithelial"
  out[available("Tumor|Necrotic")] <- "Tumor"
  out[available("Epithelial|Alveolar")] <- "Normal Epithelial"
  out[available("CAF|Stromal")] <- "CAF/Stromal"
  out[available("Perivascular")] <- "Perivascular"
  out[available("Endothelial")] <- "Endothelial"
  out[available("Macrophage|Myeloid|Dendritic")] <- "Myeloid"
  out[available("Lymphocyte|Lymphoid")] <- "Lymphocyte"
  out[available("Plasma")] <- "Plasma"
  out
}

summarize_one_roi <- function(metadata, cell_type, pathways, roi_row,
                              half_width, region = "S2omics", dataset = NULL, scale = 1) {
  # S2omics: the rotated ROI polygon (dataset "xenium" or "impress"; scale converts coordinates to um)
  inside <- if (!is.null(dataset)) in_s2_roi(metadata$x_centroid * scale, metadata$y_centroid * scale, dataset, roi_row$sample_id) else
    abs(metadata$x_centroid - roi_row$X_Coord) <= half_width & abs(metadata$y_centroid - roi_row$Y_Coord) <= half_width
  if (!any(inside)) return(NULL)
  tab <- prop.table(table(cell_type[inside]))
  composition <- data.frame(region=region, cell_type=names(tab),
    prop=as.numeric(tab), n=sum(inside))
  pathway_summary <- NULL
  if (!is.null(pathways)) {
    pathway_ids <- pathways[[1]]
    pathway_matrix <- as.matrix(pathways[, -1, drop=FALSE])
    matched <- match(pathway_ids, rownames(metadata))
    keep <- !is.na(matched)
    pathway_matrix <- pathway_matrix[keep, , drop=FALSE]
    metadata_rows <- matched[keep]
    pathway_inside <- inside[metadata_rows]
    if (any(pathway_inside)) {
      means <- colMeans(pathway_matrix[pathway_inside, , drop=FALSE],
        na.rm=TRUE)
      pathway_summary <- data.frame(region=region,
        pathway=names(means), score=as.numeric(means))
    }
  }
  list(composition=composition, pathways=pathway_summary)
}

# Fig. 2b-f: whole section vs Rmol composition and agreement
comp_cache_file <- file.path(DATA, "results_1_to_5/result2/compare_wsi_vs_w_xenium_impress_cache.rds")
cache <- if (file.exists(comp_cache_file)) lapply(readRDS(comp_cache_file), new_names) else
  list(comp_x = data.frame(region = character()), comp_i = data.frame(region = character()))
if (!all(c("whole_section", "Rmol", "Random") %in% unique(cache$comp_x$region)) ||
    !all(c("whole_section", "Rmol", "Random") %in% unique(cache$comp_i$region))) {
  xen_broad <- function(g) {
    g <- sub("^[0-9]+_", "", g)
    out <- rep("Other", length(g)); available <- function(pattern) out == "Other" & grepl(pattern, g)
    out[grepl("Myoepi", g)] <- "Myoepithelial"
    out[available("Tumor|Necrotic")] <- "Tumor"
    out[available("Epithelial|Alveolar")] <- "Normal Epithelial"
    out[available("CAF|Stromal")] <- "CAF/Stromal"
    out[available("Perivascular")] <- "Perivascular"
    out[available("Endothelial")] <- "Endothelial"
    out[available("Macrophage|Myeloid|Dendritic")] <- "Myeloid"
    out[available("Lymphocyte|Lymphoid")] <- "Lymphocyte"
    out[available("Plasma")] <- "Plasma"
    out
  }
  summarize_sample <- function(metadata, cell_type, pathways, roi_rows, half_width) {
    regions <- c("Rmol", "Random")
    masks <- lapply(regions, function(region) {
      roi <- roi_rows[roi_rows$method == region, ]
      if (nrow(roi) != 1) return(rep(FALSE, nrow(metadata)))
      abs(metadata$x_centroid - roi$X_Coord) <= half_width &
        abs(metadata$y_centroid - roi$Y_Coord) <= half_width
    })
    names(masks) <- regions
    if (any(vapply(masks, sum, numeric(1)) == 0)) return(NULL)
    composition <- lapply(c("whole_section", regions), function(region) {
      inside <- if (region == "whole_section") rep(TRUE, nrow(metadata)) else masks[[region]]
      tab <- prop.table(table(cell_type[inside]))
      data.frame(region=region, cell_type=names(tab), prop=as.numeric(tab), n=sum(inside))
    })
    pathway_summary <- NULL
    if (!is.null(pathways)) {
      pathway_ids <- pathways[[1]]
      pathway_matrix <- as.matrix(pathways[, -1, drop=FALSE])
      matched <- match(pathway_ids, rownames(metadata))
      keep <- !is.na(matched)
      pathway_matrix <- pathway_matrix[keep, , drop=FALSE]
      metadata_rows <- matched[keep]
      pathway_summary <- lapply(c("whole_section", regions), function(region) {
        inside <- if (region == "whole_section") rep(TRUE, nrow(pathway_matrix)) else masks[[region]][metadata_rows]
        if (!any(inside)) return(NULL)
        means <- colMeans(pathway_matrix[inside, , drop=FALSE], na.rm=TRUE)
        data.frame(region=region, pathway=names(means), score=as.numeric(means))
      })
      if (any(vapply(pathway_summary, is.null, logical(1)))) pathway_summary <- NULL
    }
    list(composition=do.call(rbind, composition),
         pathways=if (is.null(pathway_summary)) NULL else do.call(rbind, pathway_summary))
  }

  xen_object <- readRDS(file.path(DATA, "xenium", "Xenium_Breast_Cancer_All_Samples_Clean.rds"))
  xen_metadata <- xen_object@meta.data
  rm(xen_object); gc(verbose=FALSE)
  xen_rois <- xenium_roi_table()
  comp_x_list <- list(); pw_x_list <- list(); xen_rmol_rows <- list()
  for (sample_id in sort(unique(xen_rois$sample_id))) {
    metadata <- xen_metadata[xen_metadata$orig.ident == sample_id, , drop=FALSE]
    pathway_file <- file.path(DATA, "xenium", "pathway_scores", paste0(sample_id, ".csv"))
    pathways <- read.csv(pathway_file, check.names=FALSE)
    names(pathways)[1] <- "cell_id"
    broad <- xen_broad(metadata$cell_type)
    rmol_fit <- core_rmol(sample_id)
    rmol_row <- data.frame(sample_id=sample_id,method="Rmol",X_Coord=rmol_fit$best$X_Coord,
                        Y_Coord=rmol_fit$best$Y_Coord,box_um=1000)
    xen_rmol_rows[[sample_id]] <- rmol_row
    roi_rows <- rbind(rmol_row,xen_rois[xen_rois$sample_id==sample_id & xen_rois$method=="Random",])
    summary <- summarize_sample(metadata, broad, pathways, roi_rows, 500)
    if (is.null(summary)) next
    summary$composition$sample_id <- sample_id
    comp_x_list[[sample_id]] <- summary$composition
    if (!is.null(summary$pathways)) {
      summary$pathways$sample_id <- sample_id
      pw_x_list[[sample_id]] <- summary$pathways
    }
  }
  rm(xen_metadata); gc(verbose=FALSE)

  imp_rois <- impress_roi_table()
  imp_object_dir <- file.path(DATA, "impress", "impress_analysis", "impress_data", "impress_raw", "seurat_objects")
  imp_pathway_dir <- file.path(DATA, "impress", "impress_analysis", "impress_data", "impress_raw", "pathway_scores")
  rds_files <- list.files(imp_object_dir, pattern="_Seurat\\.rds$", full.names=TRUE)
  rds_files <- rds_files[!grepl("HER2_086", basename(rds_files), fixed=TRUE)]
  comp_i_list <- list(); pw_i_list <- list(); imp_rmol_rows <- list()
  for (file in rds_files) {
    sample_id <- sub("^.*(HER2_[0-9]+)_Seurat\\.rds$", "\\1", basename(file))
    object <- readRDS(file); metadata <- object@meta.data; rm(object); gc(verbose=FALSE)
    pathway_file <- file.path(imp_pathway_dir, paste0(sample_id, ".csv"))
    pathways <- if (file.exists(pathway_file)) read.csv(pathway_file, check.names=FALSE) else NULL
    if (!is.null(pathways)) names(pathways)[1] <- "cell_id"
    assigned <- metadata$cell_type != "unassigned"
    rmol_fit <- core_rmol(sample_id)
    rmol_row <- data.frame(sample_id=sample_id,method="Rmol",X_Coord=rmol_fit$best$X_Coord,
                        Y_Coord=rmol_fit$best$Y_Coord,box_um=1000)
    imp_rmol_rows[[sample_id]] <- rmol_row
    roi_rows <- rbind(rmol_row,imp_rois[imp_rois$sample_id==sample_id & imp_rois$method=="Random",])
    summary <- summarize_sample(metadata, metadata$cell_type, pathways, roi_rows, 500 / 1.253)
    if (is.null(summary)) next
    summary$composition$sample_id <- sample_id
    comp_i_list[[sample_id]] <- summary$composition
    if (!is.null(summary$pathways)) {
      summary$pathways$sample_id <- sample_id
      pw_i_list[[sample_id]] <- summary$pathways
    }
  }
  cache <- list(
    comp_x=do.call(rbind, comp_x_list), pw_x=do.call(rbind, pw_x_list),
    comp_i=do.call(rbind, comp_i_list), pw_i=do.call(rbind, pw_i_list)
  )
  rownames(cache$comp_x) <- rownames(cache$pw_x) <- NULL
  rownames(cache$comp_i) <- rownames(cache$pw_i) <- NULL
  saveRDS(cache, file.path(DATA, "results_1_to_5/result2/compare_wsi_vs_w_xenium_impress_cache.rds"))
  rmol_rois <- rbind(transform(do.call(rbind,xen_rmol_rows),modality="Xenium"),
                  transform(do.call(rbind,imp_rmol_rows),modality="IMPRESS"))
}

s2_cache_file <- file.path(DATA,
  "results_1_to_5/result2/compare_wsi_vs_w_s2omics_xenium_impress_cache.rds")
if (file.exists(s2_cache_file)) {
  s2_cache <- lapply(readRDS(s2_cache_file), new_names)
} else {
  xen_object <- readRDS(file.path(DATA, "xenium",
    "Xenium_Breast_Cancer_All_Samples_Clean.rds"))
  xen_metadata <- xen_object@meta.data
  rm(xen_object); gc(verbose=FALSE)
  xen_rois <- xenium_roi_table()
  xen_s2 <- xen_rois[xen_rois$method == "S2omics", , drop=FALSE]
  comp_x_s2 <- list(); pw_x_s2 <- list()
  for (sample_id in sort(unique(xen_s2$sample_id))) {
    metadata <- xen_metadata[xen_metadata$orig.ident == sample_id,
      , drop=FALSE]
    roi_row <- xen_s2[xen_s2$sample_id == sample_id, , drop=FALSE]
    pathway_file <- file.path(DATA, "xenium", "pathway_scores",
      paste0(sample_id, ".csv"))
    pathways <- read.csv(pathway_file, check.names=FALSE)
    names(pathways)[1] <- "cell_id"
    z <- summarize_one_roi(metadata, xen_broad_labels(metadata$cell_type),
      pathways, roi_row, half_width=500, dataset="xenium")
    if (is.null(z)) next
    z$composition$sample_id <- sample_id
    comp_x_s2[[sample_id]] <- z$composition
    if (!is.null(z$pathways)) {
      z$pathways$sample_id <- sample_id
      pw_x_s2[[sample_id]] <- z$pathways
    }
  }
  rm(xen_metadata); gc(verbose=FALSE)

  imp_rois <- impress_roi_table()
  imp_s2 <- imp_rois[imp_rois$method == "S2omics", , drop=FALSE]
  imp_object_dir <- file.path(DATA, "impress", "impress_analysis",
    "impress_data", "impress_raw", "seurat_objects")
  imp_pathway_dir <- file.path(DATA, "impress", "impress_analysis",
    "impress_data", "impress_raw", "pathway_scores")
  rds_files <- list.files(imp_object_dir, pattern="_Seurat\\.rds$",
    full.names=TRUE)
  rds_files <- rds_files[!grepl("HER2_086", basename(rds_files),
    fixed=TRUE)]
  comp_i_s2 <- list(); pw_i_s2 <- list()
  for (file in rds_files) {
    sample_id <- sub("^.*(HER2_[0-9]+)_Seurat\\.rds$", "\\1",
      basename(file))
    roi_row <- imp_s2[imp_s2$sample_id == sample_id, , drop=FALSE]
    if (nrow(roi_row) != 1) next
    object <- readRDS(file)
    metadata <- object@meta.data
    rm(object); gc(verbose=FALSE)
    pathway_file <- file.path(imp_pathway_dir, paste0(sample_id, ".csv"))
    pathways <- if (file.exists(pathway_file))
      read.csv(pathway_file, check.names=FALSE) else NULL
    if (!is.null(pathways)) names(pathways)[1] <- "cell_id"
    z <- summarize_one_roi(metadata, metadata$cell_type, pathways,
      roi_row, half_width=500 / 1.253, dataset="impress", scale=1.253)
    if (is.null(z)) next
    z$composition$sample_id <- sample_id
    comp_i_s2[[sample_id]] <- z$composition
    if (!is.null(z$pathways)) {
      z$pathways$sample_id <- sample_id
      pw_i_s2[[sample_id]] <- z$pathways
    }
  }
  s2_cache <- list(
    comp_x=do.call(rbind, comp_x_s2),
    pw_x=do.call(rbind, pw_x_s2),
    comp_i=do.call(rbind, comp_i_s2),
    pw_i=do.call(rbind, pw_i_s2))
  lapply(s2_cache, function(x) rownames(x) <- NULL)
  saveRDS(s2_cache, s2_cache_file)
}
cache$comp_x <- rbind(cache$comp_x, s2_cache$comp_x)
cache$pw_x <- rbind(cache$pw_x, s2_cache$pw_x)
cache$comp_i <- rbind(cache$comp_i, s2_cache$comp_i)
cache$pw_i <- rbind(cache$pw_i, s2_cache$pw_i)
comp_x <- cache$comp_x; pw_x <- cache$pw_x; comp_i <- cache$comp_i; pw_i <- cache$pw_i
# Display labels for IMPRESS cell types (typo and capitalisation in the source labels; relabelling only)
comp_i$cell_type[comp_i$cell_type == "Firoblast"] <- "Fibroblast"; comp_i$cell_type[comp_i$cell_type == "unassigned"] <- "Unassigned"
# ILC (Visium spots, 42 sections): composition, pathway and gene inputs from result2/result2_ilc_inputs.R.
ilc <- lapply(readRDS(file.path(OUT, "result2", "result2_ilc_cache.rds")), new_names)
comp_l <- ilc$comp; pw_l <- ilc$pw
EXAMPLE <- c(x = "S1_Top", i = "HER2_105")   # example sections shown in A and in E-F / H-I

comparison_regions <- c("Rmol", "S2omics", "Random")

gene_preservation <- NULL
gene_profiles <- NULL
gene_cache_file <- file.path(DATA,
  "results_1_to_5/result2/result2v1_gene_expression_preservation_cache.rds")
if (file.exists(gene_cache_file)) {
  gene_cache <- lapply(readRDS(gene_cache_file), new_names)
} else {
  normalize_pseudobulk <- function(counts) {
    total <- sum(counts)
    if (!is.finite(total) || total <= 0) return(rep(NA_real_, length(counts)))
    log2(counts / total * 1e6 + 1)
  }
  profile_one_sample <- function(counts, metadata, roi_rows, half_width,
                                 dataset, sample_id) {
    section_counts <- Matrix::rowSums(counts)
    section_expr <- normalize_pseudobulk(section_counts)
    genes <- rownames(counts)
    metrics <- list(); profiles <- list()
    for (method in comparison_regions) {
      roi_row <- roi_rows[roi_rows$method == method, , drop=FALSE]
      if (nrow(roi_row) != 1) next
      inside <- if (method == "S2omics") {
        key <- if (dataset == "Data_IMPRESS") "impress" else "xenium"; sc <- if (key == "impress") 1.253 else 1
        in_s2_roi(metadata$x_centroid * sc, metadata$y_centroid * sc, key, sample_id)
      } else abs(metadata$x_centroid - roi_row$X_Coord) <= half_width &
        abs(metadata$y_centroid - roi_row$Y_Coord) <= half_width
      if (!any(inside)) next
      roi_counts <- Matrix::rowSums(counts[, inside, drop=FALSE])
      roi_expr <- normalize_pseudobulk(roi_counts)
      keep <- is.finite(section_expr) & is.finite(roi_expr) &
        (section_counts + roi_counts > 0)
      rho <- suppressWarnings(cor(section_expr[keep], roi_expr[keep],
        method="spearman"))
      metrics[[method]] <- data.frame(dataset=dataset,
        sample_id=sample_id, method=method, rho=rho,
        n_genes=sum(keep), n_units=sum(inside))
      profiles[[method]] <- data.frame(dataset=dataset,
        sample_id=sample_id, method=method, gene=genes[keep],
        section_expr=section_expr[keep], roi_expr=roi_expr[keep])
    }
    list(metrics=do.call(rbind, metrics), profiles=do.call(rbind, profiles))
  }

  xen_rois <- xenium_roi_table()
  imp_rois <- impress_roi_table()
  metrics_all <- list(); profiles_all <- list(); cache_index <- 0L

  xen_object <- readRDS(file.path(DATA, "xenium",
    "Xenium_Breast_Cancer_All_Samples_Clean.rds"))
  xen_metadata <- xen_object@meta.data
  for (sample_id in sort(unique(xen_metadata$orig.ident))) {
    counts <- LayerData(xen_object[["RNA"]],
      layer=paste0("counts.", sample_id))
    metadata <- xen_metadata[match(colnames(counts), rownames(xen_metadata)),
      , drop=FALSE]
    broad <- xen_broad_labels(metadata$cell_type)
    rmol_fit <- core_rmol(sample_id)
    rmol_row <- data.frame(sample_id=sample_id, method="Rmol",
      X_Coord=rmol_fit$best$X_Coord, Y_Coord=rmol_fit$best$Y_Coord,
      box_um=1000)
    roi_rows <- rbind(
      rmol_row,
      xen_rois[xen_rois$sample_id == sample_id &
        xen_rois$method %in% c("S2omics", "Random"), ])
    z <- profile_one_sample(counts, metadata, roi_rows, 500,
      "Data_BCxenium", sample_id)
    cache_index <- cache_index + 1L
    metrics_all[[cache_index]] <- z$metrics
    profiles_all[[cache_index]] <- z$profiles
  }
  rm(xen_object, xen_metadata); gc(verbose=FALSE)

  imp_object_dir <- file.path(DATA, "impress", "impress_analysis",
    "impress_data", "impress_raw", "seurat_objects")
  rds_files <- list.files(imp_object_dir, pattern="_Seurat\\.rds$",
    full.names=TRUE)
  rds_files <- rds_files[!grepl("HER2_086", basename(rds_files),
    fixed=TRUE)]
  for (file in rds_files) {
    sample_id <- sub("^.*(HER2_[0-9]+)_Seurat\\.rds$", "\\1",
      basename(file))
    object <- readRDS(file)
    counts <- LayerData(object[["RNA"]], layer="counts")
    # IMPRESS objects store a non-gene "cell-id" row (cell index numbers); drop it before summing.
    counts <- counts[rownames(counts) != "cell-id", , drop=FALSE]
    metadata <- object@meta.data[match(colnames(counts), rownames(object@meta.data)),
      , drop=FALSE]
    assigned <- metadata$cell_type != "unassigned"
    rmol_fit <- core_rmol(sample_id)
    rmol_row <- data.frame(sample_id=sample_id, method="Rmol",
      X_Coord=rmol_fit$best$X_Coord, Y_Coord=rmol_fit$best$Y_Coord,
      box_um=1000)
    roi_rows <- rbind(
      rmol_row,
      imp_rois[imp_rois$sample_id == sample_id &
        imp_rois$method %in% c("S2omics", "Random"), ])
    z <- profile_one_sample(counts, metadata, roi_rows, 500 / 1.253,
      "Data_IMPRESS", sample_id)
    cache_index <- cache_index + 1L
    metrics_all[[cache_index]] <- z$metrics
    profiles_all[[cache_index]] <- z$profiles
    rm(object, counts, metadata); gc(verbose=FALSE)
  }
  gene_cache <- list(metrics=do.call(rbind, metrics_all),
    profiles=do.call(rbind, profiles_all))
  saveRDS(gene_cache, gene_cache_file)
}
gene_preservation <- rbind(gene_cache$metrics, ilc$gene_metrics)
gene_profiles <- rbind(gene_cache$profiles, ilc$gene_profiles)
GENE_DATASETS <- c("Data_BCxenium", "Data_ILC", "Data_IMPRESS")
dataset_names <- c(Data_BCxenium="BCxenium", Data_ILC="Data_ILC", Data_IMPRESS="IMPRESS")

cth  <- theme_classic(base_size=22*FONT_SCALE) + theme(
  plot.title    = element_text(face="bold", size=25*FONT_SCALE, margin=margin(b=4)),
  plot.tag      = element_text(face="bold", size=51*FONT_SCALE, margin=margin(l=9,r=7)),
  plot.tag.position = "topleft",
  plot.subtitle = element_text(size=19*FONT_SCALE, colour="grey25", margin=margin(b=5)),
  axis.title=element_text(size=28*FONT_SCALE, colour="black"),
  axis.text=element_text(size=24*FONT_SCALE, colour="black"),
  axis.line=element_line(linewidth=.55), axis.ticks=element_line(linewidth=.55),
  legend.title=element_text(size=18*FONT_SCALE, face="bold"), legend.text=element_text(size=16*FONT_SCALE),
  legend.key.size=unit(6*FONT_SCALE,"mm"), legend.margin=margin(1,6,1,6), legend.spacing.x=unit(4,"pt"),
  legend.background=element_blank(), legend.key=element_blank(),
  panel.grid=element_blank(), plot.margin=margin(5,5,5,5),
  strip.text=element_text(face="bold", size=25*FONT_SCALE, margin=margin(6,2,6,2)),
  strip.background=element_blank())

# Method colours: ColorBrewer Dark2 (colour-blind-aware). The ROI outlines on the example map use the same colours.
region_col <- c(whole_section="#666666", Rmol="#1B9E77", S2omics="#7570B3", Random="#D95F02")
roi_box_col <- region_col
region_labels <- c(whole_section="Whole section", Rmol="Rmol",
  S2omics="S2omics", Random="Random")

stacked_bar <- function(comp, title, palette, sample = NULL) {
  d <- comp[comp$region %in% c("whole_section", "Rmol"), ]
  if (!is.null(sample)) d <- d[d$sample_id == sample, ]
  display_labels <- region_labels
  if ("S2omics" %in% d$region) {
    display_labels["S2omics"] <- sprintf("S2omics\n(n = %d)",
      length(unique(d$sample_id[d$region == "S2omics"])))
  }
  d$count <- d$prop * d$n
  region_n <- aggregate(n ~ region + sample_id, d, function(x) x[1])
  region_n <- aggregate(n ~ region, region_n, sum)
  a <- aggregate(count ~ region + cell_type, d, sum)
  a <- merge(a, region_n, by="region")
  a$prop <- a$count / a$n
  a$region <- factor(a$region, levels=c("whole_section", "Rmol"))
  a$cell_type <- factor(a$cell_type, levels=names(palette))
  ggplot(a, aes(x=region, y=prop*100, fill=cell_type)) +
    geom_col(width=0.6, colour="white", linewidth=0.3) +
    scale_fill_manual(values=palette, name=NULL) +
    scale_x_discrete(labels=display_labels) +
    scale_y_continuous(expand=expansion(mult=c(0,0.01))) +
    coord_cartesian(ylim=c(0,100)) +
    labs(x=NULL, y="% of cells") + cth
}

CURATED <- c("#6B8ECA", "#D08A3D", "#4C9A8A", "#D3B84B", "#D47FA6",
  "#789A49", "#8A6FA8", "#A94F5C", "#8A7662", "#777777")
xen_ct_levels <- sort(unique(comp_x$cell_type))
XCOL <- setNames(CURATED[seq_along(xen_ct_levels)], xen_ct_levels)
# Match Result 3 where the same cell type appears (cancer epithelium red, PVL taupe, plasmablasts purple); Other in grey.
XCOL[c("Tumor", "Perivascular", "Plasma", "Other")] <- c("#A94F5C", "#8A7662", "#8A6FA8", "#777777")
imp_ct_levels <- sort(unique(comp_i$cell_type))
# IMPRESS has a different cell-type ontology from BCxenium. Use a separate,
# muted colour-blind-aware qualitative palette suitable for print, so equal
# colours do not imply cross-platform identity.
IMPRESS_CURATED <- c("#332288", "#88CCEE", "#44AA99", "#117733",
  "#999933", "#DDCC77", "#CC6677", "#882255", "#AA4499", "#667780")
stopifnot(length(imp_ct_levels) <= length(IMPRESS_CURATED))
ICOL <- setNames(IMPRESS_CURATED[seq_along(imp_ct_levels)], imp_ct_levels)

# A: whole section vs Rmol ROI for the example sections; the legend below each bar plot is the cell-type key for the
# whole figure (BCxenium: A, E, F; IMPRESS: A, H, I).
# Compact key: three columns, small keys and tight spacing.
bar_legend <- theme(legend.position="bottom", legend.key.size=unit(3.6*FONT_SCALE,"mm"),
  legend.key.spacing.x=unit(3, "pt"), legend.key.spacing.y=unit(0, "pt"),
  legend.text=element_text(size=12.5*FONT_SCALE, family=FONT, margin=margin(l=3, r=12)), legend.margin=margin(0, 6, 0, 0))
p_bar_i <- stacked_bar(comp_i, NULL, ICOL, sample = EXAMPLE[["i"]]) + guides(fill = guide_legend(ncol = 3)) +
  labs(tag=NULL, title="IMPRESS | HER2_105") + bar_legend





composition_concordance <- function(p, q) {
  midpoint <- (p + q) / 2
  kl <- function(a, b) {
    keep <- a > 0
    sum(a[keep] * log(a[keep] / b[keep]))
  }
  1 - (0.5 * kl(p, midpoint) + 0.5 * kl(q, midpoint)) / log(2)
}

cell_sample_agreement <- function(comp) {
  section <- comp[comp$region == "whole_section",
    c("sample_id", "cell_type", "prop")]
  names(section)[3] <- "section_prop"
  roi <- comp[comp$region %in% comparison_regions,
    c("sample_id", "region", "cell_type", "prop")]
  names(roi)[4] <- "roi_prop"
  paired <- do.call(rbind, lapply(split(roi,
    interaction(roi$region, roi$sample_id, drop=TRUE)), function(z) {
      reference <- section[section$sample_id == z$sample_id[1], ]
      joined <- merge(reference, z[, c("cell_type", "roi_prop")],
        by="cell_type", all=TRUE)
      joined$section_prop[is.na(joined$section_prop)] <- 0
      joined$roi_prop[is.na(joined$roi_prop)] <- 0
      data.frame(sample_id=z$sample_id[1], region=z$region[1],
        agreement=composition_concordance(joined$section_prop,
          joined$roi_prop))
    }))
  rownames(paired) <- NULL
  paired
}

# Paired two-sided Wilcoxon signed-rank tests of Rmol against S2omics and Random. BCxenium has three serial
# sections per patient, so its sections are averaged within patient first (n = 4; smallest attainable p = 0.125);
# IMPRESS sections are separate patients. q, Benjamini-Hochberg within each panel and dataset.
# Every test is written to reproducibility_audit/result2_stats.csv.
analysis_unit <- function(sample_id) ifelse(grepl("^S[0-9]+_", sample_id), sub("_.*$", "", sample_id), sample_id)
result2_stats <- list()
paired_tests <- function(unit, method, value, panel, dataset, unit_type) {
  d <- aggregate(value ~ unit + method, data.frame(unit, method=as.character(method), value), mean)
  rmol <- d[d$method == "Rmol", c("unit", "value")]
  out <- do.call(rbind, lapply(intersect(c("S2omics", "Random"), d$method), function(comparator) {
    z <- merge(rmol, d[d$method == comparator, c("unit", "value")], by="unit", suffixes=c("_rmol", "_comparator"))
    difference <- z$value_rmol - z$value_comparator
    data.frame(panel=panel, dataset=dataset, comparator=comparator, n=nrow(z),
      unit=unit_type,
      mean_rmol=mean(z$value_rmol), mean_comparator=mean(z$value_comparator),
      median_difference=median(difference), n_rmol_higher=sum(difference > 0),
      p_value=suppressWarnings(wilcox.test(z$value_rmol, z$value_comparator, paired=TRUE)$p.value))
  }))
  out$adjusted_p <- p.adjust(out$p_value, method="BH")
  result2_stats[[paste(panel, dataset)]] <<- out
  out
}
p_label <- function(p) if (p < 0.001) "adj. p < 0.001" else paste0("adj. p = ", format.pval(p, digits=2))
test_label <- function(t) vapply(t$adjusted_p, p_label, "")
star_label <- function(p) ifelse(p < 0.001, "***", ifelse(p < 0.01, "**", ifelse(p < 0.05, "*", "ns")))   # bracket labels in B-D
# Brackets from Rmol (x = 1) to each comparator, stacked above the data. tests needs y_top and y_span columns.
test_brackets <- function(tests) {
  tests$x_end <- match(tests$comparator, comparison_regions)
  tests$y <- tests$y_top + tests$y_span * ifelse(tests$comparator == "S2omics", .10, .38)
  tests$tick <- tests$y - tests$y_span * .035
  tests$label <- star_label(tests$adjusted_p)
  tests$vjust <- ifelse(tests$label == "ns", -.35, .25)   # stars sit on the bracket; "ns" above it
  list(geom_segment(data=tests, aes(x=1, xend=x_end, y=y, yend=y), inherit.aes=FALSE, linewidth=.5),
    geom_segment(data=tests, aes(x=1, xend=1, y=tick, yend=y), inherit.aes=FALSE, linewidth=.5),
    geom_segment(data=tests, aes(x=x_end, xend=x_end, y=tick, yend=y), inherit.aes=FALSE, linewidth=.5),
    geom_text(data=tests, aes(x=(1 + x_end) / 2, y=y, label=label, vjust=vjust), inherit.aes=FALSE,
      size=ifelse(tests$label == "ns", 4.6, 8.5)*FONT_SCALE, colour="black"))
}
# Agreement measures are bounded by 1; hide axis breaks above it that only make room for the brackets.
bounded_breaks <- function(limits) {b <- scales::breaks_pretty()(limits); b[b <= 1 + 1e-9]}

sample_agreement_plot <- function(data, dataset_label, title, y_label,
                                  tag=NULL, panel=NULL) {
  data$region <- factor(data$region, levels=comparison_regions)
  medians <- aggregate(agreement ~ region, data, median, na.rm=TRUE)
  medians$region <- factor(medians$region, levels=comparison_regions)
  medians$label <- sprintf("%.2f", medians$agreement)
  brackets <- NULL
  if (!is.null(panel) && length(comparison_regions) > 1) {
    tests <- paired_tests(analysis_unit(data$sample_id), data$region, data$agreement, panel, dataset_label,
      if (dataset_label == "BCxenium") "patient" else "section")
    tests$y_top <- max(data$agreement, na.rm=TRUE)
    tests$y_span <- diff(range(data$agreement, na.rm=TRUE))
    brackets <- test_brackets(tests)
  }
  ggplot(data, aes(region, agreement, colour=region)) +
    geom_boxplot(width=.52, outlier.shape=NA, fill="white",
      colour="grey25", linewidth=.65) +
    geom_point(position=position_jitter(width=.08, height=0, seed=27),
      size=3.0, alpha=.62) +
    geom_text(data=medians, aes(region, -Inf, label=label),
      inherit.aes=FALSE, vjust=-.45, size=5.8*FONT_SCALE, colour="black") +
    brackets +
    scale_colour_manual(values=region_col[comparison_regions], guide="none") +
    scale_x_discrete(labels=region_labels[comparison_regions]) +
    scale_y_continuous(breaks=bounded_breaks, expand=expansion(mult=c(0, .16))) +
    labs(tag=tag, title=title,
      x=NULL, y=y_label) + cth +
    theme(axis.text.x=element_text(angle=28, hjust=1))
}

p_sc_x <- sample_agreement_plot(cell_sample_agreement(comp_x),
  "BCxenium", "BCxenium", "Jensen-Shannon\nsimilarity", panel="D")
p_sc_l <- sample_agreement_plot(cell_sample_agreement(comp_l),
  "ILC", "ILC", "Jensen-Shannon\nsimilarity", panel="D")
p_sc_i <- sample_agreement_plot(cell_sample_agreement(comp_i),
  "IMPRESS", "IMPRESS", "Jensen-Shannon\nsimilarity", panel="D")

pathway_levels <- sort(unique(c(as.character(pw_x$pathway),
  as.character(pw_l$pathway), as.character(pw_i$pathway))))
pathway_labels <- setNames(gsub("_", " ", pathway_levels), pathway_levels)
pathway_labels["cci_potential"] <- "CCI potential"

pathway_sample_agreement <- function(pw) {
  section <- pw[pw$region == "whole_section",
    c("sample_id", "pathway", "score")]
  names(section)[3] <- "section_score"
  roi <- pw[pw$region %in% comparison_regions,
    c("sample_id", "region", "pathway", "score")]
  names(roi)[4] <- "roi_score"
  paired <- merge(section, roi, by=c("sample_id", "pathway"))
  result <- do.call(rbind, lapply(split(paired,
    interaction(paired$region, paired$sample_id, drop=TRUE)), function(z) {
      keep <- is.finite(z$section_score) & is.finite(z$roi_score)
      r <- if (sum(keep) < 3 || sd(z$section_score[keep]) == 0 ||
          sd(z$roi_score[keep]) == 0) NA_real_ else
        cor(z$section_score[keep], z$roi_score[keep], method="pearson")
      data.frame(sample_id=z$sample_id[1], region=z$region[1], agreement=r)
    }))
  result[is.finite(result$agreement), ]
}

p_pw_x <- sample_agreement_plot(pathway_sample_agreement(pw_x),
  "BCxenium", "BCxenium", "Pearson r", panel="E")
p_pw_l <- sample_agreement_plot(pathway_sample_agreement(pw_l),
  "ILC", "ILC", "Pearson r", panel="E")
p_pw_i <- sample_agreement_plot(pathway_sample_agreement(pw_i),
  "IMPRESS", "IMPRESS", "Pearson r", panel="E")

gene_method_labels <- c(Rmol="Rmol", S2omics="S2omics",
  Random="Random")
gene_method_colours <- region_col[c("Rmol", "S2omics", "Random")]
gene_preservation$method <- factor(gene_preservation$method,
  levels=c("Rmol", "S2omics", "Random"))
gene_preservation$dataset <- factor(gene_preservation$dataset, levels=GENE_DATASETS)
gene_level_results <- list()
gene_level_index <- 0L
for (dataset_name in unique(gene_profiles$dataset)) {
  method_samples <- lapply(c("Rmol", "S2omics", "Random"),
    function(method_name) unique(gene_profiles$sample_id[
      gene_profiles$dataset == dataset_name &
        gene_profiles$method == method_name]))
  common_samples <- Reduce(intersect, method_samples)
  dataset_profiles <- gene_profiles[
    gene_profiles$dataset == dataset_name &
      gene_profiles$sample_id %in% common_samples, ]
  centered_profiles <- do.call(rbind, lapply(split(dataset_profiles,
    interaction(dataset_profiles$method, dataset_profiles$sample_id,
      drop=TRUE)), function(z) {
    z$section_centered <- z$section_expr - mean(z$section_expr, na.rm=TRUE)
    z$roi_centered <- z$roi_expr - mean(z$roi_expr, na.rm=TRUE)
    z
  }))
  groups <- split(centered_profiles,
    interaction(centered_profiles$method, centered_profiles$gene,
      drop=TRUE))
  for (z in groups) {
    keep <- is.finite(z$section_centered) & is.finite(z$roi_centered)
    rho <- if (sum(keep) < 3 || sd(z$section_centered[keep]) == 0 ||
        sd(z$roi_centered[keep]) == 0) NA_real_ else
      cor(z$section_centered[keep], z$roi_centered[keep],
        method="spearman")
    gene_level_index <- gene_level_index + 1L
    gene_level_results[[gene_level_index]] <- data.frame(
      dataset=dataset_name, method=z$method[1], gene=z$gene[1],
      rho=rho, n_patients=sum(keep))
  }
}
gene_level_results <- do.call(rbind, gene_level_results)
gene_level_results <- gene_level_results[
  is.finite(gene_level_results$rho), ]
gene_level_results$method <- factor(gene_level_results$method,
  levels=c("Rmol", "S2omics", "Random"))
gene_level_results$dataset <- factor(gene_level_results$dataset, levels=GENE_DATASETS)
gene_level_results$expression_processing <-
  "log2(CPM + 1), centered across genes within each patient and region"
gene_level_medians <- aggregate(rho ~ dataset + method,
  gene_level_results, median)
gene_level_medians$label <- sprintf("%.2f", gene_level_medians$rho)
gene_level_axis_limits <- data.frame(
  dataset=factor(GENE_DATASETS, levels=GENE_DATASETS),
  y_floor=c(-.2, floor(10 * min(gene_level_results$rho[gene_level_results$dataset == "Data_ILC"])) / 10, .15),
  y_ceiling=1.02)
# Genes are the paired units here (same gene, same sections, three methods).
gene_level_tests <- do.call(rbind, lapply(levels(gene_level_results$dataset), function(dataset_name) {
  d <- gene_level_results[gene_level_results$dataset == dataset_name, ]
  tests <- paired_tests(d$gene, d$method, d$rho, "F", sub("^Data_", "", dataset_name), "gene")
  tests$dataset <- factor(dataset_name, levels=levels(gene_level_results$dataset))
  tests$y_top <- 1; tests$y_span <- 1.02 - gene_level_axis_limits$y_floor[
    gene_level_axis_limits$dataset == dataset_name]
  tests
}))

# keep: the datasets to show (both for the two-facet panel; one per row in the dataset-row layout)
make_gene_level <- function(keep) {
  sub_ds <- function(d) d[d$dataset %in% keep, , drop=FALSE]
  gene_level_results <- sub_ds(gene_level_results); gene_level_axis_limits <- sub_ds(gene_level_axis_limits)
  gene_level_medians <- sub_ds(gene_level_medians); gene_level_tests <- sub_ds(gene_level_tests)
ggplot(gene_level_results,
  aes(method, rho, colour=method)) +
  geom_blank(data=gene_level_axis_limits,
    aes(x=1, y=y_floor), inherit.aes=FALSE) +
  geom_blank(data=gene_level_axis_limits,
    aes(x=1, y=y_ceiling), inherit.aes=FALSE) +
  geom_violin(aes(fill=method), width=.84, trim=TRUE,
    scale="width", alpha=.30, linewidth=.5) +
  geom_boxplot(width=.16, outlier.shape=NA, fill="white",
    colour="grey20", linewidth=.45) +
  geom_point(position=position_jitter(width=.09, height=0, seed=83),
    size=1.5, alpha=.32) +
  geom_text(data=gene_level_medians,
    aes(method, -Inf, label=label), inherit.aes=FALSE,
    vjust=-.45, size=5.8*FONT_SCALE, colour="black") +
  test_brackets(gene_level_tests) +
  facet_wrap(~dataset, nrow=1, scales="free_y",
    labeller=as_labeller(dataset_names)) +
  scale_x_discrete(labels=gene_method_labels) +
  scale_fill_manual(values=gene_method_colours, guide="none") +
  scale_colour_manual(values=gene_method_colours, guide="none") +
  scale_y_continuous(breaks=bounded_breaks, expand=expansion(mult=c(0, .14))) +
  labs(tag="D", title="Gene expression",
    x=NULL, y="Gene-wise\nSpearman ρ") + cth +
  theme(axis.text.x=element_text(angle=25, hjust=1),
    strip.background=element_blank())
}


section_heading <- function(tag, title, inside=FALSE) {
  ggplot() +
    labs(tag=tag, title=title) +
    theme_void() +
    theme(
      plot.title=element_text(face="bold", size=25*FONT_SCALE,
        hjust=0, margin=margin(0, 0, 0, 0)), plot.title.position="plot",
      plot.tag=element_text(face="bold", size=51*FONT_SCALE,
        margin=margin(l=9, r=7), hjust=0, vjust=if (inside) 0.5 else 1),
      # inside=TRUE (d-f) draws the tag within the plot so it adds no column width
      plot.tag.position=if (inside) c(0.02, 0.5) else "topleft",
      plot.margin=margin(0, 5, 0, 5))
}

# BCxenium example section S1 Top (Fig. 2a)
# Cached S1 Top cell map: cells with broad types, the rank-1 Rmol window and map limits.
he <- readRDS(file.path(DATA, "results_1_to_5/result2/xenium_s1top_he_panels_w.rds"))
s1_cells <- he$cells; s1_top <- he$top; he_lim <- he$pA$coordinates$limits
rm(he); gc(verbose=FALSE)

# cohort-wide repeated 2-fold RF comparison
rf_cache_file <- file.path(DATA,
  "results_1_to_5/result2/result2_cohort_rf_2fold50_celltype_accuracy.rds")
if (!file.exists(rf_cache_file)) {
  classifier_script <- "result2/result2_cohort_rf_classification.R"
  status <- system2("Rscript", classifier_script)
  if (!identical(status, 0L) || !file.exists(rf_cache_file))
    stop("Could not generate the cohort classifier cache")
}
MIN_TEST_CELLS <- 20   # a cell type is shown only if some section has at least this many test cells
make_rf_celltype <- function(rf_cache, tag, title, dataset, ylab="Held-out whole-slide\naccuracy") {
  rf_accuracy <- new_names(rf_cache$accuracy)
  rf_accuracy <- rf_accuracy[rf_accuracy$cell_type != "Other", ]
  rf_accuracy$cell_type[rf_accuracy$cell_type == "Firoblast"] <- "Fibroblast"   # typo in the IMPRESS labels
  rf_accuracy$cell_type <- gsub(".", " ", rf_accuracy$cell_type, fixed=TRUE)     # ILC labels: B.cells -> B cells
  # Too rare to evaluate (IMPRESS B cells: 1-5 test cells in 10 of 61 sections, never predicted by any method).
  max_test_cells <- tapply(rf_accuracy$total, rf_accuracy$cell_type, max)
  rf_accuracy <- rf_accuracy[rf_accuracy$cell_type %in%
    names(max_test_cells)[max_test_cells >= MIN_TEST_CELLS], ]
  rf_accuracy$method <- factor(rf_accuracy$method,
    levels=c("Rmol", "S2omics", "Random"))
  # Mean recall across the shown cell types per section (per repeat, then over repeats), tested as in B-C.
  section_recall <- aggregate(accuracy ~ sample_id + method,
    aggregate(accuracy ~ sample_id + repeat_id + method, rf_accuracy, mean, na.rm=TRUE), mean)
  tests <- paired_tests(analysis_unit(section_recall$sample_id), section_recall$method,
    section_recall$accuracy, tag, dataset, if (dataset == "BCxenium") "patient" else "section")
  section_mean <- tapply(section_recall$accuracy, section_recall$method, mean)
  test_text <- setNames(test_label(tests), tests$comparator)
  subtitle <- sprintf("Per-section balanced accuracy (mean recall across cell types)\nRmol %.2f   S2omics %.2f, %s   Random %.2f, %s",
    section_mean[["Rmol"]], section_mean[["S2omics"]], test_text[["S2omics"]],
    section_mean[["Random"]], test_text[["Random"]])

  rf_sample_cell <- aggregate(accuracy ~ sample_id + method + cell_type,
    rf_accuracy, mean, na.rm=TRUE)
  rf_summary <- aggregate(accuracy ~ method + cell_type, rf_sample_cell,
    function(x) c(mean=mean(x), sd=sd(x), n=length(x)))
  rf_summary <- cbind(rf_summary[c("method", "cell_type")],
    as.data.frame(rf_summary$accuracy))
  rf_summary$se <- rf_summary$sd / sqrt(rf_summary$n)
  rf_summary$ci_low <- pmax(0, rf_summary$mean - 1.96 * rf_summary$se)
  rf_summary$ci_high <- pmin(1, rf_summary$mean + 1.96 * rf_summary$se)
  rf_summary$method <- factor(rf_summary$method,
    levels=c("Rmol", "S2omics", "Random"))
  roiscope_rmol <- rf_summary[rf_summary$method == "Rmol",
    c("cell_type", "mean")]
  names(roiscope_rmol)[2] <- "mean_rmol"
  roiscope_s2 <- rf_summary[rf_summary$method == "S2omics",
    c("cell_type", "mean")]
  names(roiscope_s2)[2] <- "mean_s2omics"
  roiscope_order <- merge(roiscope_rmol, roiscope_s2, by="cell_type")
  roiscope_order$advantage <- roiscope_order$mean_rmol -
    roiscope_order$mean_s2omics
  roiscope_order <- roiscope_order$cell_type[
    order(roiscope_order$advantage, decreasing=TRUE)]
  rf_summary$cell_type <- factor(rf_summary$cell_type,
    levels=roiscope_order)
  
  p_rf_celltype <- ggplot(rf_summary,
      aes(cell_type, mean, fill=method)) +
    geom_col(position=position_dodge(width=.82), width=.74,
      colour="white", linewidth=.35) +
    geom_errorbar(aes(ymin=ci_low, ymax=ci_high),
      position=position_dodge(width=.82), width=.18,
      linewidth=.55, colour="grey20") +
    scale_fill_manual(values=gene_method_colours,
      labels=gene_method_labels, name=NULL) +
    scale_y_continuous(limits=c(-.03, 1), breaks=seq(0, 1, .25),
      expand=expansion(mult=c(0, .02))) +
    scale_x_discrete() +
    labs(tag=tag, title=title,
      x=NULL, y=ylab) + cth +
    theme(axis.text.x=element_text(angle=40, hjust=1, vjust=1),
      legend.position="bottom", legend.justification="center") +
    guides(fill=guide_legend(nrow=1))
  
  p_rf_celltype
}
rf_cache <- readRDS(rf_cache_file)
p_rf_celltype <- make_rf_celltype(rf_cache, "G", "Cohort-wide cell-type classification accuracy (BCxenium)", "BCxenium") +
  plot_layout(widths=unit(13.33, "in"), heights=unit(4.09, "in"))
rf_accuracy <- new_names(rf_cache$accuracy); rf_accuracy <- rf_accuracy[rf_accuracy$cell_type != "Other", ]

rf_balanced_repeat <- aggregate(accuracy ~ sample_id + repeat_id + method,
  rf_accuracy, mean, na.rm=TRUE)
rf_balanced <- aggregate(accuracy ~ sample_id + method,
  rf_balanced_repeat, mean, na.rm=TRUE)
rf_balanced$method <- factor(rf_balanced$method,
  levels=c("Rmol", "S2omics", "Random"))
rf_balanced_labels <- aggregate(accuracy ~ method, rf_balanced,
  function(x) c(median=median(x), label_y=min(.96, max(x) + .045)))
rf_balanced_labels <- cbind(rf_balanced_labels["method"],
  as.data.frame(rf_balanced_labels$accuracy))
rf_balanced_labels$label <- sprintf("%.3f",
  rf_balanced_labels$median)


# IMPRESS
# One IMPRESS section (HER2_105) with its composition and top-3 Rmol windows, drawn on H&E-predicted cell
# types (result2_impress_panels.R; not shown in the paper). Fig. 2g: cohort-wide classification on the IMPRESS
# sections (result2_cohort_rf_classification.R with R2RF_DATASET=impress).
imp <- readRDS(file.path(DATA, "results_1_to_5/result2/impress_he105_panels_w.rds"))
imp$pA$layers <- Filter(function(l) !inherits(l$geom, "GeomLabel"), imp$pA$layers)   # boxes only, no rank numbers
# Larger cell dots than the cached result2_impress_panels.R plots (section map 2.2 -> 4.4 px; window zooms 0.7 -> 1.4)
for (k in seq_along(imp$pA$layers)) if (!is.null(imp$pA$layers[[k]]$geom_params$pointsize))
  imp$pA$layers[[k]]$geom_params$pointsize <- 2 * imp$pA$layers[[k]]$geom_params$pointsize
for (i in 1:3) for (k in seq_along(imp$insets[[i]]$layers)) if (inherits(imp$insets[[i]]$layers[[k]]$geom, "GeomPoint"))
  imp$insets[[i]]$layers[[k]]$aes_params$size <- 2 * imp$insets[[i]]$layers[[k]]$aes_params$size
pH <- imp$pA + scale_colour_manual(values = ICOL, guide = "none") + labs(title="Predicted cell types") +
  theme(plot.title=element_text(size=25*FONT_SCALE, face="bold", hjust=0, margin=margin(l=62)), plot.title.position="plot", plot.subtitle=element_text(size=18*FONT_SCALE, colour="grey25", hjust=0, margin=margin(l=62, b=4)),
    legend.text=element_text(size=13*FONT_SCALE), legend.position="bottom", legend.key.size=unit(6, "mm"))
imp_insets <- imp$insets
for (i in 1:3) imp_insets[[i]] <- imp_insets[[i]] + scale_colour_manual(values = ICOL, guide = "none") + labs(caption=sprintf("balanced accuracy\n= %.2f", mean(imp$acc$balanced_accuracy[imp$acc$rank == i]))) +
  theme(plot.title=element_text(hjust=0.5, size=25*FONT_SCALE, face="bold", margin=margin(b=2)),
    plot.caption=element_text(hjust=0.5, size=18*FONT_SCALE, margin=margin(t=3)), plot.margin=margin(2,2,2,2),
    panel.widths=unit(3.59, "in"), panel.heights=unit(3.59, "in"))
tagged <- function(p, t) wrap_elements(full=p) + labs(tag=t) +
  theme(plot.tag=element_text(face="bold", size=34*FONT_SCALE, margin=margin(l=8,r=5)), plot.tag.position="topleft")
supp_imp_top <- (wrap_elements(full=(p_bar_i + labs(tag="a")) + plot_layout(widths=unit(4.0, "in"), heights=unit(4.2, "in"))) |
  tagged(pH, "b")) + plot_layout(widths=c(1, 1.6))
supp_imp_fig <- (wrap_elements(full=supp_imp_top) / tagged(imp_insets, "c")) + plot_layout(heights=c(7.8, 6.6))
# ILC row of G: Visium spots mix several cells, so each spot's CARD proportion of every cell type is predicted
# (random-forest regression; result2/result2_ilc_proportion_regression.R) and scored as Pearson r with the CARD
# proportion on held-out spots. The earlier dominant-label classification is kept in
# result2_cohort_rf_2fold50_celltype_accuracy_ilc.rds.
ilc_prop <- new_names(readRDS(file.path(OUT, "result2", "result2_ilc_proportion_regression.rds"))$metrics)
ilc_prop <- ilc_prop[ilc_prop$test_spots == "all" & is.finite(ilc_prop$r), ]
ilc_prop <- aggregate(cbind(accuracy = r, total = n_test) ~ sample_id + repeat_id + method + cell_type, ilc_prop, mean)
p_rf_ilc <- make_rf_celltype(list(accuracy = ilc_prop), "G",
  "Cohort-wide cell-type proportion prediction (Data_ILC)", "ILC", ylab = "Held-out proportion\ncorrelation (r)") + plot_layout(widths=unit(13.33, "in"), heights=unit(4.09, "in"))
p_rf_imp <- make_rf_celltype(readRDS(file.path(DATA, "results_1_to_5/result2/result2_cohort_rf_2fold50_celltype_accuracy_impress.rds")), "G",
  "Cohort-wide cell-type classification accuracy (IMPRESS)", "IMPRESS") + plot_layout(widths=unit(13.33, "in"), heights=unit(4.09, "in"))

# cells or spots per ROI (Fig. 2c, Supplementary Fig. 3)
TOP_M <- c("Rmol", "S2omics", "Random")
# C: number of cells (BCxenium, IMPRESS) or Visium spots (ILC) inside each method's ROI (box plot across sections).
sec_frac <- do.call(rbind, Map(function(cmp, ds) {n <- unique(cmp[c("sample_id", "region", "n")])
  whole <- n[n$region == "whole_section", ]; n <- n[n$region %in% TOP_M, ]
  data.frame(n, dataset = ds, pct = 100 * n$n / whole$n[match(n$sample_id, whole$sample_id)])},
  list(comp_x, comp_l, comp_i), c("BCxenium", "ILC", "IMPRESS")))
sec_frac$region <- factor(sec_frac$region, levels = TOP_M)
sec_frac$dataset <- factor(sec_frac$dataset, levels = c("BCxenium", "ILC", "IMPRESS"))
write.csv(sec_frac, file.path(OUT, "result2", "result2_fig2c_roi_units.csv"), row.names = FALSE)   # read by Supplementary Fig. 3
