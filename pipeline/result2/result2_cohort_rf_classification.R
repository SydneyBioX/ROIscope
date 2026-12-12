# Result 2 panel G cache: cohort-wide cell-type classification from a single ROI.
# R2RF_DATASET=xenium (default; BCxenium, 12 sections), impress (IMPRESS, 61 sections; H&E-predicted expression)
# or ilc (ILC Visium, 42 sections; units are spots labelled with their dominant deconvolved cell type, features are
# each section's 2,000 most variable genes, chosen without labels from all spots; ROIs as in result2_ilc_inputs.R).
# For each section, repeat and method (Rmol, S2omics, Random):
#   - all cells are split at random into two folds (same split for every method);
#   - training cells = cells inside the method's 1 mm ROI that fall in the training fold;
#   - test cells = up to 2,000 cells per broad cell type sampled from the held-out fold of the whole section
#     (same test cells for every method);
#   - preprocessing: per-cell log1p(counts / library size x 1e4); gene centring/scaling and a 30-PC PCA fitted on the
#     training cells only and then applied to the test cells; random forest with 200 trees on the PCs.
# Per-type recall (correct / total) is saved for every section x repeat x method; result2.R averages it.
# Output: result2_cohort_rf_2fold50_celltype_accuracy.rds (read by result2.R panel G).
suppressPackageStartupMessages({library(SeuratObject);library(Matrix);library(randomForest)})
source("paths.R")
DATA <- data_root
DATASET <- Sys.getenv('R2RF_DATASET','xenium'); stopifnot(DATASET %in% c('xenium','impress','ilc'))
OUTFILE <- file.path(DATA,'results_1_to_5','result2',switch(DATASET, xenium='result2_cohort_rf_2fold50_celltype_accuracy.rds', impress='result2_cohort_rf_2fold50_celltype_accuracy_impress.rds', ilc='result2_cohort_rf_2fold50_celltype_accuracy_ilc.rds'))
REPEATS <- 50L;FOLDS <- 2L;TREES <- 200L;PCS <- 30L;MAX_TEST <- 2000L;CORES <- 6L
HALF <- if (DATASET == 'xenium') 500 else 500/1.253   # IMPRESS centroids are in raw units (um / 1.253)
SCALE <- if (DATASET == 'impress') 1.253 else 1
source("s2omics/s2omics_rois.R")
TEST <- identical(Sys.getenv('R2RF_TEST'),'1')   # quick check: one section, one repeat, written to tempdir
# Broad labels: same keyword rules as result2.R.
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
# ROIs: Rmol from the core pipeline (result2_rmol_rois.R); S2omics and Random from the dataset's ROI table (as in result2.R).
if (DATASET != 'ilc') {
rois_cmp <- new_names(read.csv(if (DATASET == 'xenium') file.path(DATA,'xenium','xenium_all_rois.csv') else file.path(DATA,'impress','impress_lasso_analysis','impress_all_rois.csv')))
if (DATASET == 'xenium') {   # Random = eligible-grid draw (result2_bcxenium_random_rois.R)
  rr <- read.csv(file.path(DATA,'results_1_to_5','result2','result2_bcxenium_random_rois.csv'))
  rois_cmp <- rbind(rois_cmp[rois_cmp$method != 'Random',c('sample_id','method','X_Coord','Y_Coord')], rr[c('sample_id','method','X_Coord','Y_Coord')])}
if (DATASET == 'impress') {   # Random = the Fig. 5 random ROI (eligible-grid draw), um -> raw IMPRESS units
  f5 <- read.csv(file.path(DATA,'results_1_to_5','result5','current_core_and_s2omics_roi_coordinates.csv')); f5 <- f5[f5$method == 'Random',]
  rois_cmp <- rbind(rois_cmp[rois_cmp$method != 'Random',c('sample_id','method','X_Coord','Y_Coord')],
    data.frame(sample_id=f5$sid,method='Random',X_Coord=f5$X_Coord_um/1.253,Y_Coord=f5$Y_Coord_um/1.253))
  s2 <- S2_ROTATED[S2_ROTATED$dataset == 'impress',]   # S2omics: high-resolution re-run (s2omics_rotated/); the polygon is used via in_s2_roi
  rois_cmp <- rbind(rois_cmp[rois_cmp$method != 'S2omics',],
    data.frame(sample_id=s2$sample_id,method='S2omics',X_Coord=s2$cx_um/1.253,Y_Coord=s2$cy_um/1.253))}
rois_rmol <- new_names(read.csv(file.path(DATA,'results_1_to_5/result2/result2_core_w_rois.csv'))); rois_rmol <- rois_rmol[rois_rmol$dataset == DATASET,]
rois <- rbind(rois_rmol[c('sample_id','method','X_Coord','Y_Coord')],
  rois_cmp[rois_cmp$method %in% c('S2omics','Random'),c('sample_id','method','X_Coord','Y_Coord')])
} else {
  rois <- new_names(read.csv(file.path(DATA,'results_1_to_5','result3','result3_cohort_roi_wsi_correlations','selected_rois.csv')))
  rois <- rois[rois$method %in% c('Rmol','S2omics','Random'),]
}
# Split the Xenium object into per-section normalised matrices (cells x genes) so workers stay small.
# R2RF_PREP_DIR: reuse per-section matrices prepared by an earlier run (sections already there are not rebuilt).
# R2RF_ONLY: train only these methods (comma-separated, e.g. Random) into result2_rf_parts_<dataset>_<methods>/; see
# result2_rf_merge_methods.R to combine them with the saved parts of the other methods.
PREP <- Sys.getenv('R2RF_PREP_DIR'); ONLY <- strsplit(Sys.getenv('R2RF_ONLY'), ',')[[1]]
tmp <- if (nzchar(PREP)) PREP else file.path(tempdir(),'r2rf');dir.create(tmp,showWarnings=FALSE)
# Per-section results are saved as they finish, so an interrupted run resumes where it stopped.
PART <- file.path(DATA, 'results_1_to_5', 'result2', paste0('result2_rf_parts_', DATASET, if (length(ONLY)) paste0('_', paste(ONLY, collapse='_')) else '')); dir.create(PART, showWarnings = FALSE)
write_section <- function(s, cn, md, type, inside=NULL) {lib <- Matrix::colSums(cn);keep <- lib > 0
  x <- as(Diagonal(x=1e4/lib[keep]) %*% t(cn[,keep]),'CsparseMatrix');x@x <- log1p(x@x);colnames(x) <- rownames(cn)
  saveRDS(list(x=x,xc=md$x_centroid[keep],yc=md$y_centroid[keep],type=type[keep],
    inside=if (is.null(inside)) NULL else lapply(inside,function(z) z[keep])),file.path(tmp,paste0(s,'.rds')))}
if (DATASET == 'xenium') {
  xen <- readRDS(file.path(DATA,'xenium','Xenium_Breast_Cancer_All_Samples_Clean.rds'))
  samples <- sort(unique(xen$orig.ident));if (TEST) samples <- samples[1]
  for (s in samples) {cn <- LayerData(xen[['RNA']],layer=paste0('counts.',s));md <- xen@meta.data[colnames(cn),]
    write_section(s, cn, md, xen_broad_labels(md$cell_type))}
  rm(xen);invisible(gc())
} else if (DATASET == 'ilc') {
  ILC <- file.path(DATA,'ILC','ilc_data'); spots_all <- read.csv(file.path(ILC,'bc_spots_um.csv'))
  pip <- function(x,y,px,py) {ins <- rep(FALSE,length(x)); j <- length(px)
    for (i in seq_along(px)) {ins <- xor(ins,((py[i] > y) != (py[j] > y)) & (x < (px[j]-px[i])*(y-py[i])/(py[j]-py[i]+.Machine$double.eps)+px[i])); j <- i}; ins}
  samples <- sort(unique(rois$sample_id)); if (TEST) samples <- samples[1]
  for (s in samples) {f <- file.path(ILC,'h5_all',paste0(s,'_filtered_feature_bc_matrix.h5'))
    cn <- sparseMatrix(i=rhdf5::h5read(f,'matrix/indices')+1L,p=rhdf5::h5read(f,'matrix/indptr'),x=as.numeric(rhdf5::h5read(f,'matrix/data')),
      dims=rhdf5::h5read(f,'matrix/shape'),dimnames=list(make.unique(rhdf5::h5read(f,'matrix/features/name')),rhdf5::h5read(f,'matrix/barcodes')))
    sp <- spots_all[spots_all$sample_id == s & !is.na(spots_all$cell_type),]; cn <- cn[,sp$barcode]
    # 2,000 most variable genes across all spots of the section (no labels used; same features for every method)
    ln <- cn %*% Diagonal(x=1e4/pmax(Matrix::colSums(cn),1)); ln@x <- log1p(ln@x)
    mu <- Matrix::rowMeans(ln); v <- Matrix::rowMeans(ln^2) - mu^2; cn <- cn[order(v,decreasing=TRUE)[1:2000],]
    inside <- lapply(c('Rmol','S2omics','Random'),function(m){r <- rois[rois$sample_id == s & rois$method == m,]
      if (r$roi_shape == 'polygon') pip(sp$x_um,sp$y_um,as.numeric(r[c('x0','x1','x2','x3')]),as.numeric(r[c('y0','y1','y2','y3')]))
      else abs(sp$x_um-r$X_Coord) <= r$box_um/2 & abs(sp$y_um-r$Y_Coord) <= r$box_um/2}); names(inside) <- c('Rmol','S2omics','Random')
    write_section(s, cn, data.frame(x_centroid=sp$x_um,y_centroid=sp$y_um), sp$cell_type, inside)}
} else {
  files <- list.files(file.path(DATA,'impress','impress_analysis','impress_data','impress_raw','seurat_objects'),'_Seurat[.]rds$',full.names=TRUE)
  ids <- sub('^.*(HER2_[0-9]+)_Seurat[.]rds$','\\1',basename(files)); keep_f <- ids %in% rois_rmol$sample_id
  files <- files[keep_f]; samples <- ids[keep_f]; if (TEST) {files <- files[1]; samples <- samples[1]}
  for (i in seq_along(files)) {if (file.exists(file.path(tmp,paste0(samples[i],'.rds')))) next; o <- readRDS(files[i]); cn <- LayerData(o[['RNA']],layer='counts'); cn <- cn[rownames(cn) != 'cell-id',,drop=FALSE]
    md <- o@meta.data[match(colnames(cn),rownames(o@meta.data)),]; type <- ifelse(md$cell_type == 'unassigned','Other',md$cell_type)
    write_section(samples[i], cn, md, type); rm(o,cn,md); invisible(gc())}
}
if (TEST) {REPEATS <- 1L;OUTFILE <- file.path(tempdir(),'r2rf_test.rds')}
run_sample <- function(si) {
  part_file <- file.path(PART, paste0(samples[si], '.rds')); if (!TEST && file.exists(part_file)) return(lapply(readRDS(part_file), new_names))
  s <- samples[si];d <- readRDS(file.path(tmp,paste0(s,'.rds')));n <- nrow(d$x);types <- sort(unique(d$type))
  inside <- if (!is.null(d$inside)) new_names(d$inside) else {z <- lapply(c('Rmol','S2omics','Random'),function(m){r <- rois[rois$sample_id == s & rois$method == m,]
    if (nrow(r) != 1) return(NULL)
    if (m == 'S2omics') return(in_s2_roi(d$xc * SCALE, d$yc * SCALE, DATASET, s))   # S2omics ROI as returned (rotated polygon)
    abs(d$xc-r$X_Coord) <= HALF & abs(d$yc-r$Y_Coord) <= HALF});names(z) <- c('Rmol','S2omics','Random');z}
  inside <- Filter(function(z) !is.null(z) && sum(z) >= 10, inside)
  seed_order <- names(inside)   # seeds use each method's position among all available methods, so a subset run matches a full run
  if (length(ONLY)) inside <- inside[intersect(names(inside), ONLY)]   # skip methods without an ROI (IMPRESS S2omics) or with <10 cells
  acc <- bal <- acc_out <- conf <- list()
  for (rep in seq_len(REPEATS)) {
    set.seed(1e6*si+rep);fold <- sample(rep(seq_len(FOLDS),length.out=n))
    res <- list()
    for (k in seq_len(FOLDS)) {
      test <- unlist(lapply(types,function(t){z <- which(fold == k & d$type == t);if (length(z) > MAX_TEST) z <- sample(z,MAX_TEST);z}))
      xte <- as.matrix(d$x[test,]);yte <- d$type[test]
      for (m in names(inside)) {
        tr <- which(inside[[m]] & fold != k);xtr <- as.matrix(d$x[tr,]);ytr <- factor(d$type[tr])
        mu <- colMeans(xtr);sdv <- apply(xtr,2,sd);g <- is.finite(sdv) & sdv > 0
        ztr <- sweep(sweep(xtr[,g,drop=FALSE],2,mu[g]),2,sdv[g],'/')
        pc <- prcomp(ztr,center=FALSE,scale.=FALSE,rank.=min(PCS,ncol(ztr),nrow(ztr)-1L))
        pte <- sweep(sweep(xte[,g,drop=FALSE],2,mu[g]),2,sdv[g],'/') %*% pc$rotation
        set.seed(1e6*si+1e3*rep+10*k+match(m,seed_order))
        pred <- if (nlevels(ytr) > 1) as.character(predict(randomForest(pc$x,ytr,ntree=TREES),pte)) else rep(levels(ytr),length(yte))
        res[[length(res)+1]] <- data.frame(method=m,cell_type=yte,correct=as.integer(pred == yte),predicted=pred,inside_roi=inside[[m]][test])
      }
    }
    r <- do.call(rbind,res)
    a <- aggregate(correct~method+cell_type,r,sum);a$total <- aggregate(correct~method+cell_type,r,length)$correct
    a$accuracy <- a$correct/a$total;a$sample_id <- s;a$repeat_id <- rep;acc[[rep]] <- a
    b <- aggregate(accuracy~method,a,mean);bal[[rep]] <- data.frame(sample_id=s,repeat_id=rep,method=b$method,accuracy=b$accuracy)
    # Supplementary outputs (do not change the main results): recall on test cells outside the method's ROI, and a confusion table.
    ro <- r[!r$inside_roi,];ao <- aggregate(correct~method+cell_type,ro,sum);ao$total <- aggregate(correct~method+cell_type,ro,length)$correct
    ao$accuracy <- ao$correct/ao$total;ao$sample_id <- s;ao$repeat_id <- rep;acc_out[[rep]] <- ao
    conf[[rep]] <- aggregate(n~method+cell_type+predicted,transform(r,n=1L),sum)
  }
  cf <- aggregate(n~method+cell_type+predicted,do.call(rbind,conf),sum);cf$sample_id <- s
  res_s <- list(acc=do.call(rbind,acc),bal=do.call(rbind,bal),acc_out=do.call(rbind,acc_out),conf=cf)
  if (!TEST) saveRDS(res_s, part_file); message(s,' done'); res_s
}
out <- parallel::mclapply(seq_along(samples),run_sample,mc.cores=CORES,mc.preschedule=FALSE)
if (any(vapply(out,inherits,logical(1),'try-error'))) stop('A section failed: ',paste(out[vapply(out,inherits,logical(1),'try-error')],collapse='\n'))
saveRDS(list(accuracy=do.call(rbind,lapply(out,`[[`,'acc')),balanced_accuracy=do.call(rbind,lapply(out,`[[`,'bal')),rois=rois,
  accuracy_outside_roi=do.call(rbind,lapply(out,`[[`,'acc_out')),confusion=do.call(rbind,lapply(out,`[[`,'conf')),
  settings=list(repeats=REPEATS,folds=FOLDS,trees=TREES,pcs=PCS,maximum_test_cells_per_type_per_fold=MAX_TEST,
    evaluation='train on selected-ROI cells in the training fold; test on held-out whole-slide cells',
    preprocessing='log1p(CP10k) per cell; gene scaling and PCA fitted on training cells only; same folds and test cells across methods',
    dataset=DATASET,script='results_1_to_5/result2/result2_cohort_rf_classification.R')),OUTFILE)
message('Saved ',OUTFILE)
