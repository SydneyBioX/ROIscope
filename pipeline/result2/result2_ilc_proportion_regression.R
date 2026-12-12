# Result 2 panel g, ILC row: cell-type proportions predicted from a single ROI.
# Each Visium spot mixes several cells, so instead of classifying spots by their dominant CARD type (as in
# result2_cohort_rf_classification.R), this regresses each spot's CARD proportion of every major cell type.
# Same design as the classifier, for each of 42 sections, repeat and method (Rmol, S2omics, Random):
#   - all spots are split at random into two folds (same split for every method);
#   - training spots = spots inside the method's ROI that fall in the training fold;
#   - test spots = all spots of the held-out fold across the whole section (same for every method);
#   - features: the section's 2,000 most variable genes (chosen without labels), log1p(CP10k); gene scaling and a
#     30-PC PCA fitted on the training spots only; one random-forest regression (200 trees) per cell type.
# Saved per section x repeat x method x cell type: Pearson r between predicted and CARD proportions on test spots,
# mean absolute error (MAE), and the MAE of a no-expression baseline that predicts the ROI's mean proportion.
# R2PROP_TEST=1 runs one section and one repeat into tempdir.
suppressPackageStartupMessages({library(Matrix);library(randomForest)})
source("paths.R")
DATA <- data_root
OUTFILE <- file.path(DATA,'results_1_to_5','result2','result2_ilc_proportion_regression.rds')
REPEATS <- 20L;FOLDS <- 2L;TREES <- 200L;PCS <- 30L;CORES <- 6L
TEST <- identical(Sys.getenv('R2PROP_TEST'),'1')
ILC <- file.path(DATA,'ILC','ilc_data')
rois <- new_names(read.csv(file.path(DATA,'results_1_to_5','result3','result3_cohort_roi_wsi_correlations','selected_rois.csv')))
rois <- rois[rois$method %in% c('Rmol','S2omics','Random'),]
spots_all <- read.csv(file.path(ILC,'bc_spots_um.csv'))
md <- read.csv(file.path(ILC,'STutility_spot_metadata.csv'))
CT <- grep('^CARD_major_',names(md),value=TRUE)
md$key <- paste0('ST',md$orig.ident,'|',sub('^sample[0-9]+_(.+)_[0-9]+$','\\1',md$barcode))
pip <- function(x,y,px,py) {ins <- rep(FALSE,length(x)); j <- length(px)
  for (i in seq_along(px)) {ins <- xor(ins,((py[i] > y) != (py[j] > y)) & (x < (px[j]-px[i])*(y-py[i])/(py[j]-py[i]+.Machine$double.eps)+px[i])); j <- i}; ins}
samples <- sort(unique(rois$sample_id)); if (TEST) samples <- samples[1]
tmp <- file.path(tempdir(),'r2prop'); dir.create(tmp,showWarnings=FALSE)
PART <- file.path(DATA,'results_1_to_5','result2','result2_prop_parts_ilc'); dir.create(PART,showWarnings=FALSE)
for (s in samples) {f <- file.path(ILC,'h5_all',paste0(s,'_filtered_feature_bc_matrix.h5'))
  cn <- sparseMatrix(i=rhdf5::h5read(f,'matrix/indices')+1L,p=rhdf5::h5read(f,'matrix/indptr'),x=as.numeric(rhdf5::h5read(f,'matrix/data')),
    dims=rhdf5::h5read(f,'matrix/shape'),dimnames=list(make.unique(rhdf5::h5read(f,'matrix/features/name')),rhdf5::h5read(f,'matrix/barcodes')))
  sp <- spots_all[spots_all$sample_id == s & !is.na(spots_all$cell_type),]
  prop <- as.matrix(md[match(paste0(s,'|',sp$barcode),md$key),CT]); ok <- complete.cases(prop)
  sp <- sp[ok,]; prop <- prop[ok,,drop=FALSE]; colnames(prop) <- sub('^CARD_major_','',CT); cn <- cn[,sp$barcode]
  ln <- cn %*% Diagonal(x=1e4/pmax(Matrix::colSums(cn),1)); ln@x <- log1p(ln@x)
  mu <- Matrix::rowMeans(ln); v <- Matrix::rowMeans(ln^2) - mu^2; x <- t(ln[order(v,decreasing=TRUE)[1:2000],])
  inside <- lapply(c('Rmol','S2omics','Random'),function(m){r <- rois[rois$sample_id == s & rois$method == m,]
    if (r$roi_shape == 'polygon') pip(sp$x_um,sp$y_um,as.numeric(r[c('x0','x1','x2','x3')]),as.numeric(r[c('y0','y1','y2','y3')]))
    else abs(sp$x_um-r$X_Coord) <= r$box_um/2 & abs(sp$y_um-r$Y_Coord) <= r$box_um/2}); names(inside) <- c('Rmol','S2omics','Random')
  saveRDS(list(x=as(x,'CsparseMatrix'),prop=prop,dominant=sp$cell_type,inside=inside),file.path(tmp,paste0(s,'.rds')))}
if (TEST) {REPEATS <- 1L; OUTFILE <- file.path(tempdir(),'r2prop_test.rds')}
run_sample <- function(si) {
  part_file <- file.path(PART,paste0(samples[si],'.rds')); if (!TEST && file.exists(part_file)) return(new_names(readRDS(part_file)))
  s <- samples[si]; d <- readRDS(file.path(tmp,paste0(s,'.rds'))); n <- nrow(d$x); types <- colnames(d$prop)
  inside <- Filter(function(z) sum(z) >= 10, new_names(d$inside)); out <- list()
  for (rep in seq_len(REPEATS)) {
    set.seed(1e6*si+rep); fold <- sample(rep(seq_len(FOLDS),length.out=n))
    for (k in seq_len(FOLDS)) {
      te <- which(fold == k); xte <- as.matrix(d$x[te,]); yte <- d$prop[te,,drop=FALSE]
      for (m in names(inside)) {
        tr <- which(inside[[m]] & fold != k); xtr <- as.matrix(d$x[tr,]); ytr <- d$prop[tr,,drop=FALSE]
        mu <- colMeans(xtr); sdv <- apply(xtr,2,sd); g <- is.finite(sdv) & sdv > 0
        ztr <- sweep(sweep(xtr[,g,drop=FALSE],2,mu[g]),2,sdv[g],'/')
        pc <- prcomp(ztr,center=FALSE,scale.=FALSE,rank.=min(PCS,ncol(ztr),nrow(ztr)-1L))
        pte <- sweep(sweep(xte[,g,drop=FALSE],2,mu[g]),2,sdv[g],'/') %*% pc$rotation
        pred <- sapply(types,function(t){set.seed(1e6*si+1e3*rep+10*k+match(m,names(inside)))
          if (sd(ytr[,t]) == 0) rep(mean(ytr[,t]),nrow(pte)) else predict(randomForest(pc$x,ytr[,t],ntree=TREES),pte)})
        pred <- matrix(pred,nrow=nrow(pte),dimnames=list(NULL,types))
        for (sub in c('all','outside')) {i <- if (sub == 'all') seq_along(te) else which(!inside[[m]][te])
          out[[length(out)+1]] <- data.frame(sample_id=s,repeat_id=rep,fold=k,method=m,test_spots=sub,cell_type=types,n_test=length(i),
            n_train=length(tr),true_mean=colMeans(yte[i,,drop=FALSE]),
            r=sapply(types,function(t) suppressWarnings(cor(pred[i,t],yte[i,t]))),
            mae=colMeans(abs(pred[i,,drop=FALSE]-yte[i,,drop=FALSE])),
            mae_baseline=colMeans(abs(sweep(yte[i,,drop=FALSE],2,colMeans(ytr)))))}
      }
    }
  }
  res <- do.call(rbind,out); rownames(res) <- NULL
  if (!TEST) saveRDS(res,part_file); message(s,' done'); res
}
out <- parallel::mclapply(seq_along(samples),run_sample,mc.cores=CORES,mc.preschedule=FALSE)
if (any(vapply(out,inherits,logical(1),'try-error'))) stop('A section failed: ',paste(out[vapply(out,inherits,logical(1),'try-error')],collapse='\n'))
res <- do.call(rbind,out)
saveRDS(list(metrics=res,settings=list(repeats=REPEATS,folds=FOLDS,trees=TREES,pcs=PCS,
  target='CARD major cell-type proportion per spot (9 types)',
  evaluation='train on selected-ROI spots in the training fold; test on all held-out spots of the section',
  script='results_1_to_5/result2/result2_ilc_proportion_regression.R')),OUTFILE)
message('Saved ',OUTFILE)
