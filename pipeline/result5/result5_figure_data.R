# Tables behind Fig. 5 that are computed from the saved model outputs (no model is refitted):
#   a  smoothed pathway landscapes of HER2_111 (panel_A_options/landscape_HER2_111.rds)
#   d  features of the metabolism-ROI LASSO model (panel_D_metabolism_model_features.csv)
#   e  stromal CD8+ fraction per patient, whole section and metabolism ROI (panel_F_stromal_cd8_cohort.csv)
# Upstream: result5_build_inputs.R, result5_lasso_models.R, result5_nonzero_frequency.R.
suppressPackageStartupMessages({library(SeuratObject)})
source("paths.R")
BASE <- file.path(data_root, "results_1_to_5/result5")
ROOT <- data_root
OUT <- BASE
SEURAT <- file.path(ROOT,'impress/impress_analysis/impress_data/impress_raw/seurat_objects')
CT_ORDER <- c('ECM1+ Malignant','ACTA2+ Myoepi','Fibroblast','VWF+ Endothelial','Macrophage','IRF7+ DC','Plasma','B Cells','CD4 T','Unassigned')

# A. Pathway landscapes of one section (Fig. 5a)
# HER2_111 is shown because its six pathway ROIs do not overlap (58 of 61 sections have at least one overlapping pair).
# Landscape: per-cell pathway score averaged within 500 um of each 100 um tissue bin, within-slide percentile, top 20% coloured
# (as result5_pathway_landscapes.R, option 2); cached in panel_A_options/landscape_<section>.rds.
PATHS <- c(proliferation='Proliferation',immune='Immune',migration='Migration',cell_adhesion='Cell adhesion',
  inflammation='Inflammation',metabolism='Metabolism')
EXA <- 'HER2_111';SMOOTH_UM <- 500;TOP <- .8
oa <- readRDS(list.files(SEURAT,paste0(EXA,'_Seurat[.]rds$'),full.names=TRUE));mda <- oa@meta.data;rm(oa);gc(verbose=FALSE)
ca <- data.frame(id=rownames(mda),x=mda$x_centroid*1.253,y=mda$y_centroid*1.253,
  cell_type=dplyr::recode(mda$cell_type,Firoblast='Fibroblast',unassigned='Unassigned'));ca <- ca[is.finite(ca$x)&is.finite(ca$y),]
ca$cell_type <- factor(ca$cell_type,levels=CT_ORDER)
land_file <- file.path(BASE,'panel_A_options',paste0('landscape_',EXA,'.rds'))
if(!file.exists(land_file)){
  pw <- read.csv(file.path(ROOT,'impress/impress_analysis/impress_data/impress_raw/pathway_scores',paste0(EXA,'.csv')),row.names=1,check.names=FALSE)
  sc <- merge(ca,data.frame(id=rownames(pw),pw[names(PATHS)],check.names=FALSE),by='id')
  occ <- unique(data.frame(bx=floor(ca$x/100)*100+50,by=floor(ca$y/100)*100+50))
  nn <- RANN::nn2(as.matrix(sc[c('x','y')]),as.matrix(occ),k=min(nrow(sc),4000),searchtype='radius',radius=SMOOTH_UM)$nn.idx
  sm <- cbind(occ,as.data.frame(lapply(setNames(names(PATHS),names(PATHS)),function(m){v <- sc[[m]]
    vapply(seq_len(nrow(occ)),function(i){j <- nn[i,];j <- j[j>0];if(length(j))mean(v[j]) else NA_real_},numeric(1))})))
  saveRDS(sm,land_file)}

# D. What the metabolism-ROI model uses (Fig. 5d)
# Features with a non-zero coefficient in >= 10% of the Fig. 5c LASSO fits (nonzero_frequency.csv, result5_nonzero_frequency.R);
# colour, the group with higher values (two-sided Wilcoxon, Benjamini-Hochberg-adjusted P < 0.05 across the features shown;
# 61 ROIs), grey otherwise.
sel <- read.csv(file.path(BASE,'nonzero_frequency.csv'));sel <- sel[sel$method=='metabolism' & sel$nonzero_frequency>=.1,]
mf_all <- new_names(read.csv(file.path(BASE,'all_method_24_feature_model_input.csv'),check.names=FALSE));mf <- mf_all[mf_all$method=='metabolism',]
sel$p <- sapply(sel$feature,function(f){x <- mf[[f]];x[is.na(x)] <- 0;wilcox.test(x~mf$truth,exact=FALSE)$p.value})
sel$p_adj <- p.adjust(sel$p,'BH')
sel$dir <- mapply(function(f,q){x <- mf[[f]];x[is.na(x)] <- 0;r <- rank(x)
  if(q>=.05) return('No difference')
  if(mean(r[mf$truth==1])>mean(r[mf$truth==0])) 'Higher in pCR' else 'Higher in non-pCR'},sel$feature,sel$p_adj)
sel$label <- with(read.table(text=sel$feature,sep='_',col.names=c('m','k','c')),
  sprintf('%s+ %s, %s',sub('PDL1','PD-L1',m),ifelse(k=='areaRatio','fraction','proportion'),tolower(c)))
sel$label <- factor(sel$label,levels=sel$label[order(sel$nonzero_frequency)])
sel$dir <- factor(sel$dir,levels=c('Higher in pCR','Higher in non-pCR','No difference'))
write.csv(sel,file.path(OUT,'panel_D_metabolism_model_features.csv'),row.names=FALSE)

FEAT <- 'CD8_areaRatio_Stromal'
# F. Stromal CD8+: whole section vs metabolism ROI, per patient (Fig. 5e)
coh <- mf_all[mf_all$method %in% c('whole_section','metabolism'),c('sid','method','truth',FEAT)];names(coh)[4] <- 'cd8s'
coh$level <- factor(ifelse(coh$method=='whole_section','Whole section','Metabolism ROI'),levels=c('Whole section','Metabolism ROI'))
coh$response <- factor(ifelse(coh$truth==1,'pCR','non-pCR'),levels=c('non-pCR','pCR'))
write.csv(coh,file.path(OUT,'panel_F_stromal_cd8_cohort.csv'),row.names=FALSE)
