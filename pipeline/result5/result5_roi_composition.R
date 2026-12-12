# Cell-type composition of every strategy's ROI (6 pathways, Random, S2omics) and of the whole section, all 61 sections.
suppressPackageStartupMessages(library(SeuratObject))
source("paths.R")
ROOT <- data_root
BASE <- file.path(ROOT,'results_1_to_5/result5')
source("s2omics/s2omics_rois.R")   # rotated S2omics ROIs
OUT <- file.path(BASE,'panel_A_options')
rois <- new_names(read.csv(file.path(BASE,'current_core_and_s2omics_roi_coordinates.csv')))
rois <- rois[rois$method %in% c('proliferation','immune','migration','cell_adhesion','inflammation','metabolism','Random','S2omics'),]
files <- list.files(file.path(ROOT,'impress/impress_analysis/impress_data/impress_raw/seurat_objects'),'_Seurat[.]rds$',full.names=TRUE)
ids <- sub('^.*(HER2_[0-9]+)_Seurat[.]rds$','\\1',basename(files))
TYPES <- c('ECM1+ Malignant','ACTA2+ Myoepi','Fibroblast','VWF+ Endothelial','Macrophage','CD4 T','IRF7+ DC','Plasma','B Cells','Unassigned')
sids <- sort(unique(rois$sid[rois$method=='metabolism']))
rows <- lapply(sids,function(sid){md <- readRDS(files[match(sid,ids)])@meta.data
  ct <- as.character(md$cell_type);ct[ct=='Firoblast'] <- 'Fibroblast';ct[is.na(ct)|ct=='unassigned'] <- 'Unassigned'
  x <- md$x_centroid*1.253;y <- md$y_centroid*1.253;ok <- is.finite(x)&is.finite(y)
  comp <- function(sel)as.numeric(table(factor(ct[sel],levels=TYPES)))/sum(sel)
  out <- list(data.frame(sid=sid,method='whole_section',n_cells=sum(ok),t(setNames(comp(ok),TYPES)),check.names=FALSE))
  for(k in which(rois$sid==sid)){r <- rois[k,];ins <- ok & (if(r$method=='S2omics') in_s2_roi(x,y,'impress',sid) else abs(x-r$X_Coord_um)<=500 & abs(y-r$Y_Coord_um)<=500)
    if(sum(ins)>0)out[[length(out)+1L]] <- data.frame(sid=sid,method=r$method,n_cells=sum(ins),t(setNames(comp(ins),TYPES)),check.names=FALSE)}
  message(sid);gc(verbose=FALSE);do.call(rbind,out)})
write.csv(do.call(rbind,rows),file.path(OUT,'roi_celltype_composition_all_strategies.csv'),row.names=FALSE)
message('Saved')
