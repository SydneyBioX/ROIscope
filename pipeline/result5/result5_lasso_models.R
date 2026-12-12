suppressPackageStartupMessages({
  library(SeuratObject)
  library(Matrix)
  library(glmnet)
  library(pROC)
  library(ggplot2)
  library(patchwork)
})

source("paths.R")
ROOT <- data_root
OUT <- file.path(ROOT, "results_1_to_5", "result5")
FINAL5 <- file.path(OUT, "source_current_core")
RAW <- file.path(ROOT, "impress", "impress_analysis", "impress_data", "impress_raw")
IMPRESS <- file.path(ROOT, "impress", "impress_lasso_analysis")
dir.create(OUT, recursive = TRUE, showWarnings = FALSE)
source("s2omics/s2omics_rois.R")   # rotated S2omics ROIs (in_s2_roi, s2_roi_path)

N_REPEATS <- suppressWarnings(as.integer(Sys.getenv("RESULT5_REPEATS", "50")))
TOP_K <- 5L
METHODS <- c("proliferation", "immune", "migration", "cell_adhesion",
  "inflammation", "metabolism", "D+Imol", "D+Bmol", "S2omics", "whole_section", "Random")
METHOD_LABEL <- c(proliferation="Proliferation", immune="Immune", migration="Migration",
  cell_adhesion="Cell adhesion", inflammation="Inflammation", metabolism="Metabolism",
  `D+Imol`="D + Imol", `D+Bmol`="D + Bmol", S2omics="S2omics", whole_section="Whole section", Random="Random")
PATH_METHODS <- c("cell_adhesion", "proliferation", "metabolism", "migration", "inflammation", "immune")
PATH_LABEL <- c(cell_adhesion="Cell adhesion", proliferation="Proliferation", metabolism="Metabolism",
  migration="Migration", inflammation="Inflammation", immune="Immune")
PATH_COLOUR <- c(cell_adhesion="#7B3294", proliferation="#C51B7D", metabolism="#E66101",
  migration="#FDB863", inflammation="#1B9E77", immune="#2166AC", S2omics="#4D4D4D")

rois <- new_names(read.csv(file.path(FINAL5, "current_core_roi_coordinates.csv"), check.names=FALSE))
# S2omics: the first ROI S2omics returned, with its centre and angle, resized to 1 x 1 mm (s2omics_rotated/).
s2_source <- S2_ROTATED[S2_ROTATED$dataset == "impress", ]
s2_rois <- data.frame(
  sid=s2_source$sample_id, method="S2omics",
  X_Coord_um=s2_source$cx_um, Y_Coord_um=s2_source$cy_um,
  box_um=1000, tissue_coverage=NA_real_, n_cells_grid=NA_real_,
  selection_rule=sprintf("S2omics ROI as returned (rotated %.0f deg), 1 x 1 mm", s2_source$tilt_deg)
)
rois_all <- rbind(rois[,names(s2_rois)], s2_rois)
write.csv(rois_all, file.path(OUT,"current_core_and_s2omics_roi_coordinates.csv"), row.names=FALSE)

# Add S2omics marker features to the current-core feature table.
current_features <- new_names(read.csv(file.path(FINAL5,"current_core_24_feature_model_input.csv"),check.names=FALSE))
s2_feature_file <- file.path(OUT,"s2omics_24_feature_model_input.csv")
thresholds <- readRDS(file.path(ROOT,"results_1_to_5","result5","source_current_core",
  "impress_global_marker_thresholds.rds"))
MARKERS <- list(CD8=c("CD8A","CD8B"),CD163="CD163",PDL1="CD274",MKI67="MKI67")
DENOM <- c("CD8A","CD8B","CD163","CD274","MKI67")
COMPARTMENTS <- c("Malignant","Stromal","Immune")
map_compartment <- function(x) ifelse(x=="ECM1+ Malignant","Malignant",
  ifelse(x %in% c("ACTA2+ Myoepi","Firoblast","Fibroblast","VWF+ Endothelial"),"Stromal",
    ifelse(x %in% c("B Cells","CD4 T","IRF7+ DC","Macrophage","Plasma"),"Immune",NA_character_)))
marker_features <- function(pos,denom,compartment,inside) {
  out <- list(); ct <- compartment[inside]
  for(marker in names(MARKERS)) {
    p <- pos[[marker]][inside]; immune_positive <- (pos[[marker]]|denom)[inside]
    n_all <- sum(p,na.rm=TRUE)
    for(comp in COMPARTMENTS) {
      use <- ct==comp & !is.na(ct); n <- sum(use); np <- sum(p[use]); ni <- sum(immune_positive[use])
      out[[paste0(marker,"_areaRatio_",comp)]] <- if(n>0) np/n else NA_real_
      out[[paste0(marker,"_purity_",comp)]] <- if(ni>0) np/ni else NA_real_
      out[[paste0(marker,"_prop_",comp)]] <- if(n_all>0) np/n_all else 0
    }
  }
  out
}
if(!file.exists(s2_feature_file)) {
  clinical <- read.csv(file.path(IMPRESS,"cohort_meta.csv"),check.names=FALSE)
  clinical$sid <- sprintf("HER2_%03d",as.integer(clinical[["Unique ID"]]))
  truth <- setNames(clinical$pCR,clinical$sid)
  rds <- list.files(file.path(RAW,"seurat_objects"),"_Seurat[.]rds$",full.names=TRUE)
  sid_rds <- sub("^.*(HER2_[0-9]+)_Seurat[.]rds$","\\1",basename(rds))
  keep <- sid_rds!="HER2_086"; rds<-rds[keep]; sid_rds<-sid_rds[keep]
  rows <- list()
  for(i in seq_along(rds)) {
    sid <- sid_rds[i]; rr <- s2_rois[s2_rois$sid==sid,]
    if(nrow(rr)!=1L) next
    o<-readRDS(rds[i]); md<-o@meta.data
    counts<-GetAssayData(o,assay="RNA",layer="counts"); counts<-counts[rownames(counts)!="cell-id",,drop=FALSE]
    lib<-Matrix::colSums(counts)
    expr<-matrix(0,ncol(counts),length(DENOM),dimnames=list(colnames(counts),DENOM))
    have<-intersect(DENOM,rownames(counts))
    expr[,have]<-t(log1p(sweep(as.matrix(counts[have,,drop=FALSE]),2,lib/1e4,"/")))
    pos<-lapply(MARKERS,function(gs) Reduce(`|`,lapply(gs,function(g) expr[,g]>=thresholds[[g]])))
    denom<-Reduce(`|`,lapply(DENOM,function(g) expr[,g]>=thresholds[[g]]))
    inside<-in_s2_roi(md$x_centroid*1.253,md$y_centroid*1.253,"impress",sid)
    # features for every S2omics ROI as returned; ROIs without cells are dropped below
    f<-marker_features(pos,denom,map_compartment(md$cell_type),inside)
    rows[[length(rows)+1L]]<-data.frame(sid=sid,method="S2omics",truth=truth[[sid]],n_cells=sum(inside),
      as.data.frame(f,check.names=FALSE),check.names=FALSE)
    rm(o,counts,expr); gc(verbose=FALSE)
    message("S2omics features ",i,"/",length(rds),": ",sid)
  }
  write.csv(do.call(rbind,rows),s2_feature_file,row.names=FALSE)
}
s2_features<-new_names(read.csv(s2_feature_file,check.names=FALSE))
s2_features<-s2_features[s2_features$n_cells>0,]   # S2omics ROIs without cells (HER2_062, HER2_119, HER2_124) are left out: S2omics, 58 patients
model_features<-rbind(current_features,s2_features[,names(current_features)])
write.csv(model_features,file.path(OUT,"all_method_24_feature_model_input.csv"),row.names=FALSE)

# Nested leave-one-patient-out LASSO with feature-selection tracking.
candidate_features<-grep("_(areaRatio|prop)_",names(model_features),value=TRUE)
lambda_grid<-10^seq(-3,1,length.out=30)
weights_balanced<-function(y){tab<-table(y);as.numeric(length(y)/(2*tab[as.character(y)]))}
make_folds<-function(y,k,seed){set.seed(seed);f<-integer(length(y));for(v in sort(unique(y))){z<-sample(which(y==v));f[z]<-rep(seq_len(k),length.out=length(z))};f}
fit_scaler<-function(x){s<-apply(x,2,sd);s[!is.finite(s)|s==0]<-1;list(mean=colMeans(x),sd=s)}
apply_scaler<-function(x,s)sweep(sweep(x,2,s$mean,"-"),2,s$sd,"/")
auc_value<-function(y,p)as.numeric(pROC::auc(pROC::roc(y,p,levels=c(0,1),direction="<",quiet=TRUE)))
tune_lambda<-function(x,y,seed,fold=NULL){
  if(is.null(fold))fold<-make_folds(y,5L,seed);pred<-matrix(NA_real_,nrow(x),length(lambda_grid))
  for(f in seq_len(max(fold))){tr<-which(fold!=f);va<-which(fold==f);sc<-fit_scaler(x[tr,,drop=FALSE])
    fit<-glmnet(apply_scaler(x[tr,,drop=FALSE],sc),y[tr],family="binomial",alpha=1,lambda=lambda_grid,
      weights=weights_balanced(y[tr]),standardize=FALSE)
    pred[va,]<-predict(fit,apply_scaler(x[va,,drop=FALSE],sc),s=lambda_grid,type="response")}
  score<-vapply(seq_along(lambda_grid),function(j)auc_value(y,pred[,j]),numeric(1));best<-which(score==max(score,na.rm=TRUE))
  list(lambda=max(lambda_grid[best]),fold=fold)
}
select_top<-function(x,y,lambda,fold){
  sel<-mag<-matrix(0,max(fold),ncol(x),dimnames=list(NULL,colnames(x)))
  for(f in seq_len(max(fold))){tr<-which(fold!=f);sc<-fit_scaler(x[tr,,drop=FALSE]);fit<-glmnet(
    apply_scaler(x[tr,,drop=FALSE],sc),y[tr],family="binomial",alpha=1,lambda=lambda,
    weights=weights_balanced(y[tr]),standardize=FALSE);b<-as.numeric(coef(fit,s=lambda))[-1];sel[f,]<-abs(b)>1e-8;mag[f,]<-abs(b)}
  freq<-colMeans(sel);magnitude<-colMeans(mag);marginal<-vapply(seq_len(ncol(x)),function(j){z<-suppressWarnings(abs(cor(x[,j],y)));ifelse(is.finite(z),z,0)},numeric(1))
  variable<-apply(x,2,function(z)is.finite(sd(z))&&sd(z)>1e-12);can<-which(variable)
  ranked<-can[order(-freq[can],-magnitude[can],-marginal[can],colnames(x)[can])]
  colnames(x)[head(ranked,TOP_K)]
}
fit_predict<-function(xtr,ytr,xte,lambda){sc<-fit_scaler(xtr);fit<-glmnet(apply_scaler(xtr,sc),ytr,
  family="binomial",alpha=1,lambda=lambda,weights=weights_balanced(ytr),standardize=FALSE)
  as.numeric(predict(fit,apply_scaler(xte,sc),s=lambda,type="response"))}
run_method<-function(method){
  cache<-file.path(OUT,paste0("checkpoint_",gsub("[^A-Za-z0-9]","_",method),".rds"))
  if(file.exists(cache)){z<-lapply(readRDS(cache),new_names);if(max(z$auc$repeat_id)>=N_REPEATS)return(z)}
  d<-model_features[model_features$method==method,];d<-d[order(d$sid),]
  prop<-grep("_prop_",candidate_features,value=TRUE);d[prop]<-lapply(d[prop],function(z)replace(z,is.na(z),0))
  # An area ratio is undefined (0/0) when the ROI has no cells of that compartment; score it 0 (no marker-positive
  # cells there) so every patient is kept and all strategies are evaluated on the same cohort.
  area<-grep("_areaRatio_",candidate_features,value=TRUE);d[area]<-lapply(d[area],function(z)replace(z,is.na(z),0))
  d<-d[complete.cases(d[,c("truth",candidate_features)]),]
  x<-as.matrix(d[,candidate_features]);storage.mode(x)<-"double";y<-as.integer(d$truth)
  auc_rows<-pred_rows<-selection_rows<-list()
  for(r in seq_len(N_REPEATS)){
    pred<-matrix(NA_real_,nrow(x),2,dimnames=list(NULL,c("All 24: LASSO","Nested top 5: LASSO")))
    selected_repeat<-list()
    for(test in seq_len(nrow(x))){tr<-setdiff(seq_len(nrow(x)),test);seed<-r*10000L+test
      tuned<-tune_lambda(x[tr,,drop=FALSE],y[tr],seed);chosen<-select_top(x[tr,,drop=FALSE],y[tr],tuned$lambda,tuned$fold)
      pred[test,1]<-fit_predict(x[tr,,drop=FALSE],y[tr],x[test,,drop=FALSE],tuned$lambda)
      tuned_top<-tune_lambda(x[tr,chosen,drop=FALSE],y[tr],seed+300000L)
      pred[test,2]<-fit_predict(x[tr,chosen,drop=FALSE],y[tr],x[test,chosen,drop=FALSE],tuned_top$lambda)
      selected_repeat[[test]]<-data.frame(method=method,repeat_id=r,held_out_sid=d$sid[test],feature=chosen)
    }
    auc_rows[[r]]<-data.frame(method=method,repeat_id=r,n=length(y),model=colnames(pred),
      auc=vapply(colnames(pred),function(m)auc_value(y,pred[,m]),numeric(1)))
    pred_rows[[r]]<-do.call(rbind,lapply(colnames(pred),function(m)data.frame(method=method,repeat_id=r,
      sid=d$sid,truth=y,model=m,probability=pred[,m])))
    selection_rows[[r]]<-do.call(rbind,selected_repeat)
    result<-list(auc=do.call(rbind,auc_rows),prediction=do.call(rbind,pred_rows),selection=do.call(rbind,selection_rows))
    saveRDS(result,cache);message(method," repeat ",r,"/",N_REPEATS)
  }
  result
}
results<-setNames(parallel::mclapply(METHODS,run_method,mc.cores=min(4L,length(METHODS))),METHODS)
auc_data<-do.call(rbind,lapply(results,`[[`,"auc"));pred_data<-do.call(rbind,lapply(results,`[[`,"prediction"))
selection_events<-do.call(rbind,lapply(results,`[[`,"selection"))
selection_frequency<-aggregate(held_out_sid~method+feature,selection_events,length)
names(selection_frequency)[3]<-"selected_count"
selection_frequency$opportunities<-vapply(selection_frequency$method,function(m)sum(selection_events$method==m)/TOP_K,numeric(1))
selection_frequency$selection_frequency<-selection_frequency$selected_count/selection_frequency$opportunities
write.csv(auc_data,file.path(OUT,"auc_by_repeat.csv"),row.names=FALSE)
write.csv(pred_data,file.path(OUT,"oof_predictions.csv"),row.names=FALSE)
write.csv(selection_frequency,file.path(OUT,"selection_frequency.csv"),row.names=FALSE)

# The ablation, patient-classifiability table and the legacy multi-panel figure below are not used by the
# current Result 5 figure; run them only when RESULT5_EXTRAS=true.
if (!identical(tolower(Sys.getenv("RESULT5_EXTRAS")), "true")) {
  message("Saved auc_by_repeat.csv and oof_predictions.csv; skipping extras (set RESULT5_EXTRAS=true to run them)")
  quit(save="no")
}

# Feature-group ablation. Each reduced model is tuned and evaluated inside the
# same patient-held-out loop as the full model. The complete-case cohort and
# repeat-specific seeds are held constant within each ROI method.
ABLATION_GROUPS <- c("Immune", "Stromal", "Malignant")
run_ablation <- function(method) {
  cache <- file.path(OUT,paste0("ablation_checkpoint_",gsub("[^A-Za-z0-9]","_",method),".rds"))
  if(file.exists(cache)) {
    prior <- new_names(readRDS(cache))
    if(max(prior$repeat_id) >= N_REPEATS) return(prior)
  }
  d<-model_features[model_features$method==method,];d<-d[order(d$sid),]
  prop<-grep("_prop_",candidate_features,value=TRUE);d[prop]<-lapply(d[prop],function(z)replace(z,is.na(z),0))
  # An area ratio is undefined (0/0) when the ROI has no cells of that compartment; score it 0 (no marker-positive
  # cells there) so every patient is kept and all strategies are evaluated on the same cohort.
  area<-grep("_areaRatio_",candidate_features,value=TRUE);d[area]<-lapply(d[area],function(z)replace(z,is.na(z),0))
  d<-d[complete.cases(d[,c("truth",candidate_features)]),]
  x_all<-as.matrix(d[,candidate_features]);storage.mode(x_all)<-"double";y<-as.integer(d$truth)
  rows<-list(); k<-0L
  for(r in seq_len(N_REPEATS)) for(group in ABLATION_GROUPS) {
    retained <- candidate_features[!endsWith(candidate_features,paste0("_",group))]
    x <- x_all[,retained,drop=FALSE]; probability <- rep(NA_real_,nrow(x))
    for(test in seq_len(nrow(x))) {
      train<-setdiff(seq_len(nrow(x)),test);seed<-r*10000L+test
      tuned<-tune_lambda(x[train,,drop=FALSE],y[train],seed)
      probability[test]<-fit_predict(x[train,,drop=FALSE],y[train],x[test,,drop=FALSE],tuned$lambda)
    }
    k<-k+1L;rows[[k]]<-data.frame(method=method,repeat_id=r,n=length(y),
      removed_group=group,auc=auc_value(y,probability))
    if(r%%5L==0L && group==tail(ABLATION_GROUPS,1)) message(method," ablation repeat ",r,"/",N_REPEATS)
  }
  result<-do.call(rbind,rows);saveRDS(result,cache);result
}
ablation_reduced<-do.call(rbind,parallel::mclapply(METHODS,run_ablation,
  mc.cores=min(4L,length(METHODS))))
full_auc<-auc_data[auc_data$model=="All 24: LASSO",c("method","repeat_id","n","auc")]
names(full_auc)[4]<-"full_auc"
ablation_data<-merge(ablation_reduced,full_auc,by=c("method","repeat_id","n"),all.x=TRUE)
ablation_data$delta_auc<-ablation_data$auc-ablation_data$full_auc
write.csv(ablation_data,file.path(OUT,"feature_group_ablation_auc.csv"),row.names=FALSE)
ablation_summary<-do.call(rbind,lapply(split(ablation_data,
  interaction(ablation_data$method,ablation_data$removed_group,drop=TRUE)),function(z)data.frame(
    method=z$method[1],removed_group=z$removed_group[1],n=z$n[1],
    full_auc=median(z$full_auc),ablated_auc=median(z$auc),
    delta_auc=median(z$delta_auc),delta_q25=quantile(z$delta_auc,.25),delta_q75=quantile(z$delta_auc,.75))))
write.csv(ablation_summary,file.path(OUT,"feature_group_ablation_summary.csv"),row.names=FALSE)

# Patient classifiability from the nested top-five models.
pc<-pred_data[pred_data$model=="Nested top 5: LASSO",]
pc$correct<-as.integer((pc$probability>=.5)==pc$truth)
pc<-aggregate(correct~sid+truth+method,pc,mean);pc$percent_correct<-100*pc$correct
pc$response<-factor(ifelse(pc$truth==1,"pCR","non-pCR"),levels=c("non-pCR","pCR"))
patient_order<-aggregate(percent_correct~sid+response,pc,mean)
patient_order<-do.call(rbind,lapply(split(patient_order,patient_order$response),function(z)z[order(-z$percent_correct,z$sid),]))
pc$sid<-factor(pc$sid,levels=patient_order$sid);pc$method<-factor(pc$method,levels=rev(METHODS))
write.csv(pc,file.path(OUT,"patient_classifiability.csv"),row.names=FALSE)

theme_old<-theme_bw(base_size=13)+theme(panel.grid.major=element_line(colour="grey90",linewidth=.35),
  panel.grid.minor=element_blank(),axis.text=element_text(colour="black"),plot.tag=element_text(face="bold",size=20),
  plot.margin=margin(8,10,8,10),strip.background=element_blank(),strip.text=element_text(size=13))

# A. Whole-section spatial maps with current pathway ROIs and S2omics.
example_ids<-c("HER2_105","HER2_117")
rds_all<-list.files(file.path(RAW,"seurat_objects"),"_Seurat[.]rds$",full.names=TRUE)
sid_all<-sub("^.*(HER2_[0-9]+)_Seurat[.]rds$","\\1",basename(rds_all))
spatial<-do.call(rbind,lapply(example_ids,function(sid){md<-readRDS(rds_all[match(sid,sid_all)])@meta.data
  data.frame(sid=sid,x=md$x_centroid*1.253,y=md$y_centroid*1.253)}))
example_rois<-rois_all[rois_all$sid%in%example_ids & rois_all$method%in%c(PATH_METHODS,"S2omics"),]
example_rois$xmin<-example_rois$X_Coord_um-example_rois$box_um/2;example_rois$xmax<-example_rois$X_Coord_um+example_rois$box_um/2
example_rois$ymin<-example_rois$Y_Coord_um-example_rois$box_um/2;example_rois$ymax<-example_rois$Y_Coord_um+example_rois$box_um/2
s2_paths<-do.call(rbind,lapply(example_ids,function(sid)transform(s2_roi_path("impress",sid),sid=sid,method="S2omics")))
p_a<-ggplot(spatial,aes(x,y))+geom_point(colour="#B89AA8",size=.055,alpha=.35)+
  geom_rect(data=example_rois[example_rois$method!="S2omics",],aes(xmin=xmin,xmax=xmax,ymin=ymin,ymax=ymax,colour=method),inherit.aes=FALSE,
    fill=NA,linewidth=1.05)+geom_path(data=s2_paths,aes(x,y,colour=method),inherit.aes=FALSE,linewidth=1.05)+facet_wrap(~sid,nrow=1,scales="free")+
  scale_colour_manual(values=PATH_COLOUR,labels=c(PATH_LABEL,S2omics="S2omics"),name=NULL)+
  labs(tag="A",x=NULL,y=NULL)+theme_void(base_size=13)+theme(strip.text=element_text(face="bold",size=15),
    aspect.ratio=1,legend.position="top",legend.text=element_text(size=12),
    plot.tag=element_text(face="bold",size=20))+
  guides(colour=guide_legend(nrow=1,override.aes=list(linewidth=2.2)))

# B. Zoomed cellular maps in the exact selected fields.
zoom_methods<-c(PATH_METHODS,"S2omics")
zoom_points<-do.call(rbind,lapply(example_ids,function(sid){z<-spatial[spatial$sid==sid,]
  do.call(rbind,lapply(zoom_methods,function(m){rr<-example_rois[example_rois$sid==sid&example_rois$method==m,]
    if(nrow(rr)!=1)return(NULL);inside<-if(m=="S2omics")in_s2_roi(z$x,z$y,"impress",sid) else abs(z$x-rr$X_Coord_um)<=500&abs(z$y-rr$Y_Coord_um)<=500
    data.frame(sid=sid,method=m,x=z$x[inside]-rr$X_Coord_um,y=z$y[inside]-rr$Y_Coord_um)}))}))
zoom_points$method<-factor(zoom_points$method,levels=zoom_methods,labels=c(unname(PATH_LABEL[PATH_METHODS]),"S2omics"))
p_b<-ggplot(zoom_points,aes(x,y))+geom_point(colour="#5A4750",size=.16,alpha=.65)+
  facet_grid(sid~method)+coord_fixed(xlim=c(-500,500),ylim=c(500,-500),expand=FALSE)+
  labs(tag="B",x=NULL,y=NULL)+theme_void(base_size=13)+theme(strip.text=element_text(size=12),
    panel.border=element_rect(colour="grey30",fill=NA,linewidth=.7),panel.spacing=unit(3,"pt"),
    plot.tag=element_text(face="bold",size=20))

# C. Target pathway activity in each current pathway-directed ROI.
score_rows<-list()
for(sid in example_ids){md<-readRDS(rds_all[match(sid,sid_all)])@meta.data
  pw<-read.csv(file.path(RAW,"pathway_scores",paste0(sid,".csv")),row.names=1,check.names=FALSE)
  common<-intersect(rownames(md),rownames(pw));md<-md[common,];pw<-pw[common,,drop=FALSE]
  for(m in PATH_METHODS){rr<-example_rois[example_rois$sid==sid&example_rois$method==m,]
    inside<-abs(md$x_centroid*1.253-rr$X_Coord_um)<=500&abs(md$y_centroid*1.253-rr$Y_Coord_um)<=500
    score_rows[[length(score_rows)+1L]]<-data.frame(sid=sid,method=m,x=md$x_centroid[inside]*1.253-rr$X_Coord_um,
      y=md$y_centroid[inside]*1.253-rr$Y_Coord_um,activity=pw[inside,m])}}
score<-do.call(rbind,score_rows);score$normalized<-ave(score$activity,score$method,FUN=function(x){q<-quantile(x,c(.01,.99),na.rm=TRUE);pmin(pmax((x-q[1])/diff(q),0),1)})
score$method<-factor(score$method,levels=PATH_METHODS,labels=unname(PATH_LABEL[PATH_METHODS]))
p_c<-ggplot(score,aes(x,y,colour=normalized))+geom_point(size=.48,alpha=.9)+facet_grid(sid~method)+
  coord_fixed(xlim=c(-500,500),ylim=c(500,-500),expand=FALSE)+scale_colour_viridis_c(option="C",limits=c(0,1),
    name="Normalized pathway activity")+labs(tag="C",x=NULL,y=NULL)+theme_void(base_size=13)+
  theme(strip.text=element_text(size=12),legend.position="right",panel.spacing=unit(3,"pt"),
    plot.tag=element_text(face="bold",size=20))

# D. Held-out AUC boxplots using all 24 prespecified features only.
auc_panel<-auc_data[auc_data$model=="All 24: LASSO",]
auc_panel$method<-factor(auc_panel$method,levels=METHODS)
p_d<-ggplot(auc_panel,aes(method,auc))+
  geom_hline(yintercept=.5,linetype=2,colour="grey45")+
  geom_boxplot(width=.54,outlier.shape=NA,linewidth=.7,fill="#6B7C93",colour="#303A46")+
  geom_jitter(width=.07,height=0,size=.75,alpha=.28,colour="#303A46")+
  scale_x_discrete(labels=METHOD_LABEL)+coord_cartesian(ylim=c(.15,.9))+
  labs(tag="D",x=NULL,y="Held-out AUC (all 24 features)")+
  theme_old+theme(axis.text.x=element_text(angle=30,hjust=1),legend.position="none")

# E. Correctly classified patients across repeats.
p_e<-ggplot(pc,aes(sid,method,fill=percent_correct))+geom_tile(colour="white",linewidth=.3)+
  facet_grid(.~response,scales="free_x",space="free_x")+
  scale_y_discrete(labels=METHOD_LABEL)+scale_fill_gradient(low="#FFFFE5",high="#006837",limits=c(0,100),
    name="Correctly classified across repeated models (%)")+
  labs(tag="E",x=NULL,y=NULL)+theme_old+theme(axis.text.x=element_text(angle=90,hjust=1,vjust=.5,size=6.5),
    panel.grid=element_blank(),legend.position="right")

# F. Median change in held-out AUC after compartment-feature ablation.
ablation_summary$method<-factor(ablation_summary$method,levels=rev(METHODS))
ablation_summary$removed_group<-factor(ablation_summary$removed_group,
  levels=ABLATION_GROUPS,labels=paste("Remove",tolower(ABLATION_GROUPS)))
ablation_colours<-c("Remove immune"="#2166AC","Remove stromal"="#1B9E77","Remove malignant"="#D95F02")
p_f<-ggplot(ablation_summary,aes(y=method))+
  geom_vline(xintercept=0,linetype=2,colour="grey50",linewidth=.65)+
  geom_point(aes(x=delta_auc,colour=removed_group),size=3.5)+
  geom_text(aes(x=delta_auc,label=sprintf("%+.02f",delta_auc),colour=removed_group),
    hjust=ifelse(ablation_summary$delta_auc>=0,-.28,1.28),size=3.1,show.legend=FALSE)+
  facet_wrap(~removed_group,nrow=1)+scale_y_discrete(labels=METHOD_LABEL)+
  scale_colour_manual(values=ablation_colours,guide="none")+
  coord_cartesian(xlim=c(-.18,.11),clip="off")+
  labs(tag="F",x="Change in patient-held-out AUC after feature-group removal",y=NULL,
    caption="Negative values indicate lower performance after removing the feature group")+
  theme_old+theme(panel.grid.minor=element_blank(),panel.grid.major.y=element_blank(),
    strip.text=element_text(face="bold"),plot.caption=element_text(hjust=0,size=10))

figure<-wrap_elements(full=p_a)/wrap_elements(full=p_b)/wrap_elements(full=p_c)/
  wrap_elements(full=p_d)/wrap_elements(full=p_e)/wrap_elements(full=p_f)+
  plot_layout(heights=c(1.18,.82,.90,.92,.88,1.02))&
  theme(plot.margin=margin(8,10,8,10))
ggsave(file.path(OUT,"result5_lasso_models_legacy.png"),figure,width=15.5,height=35.2,dpi=300,bg="white",limitsize=FALSE)
ggsave(file.path(OUT,"result5_lasso_models_legacy.pdf"),figure,width=15.5,height=35.2,device=pdf,bg="white",
  useDingbats=FALSE,limitsize=FALSE)
cat("Saved result5_lasso_models_legacy.png/pdf\n")
