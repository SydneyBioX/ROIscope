suppressPackageStartupMessages({
  library(SeuratObject)
  library(Matrix)
  library(edgeR)
  library(limma)
  library(msigdbr)
  library(ggplot2)
  library(patchwork)
})

# Patient-level pseudobulk differential expression between pCR and non-pCR
# across the nine current Result 5 strategies, followed by DE-gene UpSet and
# rank-based Hallmark pathway analysis.

source("paths.R")
ROOT <- data_root
source("s2omics/s2omics_rois.R")   # rotated S2omics ROIs
SOURCE <- file.path(ROOT,"results_1_to_5","result5")
OUT <- file.path(SOURCE,"pcr_de_upset_pathways")
RAW <- file.path(ROOT,"impress","impress_analysis","impress_data","impress_raw")
IMPRESS <- file.path(ROOT,"impress","impress_lasso_analysis")
dir.create(OUT,recursive=TRUE,showWarnings=FALSE)

METHODS <- c("cell_adhesion","proliferation","metabolism","migration",
  "inflammation","immune","S2omics","Random","whole_section")
METHOD_LABEL <- c(cell_adhesion="Cell adhesion",proliferation="Proliferation",
  metabolism="Metabolism",migration="Migration",inflammation="Inflammation",
  immune="Immune",S2omics="S2omics",Random="Random",whole_section="Whole section")
MIN_CELLS <- 30L
FDR_CUTOFF <- 0.05
LFC_CUTOFF <- 0.5

auc <- new_names(read.csv(file.path(SOURCE,"auc_by_repeat.csv"),check.names=FALSE))
auc <- auc[auc$model=="All 24: LASSO" & auc$method%in%METHODS,]
auc_median <- aggregate(auc~method,auc,median)
METHOD_ORDER <- auc_median$method[order(auc_median$auc,decreasing=TRUE)]

rois <- new_names(read.csv(file.path(SOURCE,"current_core_and_s2omics_roi_coordinates.csv"),
  check.names=FALSE))
rois <- rois[rois$method%in%setdiff(METHODS,"whole_section"),]
clinical <- read.csv(file.path(IMPRESS,"cohort_meta.csv"),check.names=FALSE)
clinical$sid <- sprintf("HER2_%03d",as.integer(clinical[["Unique ID"]]))
clinical$response <- factor(ifelse(clinical$pCR==1,"pCR","non-pCR"),
  levels=c("non-pCR","pCR"))
response_map <- setNames(as.character(clinical$response),clinical$sid)

pb_file <- file.path(OUT,"current_nine_method_pseudobulk_counts.rds")
audit_file <- file.path(OUT,"current_nine_method_pseudobulk_audit.csv")

if(!file.exists(pb_file)) {
  rds <- list.files(file.path(RAW,"seurat_objects"),"_Seurat[.]rds$",full.names=TRUE)
  sid_rds <- sub("^.*(HER2_[0-9]+)_Seurat[.]rds$","\\1",basename(rds))
  keep <- sid_rds!="HER2_086" & sid_rds%in%names(response_map)
  rds <- rds[keep]
  sid_rds <- sid_rds[keep]
  ord <- order(sid_rds)
  rds <- rds[ord]
  sid_rds <- sid_rds[ord]

  pb_columns <- setNames(vector("list",length(METHODS)),METHODS)
  audit_rows <- list()
  audit_i <- 0L
  for(i in seq_along(rds)) {
    sid <- sid_rds[i]
    object <- readRDS(rds[i])
    counts <- GetAssayData(object,assay="RNA",layer="counts")
    counts <- counts[rownames(counts)!="cell-id",,drop=FALSE]
    metadata <- object@meta.data
    x_um <- metadata$x_centroid*1.253
    y_um <- metadata$y_centroid*1.253

    # Whole-slide pseudobulk.
    pb_columns$whole_section[[sid]] <- Matrix::rowSums(counts)
    audit_i <- audit_i+1L
    audit_rows[[audit_i]] <- data.frame(sid=sid,method="whole_section",
      response=response_map[[sid]],n_cells=ncol(counts),included=TRUE)

    for(method in setdiff(METHODS,"whole_section")) {
      rr <- rois[rois$sid==sid & rois$method==method,]
      if(nrow(rr)!=1L) {
        audit_i <- audit_i+1L
        audit_rows[[audit_i]] <- data.frame(sid=sid,method=method,
          response=response_map[[sid]],n_cells=NA_integer_,included=FALSE)
        next
      }
      half <- rr$box_um[1]/2
      inside <- if(method=="S2omics") in_s2_roi(x_um,y_um,"impress",sid) else
        abs(x_um-rr$X_Coord_um[1])<=half & abs(y_um-rr$Y_Coord_um[1])<=half
      n_inside <- sum(inside)
      included <- n_inside>=MIN_CELLS
      if(included) pb_columns[[method]][[sid]] <- Matrix::rowSums(counts[,inside,drop=FALSE])
      audit_i <- audit_i+1L
      audit_rows[[audit_i]] <- data.frame(sid=sid,method=method,
        response=response_map[[sid]],n_cells=n_inside,included=included)
    }
    rm(object,counts)
    gc(verbose=FALSE)
    message("Pseudobulk ",i,"/",length(rds),": ",sid)
  }

  pseudobulk <- lapply(pb_columns,function(z) {
    if(!length(z)) return(NULL)
    m <- do.call(cbind,z)
    colnames(m) <- names(z)
    storage.mode(m) <- "integer"
    m
  })
  saveRDS(pseudobulk,pb_file)
  write.csv(do.call(rbind,audit_rows),audit_file,row.names=FALSE)
}

pseudobulk <- new_names(readRDS(pb_file))
audit <- new_names(read.csv(audit_file,check.names=FALSE))

run_de <- function(method) {
  counts <- pseudobulk[[method]]
  response <- factor(response_map[colnames(counts)],levels=c("non-pCR","pCR"))
  keep_sample <- !is.na(response) & Matrix::colSums(counts)>0
  counts <- counts[,keep_sample,drop=FALSE]
  response <- droplevels(response[keep_sample])
  y <- DGEList(counts=counts,group=response)
  keep_gene <- filterByExpr(y,group=response)
  y <- y[keep_gene,,keep.lib.sizes=FALSE]
  y <- calcNormFactors(y,method="TMM")
  design <- model.matrix(~response)
  y <- estimateDisp(y,design,robust=TRUE)
  fit <- glmQLFit(y,design,robust=TRUE)
  test <- glmQLFTest(fit,coef="responsepCR")
  tab <- topTags(test,n=Inf,sort.by="none")$table
  tab$gene <- rownames(tab)
  tab$method <- method
  tab$method_label <- METHOD_LABEL[[method]]
  tab$n_non_pCR <- sum(response=="non-pCR")
  tab$n_pCR <- sum(response=="pCR")
  tab$significant <- tab$FDR<FDR_CUTOFF & abs(tab$logFC)>LFC_CUTOFF
  tab$direction <- ifelse(tab$logFC>0,"Higher in pCR","Higher in non-pCR")
  tab$signed_statistic <- sign(tab$logFC)*sqrt(tab$F)
  tab[,c("method","method_label","gene","logFC","logCPM","F","PValue","FDR",
    "signed_statistic","significant","direction","n_non_pCR","n_pCR")]
}

de_list <- setNames(lapply(METHODS,run_de),METHODS)
de_all <- do.call(rbind,de_list)
rownames(de_all) <- NULL
write.csv(de_all,file.path(OUT,"pcr_vs_nonpcr_edgeR_all_methods.csv"),row.names=FALSE)
write.csv(de_all[de_all$significant,],
  file.path(OUT,"pcr_vs_nonpcr_significant_gene_list.csv"),row.names=FALSE)
for(method in METHODS) write.csv(de_list[[method]],
  file.path(OUT,paste0("pcr_vs_nonpcr_",method,".csv")),row.names=FALSE)

de_summary <- do.call(rbind,lapply(METHODS,function(method) {
  z <- de_list[[method]]
  data.frame(method=method,method_label=METHOD_LABEL[[method]],
    n_non_pCR=z$n_non_pCR[1],n_pCR=z$n_pCR[1],n_tested=nrow(z),
    n_de=sum(z$significant),n_higher_pCR=sum(z$significant & z$logFC>0),
    n_higher_non_pCR=sum(z$significant & z$logFC<0))
}))
write.csv(de_summary,file.path(OUT,"pcr_vs_nonpcr_de_summary.csv"),row.names=FALSE)

# Custom UpSet display, avoiding an additional plotting dependency.
sig_genes <- sort(unique(de_all$gene[de_all$significant]))
membership <- if(length(sig_genes)) do.call(cbind,lapply(METHOD_ORDER,function(method)
  sig_genes%in%de_list[[method]]$gene[de_list[[method]]$significant])) else
  matrix(FALSE,0,length(METHOD_ORDER))
colnames(membership) <- METHOD_ORDER

if(length(sig_genes)) {
  pattern_key <- apply(membership,1,function(z) paste(as.integer(z),collapse=""))
  pattern_table <- sort(table(pattern_key),decreasing=TRUE)
  pattern_names <- names(pattern_table)
  pattern_data <- data.frame(pattern=seq_along(pattern_names),
    key=pattern_names,count=as.integer(pattern_table))
  pattern_data$pattern_f <- factor(pattern_data$pattern,levels=pattern_data$pattern)
  matrix_data <- do.call(rbind,lapply(seq_along(pattern_names),function(i) {
    bits <- as.integer(strsplit(pattern_names[i],"")[[1]])
    data.frame(pattern=i,method=METHOD_ORDER,member=bits==1)
  }))
  matrix_data$pattern_f <- factor(matrix_data$pattern,levels=pattern_data$pattern)
  matrix_data$method_label <- factor(METHOD_LABEL[matrix_data$method],
    levels=rev(METHOD_LABEL[METHOD_ORDER]))
  segment_data <- do.call(rbind,lapply(split(matrix_data,matrix_data$pattern),function(z) {
    zz <- z[z$member,]
    yy <- as.numeric(zz$method_label)
    yl <- levels(matrix_data$method_label)
    data.frame(pattern_f=zz$pattern_f[1],
      y=yl[min(yy)],yend=yl[max(yy)])
  }))
  upset_membership <- data.frame(gene=sig_genes,pattern=pattern_key)
  write.csv(upset_membership,file.path(OUT,"de_gene_upset_membership.csv"),row.names=FALSE)

  p_up_bar <- ggplot(pattern_data,aes(pattern_f,count))+
    geom_col(width=.72,fill="#333333")+
    geom_text(aes(label=count),vjust=-.35,size=3.8)+
    scale_y_continuous(expand=expansion(mult=c(0,.14)))+
    labs(tag="A",title="Which pCR-associated DE genes are shared across ROI strategies?",
    subtitle="DE: BH FDR < 0.05 and |log2 fold change| >= 0.5",
      x=NULL,y="Intersection size")+
    theme_classic(base_size=14)+theme(axis.text.x=element_blank(),axis.ticks.x=element_blank(),
      plot.title=element_text(face="bold",size=17),plot.tag=element_text(face="bold",size=22))
  p_up_matrix <- ggplot(matrix_data,aes(pattern_f,method_label))+
    geom_segment(data=segment_data,aes(x=pattern_f,xend=pattern_f,y=y,yend=yend),
      inherit.aes=FALSE,linewidth=.7,colour="grey35")+
    geom_point(aes(fill=member),shape=21,size=3.2,stroke=.4)+
    scale_fill_manual(values=c(`FALSE`="white",`TRUE`="#1B7837"),guide="none")+
    labs(x="DE-gene intersection",y=NULL)+
    theme_classic(base_size=13)+theme(axis.text.x=element_blank(),axis.ticks.x=element_blank())
  p_upset <- p_up_bar/p_up_matrix+plot_layout(heights=c(1.2,1))
} else {
  write.csv(data.frame(gene=character(),pattern=character()),
    file.path(OUT,"de_gene_upset_membership.csv"),row.names=FALSE)
  p_upset <- ggplot()+annotate("text",x=0,y=0,
    label="No genes met BH FDR < 0.05 and |log2 fold change| >= 0.5",
    size=6)+xlim(-1,1)+ylim(-1,1)+
    labs(tag="A",title="Which pCR-associated DE genes are shared across ROI strategies?")+
    theme_void(base_size=14)+theme(plot.title=element_text(face="bold",size=17),
      plot.tag=element_text(face="bold",size=22))
}

# Rank-based Hallmark enrichment. This uses all tested genes rather than only
# thresholded DE genes and is explicitly limited to genes in the targeted panel.
hallmark <- msigdbr(species="Homo sapiens",collection="H")
hallmark_sets <- split(hallmark$gene_symbol,hallmark$gs_name)
pathway_rows <- list()
path_i <- 0L
for(method in METHODS) {
  z <- de_list[[method]]
  stat <- setNames(z$signed_statistic,z$gene)
  index <- lapply(hallmark_sets,function(gs) which(names(stat)%in%gs))
  index <- index[lengths(index)>=3]
  cam <- cameraPR(statistic=stat,index=index,use.ranks=TRUE,sort=FALSE)
  cam$pathway <- rownames(cam)
  cam$method <- method
  cam$method_label <- METHOD_LABEL[[method]]
  cam$signed_score <- ifelse(cam$Direction=="Up",1,-1)*(-log10(pmax(cam$FDR,1e-300)))
  path_i <- path_i+1L
  pathway_rows[[path_i]] <- cam[,c("method","method_label","pathway","NGenes",
    "Direction","PValue","FDR","signed_score")]
}
pathway_all <- do.call(rbind,pathway_rows)
rownames(pathway_all) <- NULL
write.csv(pathway_all,file.path(OUT,"pcr_vs_nonpcr_hallmark_cameraPR.csv"),row.names=FALSE)

pathway_rank <- aggregate(FDR~pathway,pathway_all,min)
pathway_rank <- pathway_rank[order(pathway_rank$FDR),]
show_pathways <- head(pathway_rank$pathway,15)
path_plot <- pathway_all[pathway_all$pathway%in%show_pathways,]
path_plot$pathway_label <- gsub("^HALLMARK_","",path_plot$pathway)
path_plot$pathway_label <- gsub("_"," ",path_plot$pathway_label)
path_order <- pathway_rank$pathway[pathway_rank$pathway%in%show_pathways]
path_order <- gsub("_"," ",gsub("^HALLMARK_","",path_order))
path_plot$pathway_label <- factor(path_plot$pathway_label,levels=rev(path_order))
path_plot$method_label <- factor(path_plot$method_label,
  levels=METHOD_LABEL[METHOD_ORDER])
score_limit <- max(1,min(6,max(abs(path_plot$signed_score),na.rm=TRUE)))
p_pathway <- ggplot(path_plot,aes(method_label,pathway_label,fill=signed_score))+
  geom_tile(colour="white",linewidth=.5)+
  geom_point(data=path_plot[path_plot$FDR<.05,],shape=8,size=2.2,colour="black")+
  scale_fill_gradient2(low="#3B6FB6",mid="white",high="#B52432",
    midpoint=0,limits=c(-score_limit,score_limit),oob=scales::squish,
    name="Signed −log10(FDR)")+
  labs(tag="B",title="Which pathways differ between pCR and non-pCR?",
    subtitle="Rank-based Hallmark analysis within the targeted panel; red, higher in pCR; blue, higher in non-pCR; * FDR < 0.05",
    x=NULL,y=NULL)+
  theme_classic(base_size=13)+theme(axis.text.x=element_text(angle=35,hjust=1),
    axis.ticks=element_blank(),legend.position="top",
    plot.title=element_text(face="bold",size=17),plot.tag=element_text(face="bold",size=22))

figure <- wrap_elements(full=p_upset)/p_pathway+plot_layout(heights=c(1.12,1))+
  plot_annotation(title="pCR-associated transcriptional programs across ROI-selection strategies",
    theme=theme(plot.title=element_text(face="bold",size=21,hjust=.5)))
ggsave(file.path(OUT,"supp_result5_pcr_de.png"),figure,
  width=16,height=18,dpi=300,bg="white")
ggsave(file.path(OUT,"supp_result5_pcr_de.pdf"),figure,
  width=16,height=18,useDingbats=FALSE,bg="white")

cat("Saved DE, UpSet and pathway analysis in",OUT,"\n")
print(de_summary)
