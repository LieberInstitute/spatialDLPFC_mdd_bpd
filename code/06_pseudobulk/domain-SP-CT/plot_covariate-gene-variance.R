args <- commandArgs(trailingOnly=TRUE)
if (!length(args) %in% 2:3) stop("Usage: Rscript plot_covariate-gene-variance.R <filtered_intersection_pseudobulk> <helper_functions> [protected_covariates]")
options(device=function(...) grDevices::pdf(file=NULL,...))
suppressPackageStartupMessages({
    library(SingleCellExperiment)
    library(edgeR)
    library(scater)
    library(pheatmap)
    library(dplyr)
    library(ggplot2)
    library(gridExtra)
})
set.seed(123)
source(args[[2L]],local=TRUE)
protected_file <- if (length(args)==3L && !tolower(args[[3L]]) %in% c("","none","null")) args[[3L]] else NULL

## The filtered file contains combined se_pseudo plus separate Ast/Inb PCA objects.
input <- new.env()
load(args[[1L]],envir=input)
if (!all(c("se_ast","se_inb") %in% ls(input))) stop("The filtered Rdata must contain se_ast and se_inb with separate PCAs.")
seList <- list(Ast=input$se_ast,Inb=input$se_inb)
rm(input)
seList <- lapply(seList,function(se_pseudo) prepareCovariatePseudobulk(se_pseudo,"domain_sp",protected_file))


# APPLY THE SAMPLE-AND-SPATIAL-DOMAIN EXPRESSION FILTER FOR DIAGNOSTICS ONLY #

## Subset genes in memory for these diagnostics; retain saved logcounts and CT-specific PCA.

heatmapList <- list()
varianceList <- list()
for (annotation in names(seList)) {
    se_pseudo <- seList[[annotation]]
    keep.genes <- filterByExpr(se_pseudo,group=se_pseudo$sample_id) &
        filterByExpr(se_pseudo,group=colData(se_pseudo)[["domain_sp"]])
    cat("\n",annotation," genes retained for variance diagnostics:",sum(keep.genes),"of",nrow(se_pseudo),"\n")
    if (!any(keep.genes)) stop("No genes pass expression filtering for ",annotation)
    se_pseudo <- se_pseudo[keep.genes,]

    # CORRELATE GENE-LEVEL VARIANCE EXPLAINED BY EACH COVARIATE #

    variables <- intersect(c("sample_id","nobs","chrM_ratio","pc3","age","BMI","RIN","Smoking","PMI","slide","batch"),colnames(colData(se_pseudo)))
    var.m <- varianceExplained(se_pseudo,variables)
    cor.var.m <- suppressWarnings(cor(var.m,method="pearson"))
    cor.var.m[cor.var.m==1 & !is.na(cor.var.m)] <- NA
    ordered <- intersect(c("sample_id","slide","pc3","batch","nobs","age","Smoking","BMI","PMI","chrM_ratio","RIN"),variables)
    heatmapList[[annotation]] <- pheatmap(cor.var.m[ordered,ordered],angle_col=90,
        main=paste(annotation_labels[[annotation]],"gene var corr"),cluster_cols=FALSE,cluster_rows=FALSE,
        color=colorRampPalette(RColorBrewer::brewer.pal(7,"RdBu")[7:1])(100),na_col="grey50",
        breaks=seq(-1,1,length.out=101),silent=TRUE)$gtable

    # BIN THE VARIANCE EXPLAINED WITHIN EACH DOMAIN #

    covars <- intersect(c("nobs","chrM_ratio","pc3","age","RIN","BMI","Smoking","PMI"),variables)
    domain_names <- levels(droplevels(colData(se_pseudo)[["domain_sp"]]))
    varianceList[[annotation]] <- bind_rows(lapply(domain_names,function(domain) {
        tmp <- se_pseudo[,colData(se_pseudo)[["domain_sp"]]==domain]
        var.df <- as.data.frame(varianceExplained(tmp,covars))
        bind_rows(lapply(covars,function(covar) {
            data.frame(cluster=domain,covar=covar,variance=var.df[[covar]],annotation=annotation_labels[[annotation]])
        }))
    }))
}
pdf(file="Ast-Inb_covariate-selection_gene-level-variance_correlation.pdf",height=5,width=3)
grid.arrange(grobs=heatmapList,ncol=1)
dev.off()

df_both <- bind_rows(varianceList)
df_both$cluster <- factor(df_both$cluster,levels=c("L1","L2","L3.4","L5","L6","WM"),
                          labels=c("L1","L2","L3/4","L5","L6","WM"))
df_tally <- df_both %>%
    mutate(plot.me=cut(variance,breaks=c(0,1,5,10,25,50,100),include.lowest=TRUE),
           annotation=factor(annotation,levels=c("Ast-CT","Inb-CT")),
           covar=factor(covar,levels=c("pc3","nobs","chrM_ratio","age","BMI","PMI","RIN","Smoking"))) %>%
    filter(!is.na(plot.me)) %>% group_by(plot.me,annotation,cluster,covar) %>% tally()
p1 <- ggplot(df_tally,aes(x=cluster,y=n,fill=plot.me))+
    geom_bar(stat="identity",position="stack",color="black",linewidth=.1)+
    scale_fill_brewer("% gene\nvar. (bin)",palette="Greys")+
    facet_grid(cols=vars(annotation),rows=vars(covar),scales="free_x",space="free_x")+
    theme_bw()+theme(text=element_text(size=6))
pdf(file="Ast-Inb_covariate-selection_gene-level-variance_binned-by-domain.pdf",height=5,width=3)
print(p1)
dev.off()

cat("\nReproducibility information:\n\n")
print(sessioninfo::session_info(info=c("platform","packages","external")))
