args <- commandArgs(trailingOnly=TRUE)
if (!length(args) %in% 3:4) stop("Usage: Rscript plot_covariate-collinearity.R <domain_sp_pseudobulk> <domain_ct_pseudobulk> <helper_functions> [protected_covariates]")
options(device=function(...) grDevices::pdf(file=NULL,...))
suppressPackageStartupMessages({
    library(SingleCellExperiment)
    library(pheatmap)
    library(gridExtra)
})
source(args[[3L]],local=TRUE)
protected_file <- if (length(args)==4L) args[[4L]] else NULL
pseudobulk_files <- setNames(args[1:2],c("domain_sp","domain_ct"))
seList <- lapply(names(pseudobulk_files),function(annotation) loadCovariatePseudobulk(pseudobulk_files[[annotation]],annotation,protected_file))
names(seList) <- names(pseudobulk_files)


# DONOR-LEVEL, PSEUDOBULK-QC, AND FINAL COVARIATE CORRELATIONS #

corList <- lapply(names(seList),function(annotation) {
    cdata <- as.data.frame(colData(seList[[annotation]]))
    donor_vars <- intersect(c("age","RIN","BMI","PMI"),colnames(cdata))
    final_vars <- intersect(c("age","RIN","BMI","PMI","pc3","nobs","chrM_ratio"),colnames(cdata))
    donor_data <- cdata[!duplicated(cdata$sample_id),,drop=FALSE]
    list(donor=covariateCorrelation(donor_data,donor_vars),
         pseudobulk=covariateCorrelation(cdata,c("sum","detected","nobs","chrM_ratio")),
         selected=covariateCorrelation(cdata,final_vars))
})
names(corList) <- names(seList)
report <- unlist(lapply(names(corList),function(annotation) {
    c(annotation_labels[[annotation]],unlist(lapply(names(corList[[annotation]]),function(group) {
        c(paste0("\n",group," covariates (Pearson correlation):"),capture.output(print(signif(corList[[annotation]][[group]],digits=3))))
    })),"")
}))
writeLines(c("Covariate collinearity; protected columns are used only when supplied.",
             "NA denotes a perfect correlation or an undefined correlation for a constant covariate.","",report),"covariate-selection_collinearity.txt")
cat(report,sep="\n")
pdf(file="covariate-selection_collinearity.pdf",width=6,height=5)
for (group in c("donor","pseudobulk","selected")) {
    plots <- lapply(names(corList),function(annotation) {
        pheatmap(corList[[annotation]][[group]],cluster_rows=FALSE,cluster_cols=FALSE,angle_col=90,
                 main=paste(annotation_labels[[annotation]],group),
                 color=colorRampPalette(RColorBrewer::brewer.pal(7,"RdBu")[7:1])(100),
                 breaks=seq(-1,1,length.out=101),na_col="grey50",silent=TRUE)$gtable
    })
    grid.arrange(grobs=plots,ncol=2)
}
dev.off()

cat("\nReproducibility information:\n\n")
print(sessioninfo::session_info(info=c("platform","packages","external")))
