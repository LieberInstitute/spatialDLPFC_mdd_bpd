args <- commandArgs(trailingOnly=TRUE)
if (!length(args) %in% 2:3) stop("Usage: Rscript plot_covariate-PCs.R <filtered_intersection_pseudobulk> <helper_functions> [protected_covariates]")
options(device=function(...) grDevices::pdf(file=NULL,...))
suppressPackageStartupMessages({
    library(SingleCellExperiment)
    library(scater)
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


# EXPLAIN THE FIRST THREE SVG PCS USING EACH EXPERIMENTAL VARIABLE #

plotList <- lapply(names(seList),function(annotation) {
    se_pseudo <- seList[[annotation]]
    variables <- c("domain_sp","detected","nobs","sum","chrM_ratio","sample_id","slide","batch",
                   "age","Smoking","RIN","dx","sex","BMI","PMI")
    variables <- intersect(variables,colnames(colData(se_pseudo)))
    varying <- vapply(variables,function(column) length(unique(colData(se_pseudo)[[column]]))>1,logical(1))
    var.pcs <- getExplanatoryPCs(se_pseudo,dimred="PCA_1663",n_dimred=3,variables=variables[varying])
    tmp <- bind_rows(lapply(c("PC1","PC2","PC3"),function(pc) {
        data.frame(PC=pc,variance=var.pcs[pc,],variable=colnames(var.pcs))
    }))
    labels <- variables
    labels[labels=="domain_sp"] <- "domain-SP"
    tmp$variable_f <- factor(tmp$variable,levels=rev(variables),labels=rev(labels))
    tmp$PC <- factor(tmp$PC,levels=c("PC3","PC2","PC1"))
    ggplot(tmp,aes(y=variable_f,x=variance,fill=PC))+
        geom_bar(stat="identity",position="dodge",width=.9)+
        scale_fill_manual(values=c("PC3"="#e41a1c","PC2"="#377eb8","PC1"="#a65628"))+
        coord_cartesian(xlim=c(0,100))+
        labs(x="variance explained",y="experimental variables",title=annotation_labels[[annotation]])+
        theme_minimal()+theme(panel.grid.minor=element_blank(),panel.grid.major.y=element_blank(),
                              text=element_text(size=6),legend.key.size=grid::unit(6,"pt"))
})
pdf(file="Ast-Inb_covariate-selection_pc1-2-3_bar-plot.pdf",height=3,width=3)
grid.arrange(grobs=lapply(plotList,function(p) p+theme(legend.position="none")),ncol=2)
grid.arrange(grobs=plotList,ncol=2)
dev.off()
writeCovariateProvenance(seList,"Ast-Inb_covariate-selection_provenance.txt")

cat("\nReproducibility information:\n\n")
print(sessioninfo::session_info(info=c("platform","packages","external")))
