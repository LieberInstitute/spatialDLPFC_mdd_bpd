args <- commandArgs(trailingOnly=TRUE)
if (length(args)!=4L) {
    stop("Usage: Rscript plot_normalized-QC-PCA.R <normalized_pseudobulk> <plots_dir> <plot_type> <color_palettes>")
}
plots_dir <- args[[2L]]
plot_type <- args[[3L]]
options(device=function(...) grDevices::pdf(file=NULL,...))

suppressPackageStartupMessages({
    library(SingleCellExperiment)
    library(edgeR)
    library(scater)
    library(dplyr)
    library(ggplot2)
    library(gridExtra)
})
load(args[[1L]]) # load pseudobulk and random seed
se_pseudo$domain_sp = droplevels(se_pseudo$domain_sp)
se_pseudo$domain_ct = droplevels(se_pseudo$domain_ct)

assign(".Random.seed",RNG.seed,envir=.GlobalEnv)
cpList <- readRDS(args[[4L]])
stopifnot(all(c("sample_id","domain_sp","domain_ct","dx","sex","nobs","sum","detected") %in% colnames(colData(se_pseudo))),
          is.logical(rowData(se_pseudo)$SVG),!anyNA(rowData(se_pseudo)$SVG))


# QC BY SPATIAL DOMAIN WITHIN EACH CELL-TYPE DOMAIN #

cdata <- as.data.frame(colData(se_pseudo))
sp.pal <- cpList$smoothed.bright
p1 <- ggplot(cdata,aes(x=domain_sp,y=nobs,color=domain_sp))+
    ggbeeswarm::geom_quasirandom(size=.5)+scale_y_log10()+
    scale_color_manual(values=sp.pal)+facet_wrap(vars(domain_ct),nrow=1)+
    labs(x="",y="Number of spots",title="Contributing spots")+
    theme_bw()+theme(legend.position="none")
p2 <- ggplot(cdata,aes(x=domain_sp,y=sum,color=domain_sp))+
    ggbeeswarm::geom_quasirandom(size=.5)+scale_y_log10()+
    scale_color_manual(values=sp.pal)+facet_wrap(vars(domain_ct),nrow=1)+
    labs(x="",y="Total UMI",title="Library size")+
    theme_bw()+theme(legend.position="none")
p3 <- ggplot(cdata,aes(x=domain_sp,y=detected,color=domain_sp))+
    ggbeeswarm::geom_quasirandom(size=.5)+
    scale_color_manual(values=sp.pal)+facet_wrap(vars(domain_ct),nrow=1)+
    labs(x="Domain-SP",y="Detected genes",title="Detected genes")+
    theme_bw()+theme(legend.position="none")
pdf(file.path(plots_dir,paste0("domain-SP-CT_Ast-Inb_", plot_type,"_QC.pdf")),width=8,height=9)
grid.arrange(p1,p2,p3,ncol=1)
dev.off()


# SHARED PCA: DOMAIN STRUCTURE AND LIBRARY COMPLEXITY #

pc.df <- cbind(cdata,as.data.frame(reducedDim(se_pseudo,"PCA_1663")))
n_pcs <- ncol(reducedDim(se_pseudo,"PCA_1663"))
colnames(pc.df)[(ncol(cdata)+1L):ncol(pc.df)] <- paste0("PC",seq_len(n_pcs))
p1 <- ggplot(pc.df,aes(x=PC1,y=PC2,color=domain_sp))+
    geom_point(size=.7)+scale_color_manual(values=sp.pal)+
    labs(title="Domain-SP",color="Domain-SP")+theme_bw()
p2 <- ggplot(pc.df,aes(x=PC1,y=PC2,color=domain_ct))+
    geom_point(size=.7)+scale_color_manual(values=cpList$transfer.bright)+
    labs(title="Domain-CT",color="Domain-CT")+theme_bw()
p3 <- ggplot(pc.df,aes(x=PC1,y=PC2,color=detected))+
    geom_point(size=.7)+scale_color_viridis_c()+
    labs(title="Detected genes",color="Detected genes")+theme_bw()
p4 <- ggplot(pc.df,aes(x=PC1,y=PC2,color=nobs))+
    geom_point(size=.7)+scale_color_viridis_c(trans="log10")+
    labs(title="Contributing spots",color="Number of spots")+theme_bw()
exp.vars <- intersect(c("domain_sp","domain_ct","sample_id","dx","sex","age","slide","batch","sum","detected","nobs"),colnames(cdata))
exp.vars <- exp.vars[vapply(cdata[,exp.vars,drop=FALSE],function(x) length(unique(x))>1L,logical(1))]
p5 <- plotExplanatoryPCs(se_pseudo,dimred="PCA_1663",npcs_to_plot=min(10L,n_pcs),variables=exp.vars)+
    scale_y_continuous()+
    theme_bw()+theme(legend.position="bottom")

pdf(file.path(plots_dir,paste0("domain-SP-CT_Ast-Inb_", plot_type,"_PCA.pdf")),width=8,height=4)
grid.arrange(p1,p2,ncol=2)
grid.arrange(p3,p4,ncol=2)
print(p1+facet_wrap(vars(domain_ct),nrow=1)+labs(title="Same shared PCA, separated by Domain-CT"))
print(ggplot(pc.df,aes(x=PC1,y=PC2,shape=sex,color=dx))+
    geom_point(size=.7)+scale_color_manual(values=cpList$dx.pal)+
    facet_wrap(vars(domain_ct),nrow=1)+labs(title="Diagnosis and sex",color="Diagnosis")+theme_bw())
print(ggplot(pc.df,aes(x=detected,y=PC1,color=domain_sp))+
    geom_point(size=.7)+scale_color_manual(values=sp.pal)+facet_wrap(vars(domain_ct),nrow=1)+
    labs(title="PC1 versus detected genes",x="Detected genes")+theme_bw())
print(p5)
dev.off()

cat("\nReproducibility information:\n\n")
print(sessioninfo::session_info(info = c("platform", "packages", "external")))
