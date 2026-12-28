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
n_pcs <- 3

pc.df_ast <- cbind(as.data.frame(colData(se_ast)),as.data.frame(reducedDim(se_ast,"PCA_1663")[,1:n_pcs]))
pc.df_inb <- cbind(as.data.frame(colData(se_inb)),as.data.frame(reducedDim(se_inb,"PCA_1663")[,1:n_pcs]))

colnames(pc.df_ast)[(ncol(colData(se_ast))+1L):ncol(pc.df_ast)] <- paste0("PC",seq_len(n_pcs))
colnames(pc.df_inb)[(ncol(colData(se_inb))+1L):ncol(pc.df_inb)] <- paste0("PC",seq_len(n_pcs))

p1 <- ggplot(pc.df_ast,aes(x=PC1,y=PC2,color=domain_sp))+
    geom_point(size=.7)+scale_color_manual(values=sp.pal)+
    labs(title="Ast-CT",color="Domain-SP")+theme_bw()
p2 <- ggplot(pc.df_inb,aes(x=PC1,y=PC2,color=domain_sp))+
    geom_point(size=.7)+scale_color_manual(values=sp.pal)+
    labs(title="Inb-CT",color="Domain-SP")+theme_bw()

p3 <- ggplot(pc.df_ast,aes(x=PC1,y=PC2,color=detected))+
    geom_point(size=.7)+scale_color_viridis_c()+
    labs(title="Ast-CT",color="Detected\ngenes")+theme_bw()
p4 <- ggplot(pc.df_inb,aes(x=PC1,y=PC2,color=detected))+
    geom_point(size=.7)+scale_color_viridis_c()+
    labs(title="Inb-CT",color="Detected\ngenes")+theme_bw()

exp.vars <- c("domain_sp","sample_id","dx","sex","age","slide","batch","sum","detected","nobs")
p5 <- plotExplanatoryPCs(se_ast,dimred="PCA_1663",npcs_to_plot=5,variables=exp.vars)+
    scale_y_continuous()+labs(title="Ast-CT")+
    theme_bw()+theme(legend.position="bottom")
p6 <- plotExplanatoryPCs(se_inb,dimred="PCA_1663",npcs_to_plot=5,variables=exp.vars)+
    scale_y_continuous()+labs(title="Inb-CT")+
    theme_bw()+theme(legend.position="bottom")

pdf(file.path(plots_dir,paste0("domain-SP-CT_Ast-Inb_", plot_type,"_PCA.pdf")),width=8,height=4)
grid.arrange(p1,p2,ncol=2)
grid.arrange(p3,p4,ncol=2)
grid.arrange(p5,p6,ncol=2)
dev.off()

cat("\nReproducibility information:\n\n")
print(sessioninfo::session_info(info = c("platform", "packages", "external")))
