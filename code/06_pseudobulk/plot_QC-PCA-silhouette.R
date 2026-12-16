args <- commandArgs(trailingOnly=TRUE)
if (length(args)!=4L) {
    stop("Usage: Rscript plot_QC-PCA-silhouette.R <pseudobulk_file> <annotation> <unfiltered|filtered> <color_palettes>")
}
pseudobulk_file <- args[[1L]]
annotation <- args[[2L]]
filter_status <- args[[3L]]
if (!filter_status %in% c("unfiltered","filtered")) stop("Plot status must be unfiltered or filtered.")
output_prefix <- paste(strsplit(basename(pseudobulk_file),"_",fixed=TRUE)[[1L]][2L],
                       gsub("[_.]","-",annotation),sep="_")

## Prevent an implicit graphics device from creating an empty Rplots.pdf.
options(device=function(...) grDevices::pdf(file=NULL,...))

suppressPackageStartupMessages({
	library(SingleCellExperiment)
	library(scater)
  library(bluster)
	library(dplyr)
	library(ggplot2)
  library(gridExtra)
})
set.seed(123)

# LOAD OBJECTS AND PALETTES #
load(pseudobulk_file)
if (identical(metadata(se_pseudo)$pseudobulk$id,"domain-ct-no-lowUMI")) {
    output_prefix <- sub("_domain-ct$","_domain-ct-no-lowUMI",output_prefix)
}
stopifnot(all(c(annotation,"nobs","sum","detected","dx","sex") %in% colnames(colData(se_pseudo))))
#### Dummy code annotation so it can be passed with dplyr
se_pseudo$annotation = colData(se_pseudo)[[annotation]]


cpList <- readRDS(args[[4L]])

## Use the bright palette corresponding to the requested annotation.
palette_name <- switch(annotation,
    "seurat_low.res"="low.res.bright",
    "domain_sp"="smoothed.bright",
    "smoothed_k9_n1663_f"="smoothed.bright",
    "domain_ct"="transfer.bright",
    stop("No cluster palette specified for annotation: ",annotation)
)
clus.pal <- c(cpList[[palette_name]],"low UMI"="grey50")
cluster_labels <- levels(se_pseudo$annotation)
if (is.null(cluster_labels)) cluster_labels <- levels(factor(se_pseudo$annotation))
se_pseudo$annotation <- factor(se_pseudo$annotation,levels=cluster_labels)
cat("\nCluster palette:",palette_name,"\n")
cdata <- as.data.frame(colData(se_pseudo))


# QC METRICS SWARM VIOLIN PLOTS #

p1 <- ggplot(cdata, aes(x=annotation, y=nobs, color=annotation))+
  ggbeeswarm::geom_quasirandom()+scale_y_log10()+
  scale_color_manual(values=clus.pal)+
  labs(title="QC: nobs", x="", y="# of observations (spots or nuc)")+
  theme_minimal()+theme(panel.grid.minor=element_blank(), panel.grid.major.x=element_blank(),
                        axis.text.x=element_text(angle=45,hjust=1))

p2 <- ggplot(cdata, aes(x=annotation, y=sum, color=annotation))+
  ggbeeswarm::geom_quasirandom()+scale_y_log10()+
  scale_color_manual(values=clus.pal)+
  labs(title="QC: library size", x="", y="pseudobulk total UMI")+
  theme_minimal()+theme(panel.grid.minor=element_blank(), panel.grid.major.x=element_blank(),
                        axis.text.x=element_text(angle=45,hjust=1))

p3 <- ggplot(cdata, aes(x=annotation, y=detected, color=annotation))+
  ggbeeswarm::geom_quasirandom()+
  scale_color_manual(values=clus.pal)+
  labs(title="QC: unique genes", x="", y="pseudobulk detected genes")+
  theme_minimal()+theme(panel.grid.minor=element_blank(), panel.grid.major.x=element_blank(),
                        axis.text.x=element_text(angle=45,hjust=1))



# SILHOUETTE PLOT #

sil.results <- as.data.frame(approxSilhouette(reducedDim(se_pseudo, "PCA_1663"), clusters=droplevels(factor(se_pseudo$annotation))))
sil.results$closest <- factor(ifelse(sil.results$width > 0, as.character(sil.results$cluster), as.character(sil.results$other)))
sil.results$closest <- factor(sil.results$closest, levels=levels(se_pseudo$annotation))

p4 <- ggplot(sil.results, aes(x=cluster, y=width, colour=closest))+
  ggbeeswarm::geom_quasirandom()+geom_hline(aes(yintercept=0), lty=3, linewidth=1)+
  scale_color_manual(paste0("closest\n",annotation), values=clus.pal)+
  labs(title="Silhouette", x="", y="silhouette width")+
  theme_minimal()+theme(panel.grid.minor=element_blank(), panel.grid.major.x=element_blank(),
                        axis.text.x=element_text(angle=45,hjust=1))



# PCA PLOTS #

p5 <- plotReducedDim(se_pseudo, dimred="PCA_1663", ncomponents=2, colour_by = "detected", point_alpha=1)+
        scale_color_viridis_c("detected\ngenes")

## Metadata variables for PC variance.
exp.vars = c("annotation","sample_id",
             "slide","seq","batch",
             "dx","sex","age",
             "sum","detected","nobs")
exp.vars.colors = c("#FB8072", "#80B1D3",
                    "#BC80BD", "#B3DE69","#FFFFB3",
                    "#8DD3C7", "#FDB462","#FCCDE5",
                    "#CCEBC5", "#D9D9D9","black")
names(exp.vars.colors) = exp.vars

exp.vars = intersect(exp.vars, colnames(colData(se_pseudo)))
exp.vars.colors = exp.vars.colors[exp.vars]

p6 <- plotExplanatoryPCs(se_pseudo, dimred="PCA_1663", npcs_to_plot=10, variables=exp.vars)+
        scale_y_continuous()+scale_x_continuous(breaks=seq(2,10,by=2), labels=seq(2,10,by=2))+
        scale_color_manual("", values=exp.vars.colors)+
        theme(legend.position="bottom")


# SAVE DECISION-MAKING PLOTS #

pdf(file=paste0(output_prefix,"_qc-silhouette-PCA_",filter_status,".pdf"), height=5, width=5)
grid.arrange(p1, p2, ncol=1)
grid.arrange(p3, p4, ncol=1)
print(p5)
print(p6)
dev.off()


# SMALL PCA PLOTS FOR FIGURE 1 #

p1 <- plotReducedDim(se_pseudo, dimred="PCA_1663", ncomponents=2, colour_by = "annotation", point_alpha=1)+
  scale_color_manual("", values=clus.pal)
p2 <- plotReducedDim(se_pseudo, dimred="PCA_1663", ncomponents=2, colour_by = "dx", shape_by= "sex", point_alpha=1)+
  scale_color_manual("", values=cpList$dx.pal)+
  scale_shape_manual(values=c(21,23))
b1 = ggplot_build(p1+theme(legend.position="none"))
b1$data[[1]]$size = .5
b1$data[[1]]$shape = 21
# because of overlap of points I like empty fill better
b1$data[[1]]$fill = NA

b2 = ggplot_build(p2+theme(legend.position="none"))
b2$data[[1]]$size = .5
b2$data[[1]]$fill = NA

pdf(paste0(output_prefix,"_PC1-PC2_",filter_status,".pdf"), width=2, height=2)
grid::grid.newpage()
grid::grid.draw(ggplot_gtable(b1))
print(p1) # for legend
grid::grid.newpage()
grid::grid.draw(ggplot_gtable(b2))
print(p2) # for legend
dev.off()

cat("\nReproducibility information:\n\n")
print(sessioninfo::session_info(info = c("platform", "packages", "external")))
