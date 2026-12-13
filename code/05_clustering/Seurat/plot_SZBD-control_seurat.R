args <- commandArgs(trailingOnly=TRUE)
suppressPackageStartupMessages({
    library(Seurat)
    library(ggplot2)
    library(ggrastr)
})

load(args[[1L]])

# PLOTS SZBD CONTROL MBV-FILTERED GENE SET ANNOTATIONS #

cpList <- readRDS(args[[2L]])

## Prevent plot construction from creating an implicit Rplots.pdf.
pdf(NULL)

p1 <- DimPlot(seu_con, group.by="seurat_low.res",
	pt.size=.1, raster=F, label=F)+
	scale_color_manual(values=cpList$low.res.bright)+
	theme(axis.title=element_blank(), axis.text=element_blank(), plot.title=element_blank())

pdf(file="SZBD-control_umap_cell-type-annotations.pdf", height=6, width=6)
print(rasterize(p1+NoLegend(), layers="Point", dpi=300))
print(rasterize(p1, layers="Point", dpi=300))
invisible(dev.off())

p2 <- DimPlot(seu_con, group.by="azimuth_super.broad",
    pt.size=.1, raster=F, label=F)+
    scale_color_manual(values=cpList$super.broad)+
    theme(axis.title=element_blank(), axis.text=element_blank(), plot.title=element_blank())

pdf(file="SZBD-control_umap_super-broad-annotations.pdf", height=6, width=6)
print(rasterize(p2+NoLegend(), layers="Point", dpi=300))
print(rasterize(p2, layers="Point", dpi=300))
invisible(dev.off())
invisible(dev.off())

cat("\nReproducibility information:\n\n")
print(sessioninfo::session_info(info = c("platform", "packages", "external")))
