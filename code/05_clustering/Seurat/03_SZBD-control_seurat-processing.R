args <- commandArgs(trailingOnly=TRUE)
if (length(args) != 3L) {
    stop("Usage: Rscript 03_SZBD-control_seurat-processing.R <control_rdata> <rowdata_csv> <color_palettes>")
}
suppressPackageStartupMessages({
	library(Seurat)
	library(ggplot2)
    library(ggrastr)
})
set.seed(123)


# LOAD SZBDMultiseq CONTROL DATASET #

load(args[[1L]])
if (!exists("seu_con",inherits=FALSE)) stop("Control input must contain seu_con.")
stopifnot(all(c("azimuth","azimuth_super.broad") %in% colnames(seu_con[[]])))
dim(seu_con)


# MATCH MBV GENE FILTERS BY ENSEMBL ID BEFORE SEURAT PROCESSING #

rdata <- read.csv(args[[2L]],row.names=1,check.names=FALSE)
stopifnot("MBv.filtered_genes" %in% colnames(rdata),
          is.logical(rdata$MBv.filtered_genes), !anyNA(rdata$MBv.filtered_genes))
normalize_id <- function(x) sub("\\.[0-9]+$","",as.character(x))
mbv_ids <- normalize_id(rownames(rdata))
rna_features <- seu_con[["RNA"]][[]]
stopifnot("featureid" %in% colnames(rna_features),
          identical(rownames(rna_features),rownames(seu_con[["RNA"]])),
          !anyNA(mbv_ids), !anyDuplicated(mbv_ids), all(nzchar(mbv_ids)))
feature_ids <- normalize_id(rna_features$featureid)
if (anyNA(feature_ids) || any(!nzchar(feature_ids))) stop("RNA feature IDs contain missing or empty values.")
## Reference-only genes are FALSE, matching the former SZBD feature CSV flags.
keep.genes <- feature_ids %in% mbv_ids[rdata$MBv.filtered_genes]
if (!any(keep.genes)) stop("No control genes pass MBv.filtered_genes.")
cat("Keeping",sum(keep.genes),"of",length(keep.genes),"control genes using MBv.filtered_genes.\n")
## Subset in the Seurat object's existing order, regardless of CSV ordering.
seu_con <- subset(seu_con,features=rownames(rna_features)[keep.genes])
print(dim(seu_con))

# SCT AND SEURAT PROCESSING #

seu_con <- SCTransform(seu_con, ncells=5000)
seu_con <- RunPCA(seu_con)
seu_con <- RunUMAP(seu_con, dims=1:20)

seu_con <- FindNeighbors(seu_con, dims = 1:20, k.param=50) 
seu_con <- FindClusters(seu_con, resolution=.3)

## Seurat processing-based annotations.
cat("\nAnnotate unsupervised clusters by azimuth...\n")
table(cbind.data.frame("azimuth"=seu_con$azimuth, "clusters"=seu_con$seurat_clusters))
azmap = c("L3"="0","L2"="1","L5"="2","Oligo"="3","L4/L5"="4","L6"="5",
          "Inhb CGE VIP"="6","Inhb MGE PV"="7", "L6b"="8","Inhb MGE SST"="9","Astro"="10",
          "L3/L4"="11","Inhb CGE LAMP5"="12","OPC"="13","L5/6 NP"="14","Micro/Vasc"="15",
          "L6 IT Car3"="16", "Chandelier"="17", "L5 ET"="18")
if (anyNA(seu_con$seurat_clusters) || !all(as.character(seu_con$seurat_clusters) %in% unname(azmap))) {
    stop("Unsupervised clusters do not match the historical Azimuth annotation mapping.")
}
seu_con$seurat_annotated = factor(as.character(seu_con$seurat_clusters), levels=azmap,
                                  labels=names(azmap))

seu_con$seurat_low.res <- factor(as.character(seu_con$seurat_annotated),
                                 levels=c("Micro/Vasc","Astro",
                                          "Inhb MGE PV","Inhb MGE SST","Inhb CGE VIP","Inhb CGE LAMP5","Chandelier",
                                          "L2","L3",
                                          "L3/L4","L4/L5",
                                          "L5","L5/6 NP","L5 ET",
                                          "L6","L6 IT Car3","L6b",
                                          "Oligo","OPC"),
                                 labels=c("Micro.Vasc","Astro",
                                          "Inhb","Inhb","Inhb","Inhb","Inhb",
                                          "L2","L3",
                                          "L4","L4",
                                          "L5","L5","L5",
                                          "L6","L6","L6",
                                          "Oligo","Oligo"))

table(cbind.data.frame("annotated_clusters"=seu_con$seurat_annotated, "low.res_clusters"=seu_con$seurat_low.res))

save(seu_con, file="seurat_SZBDMultiseq_qc-filtered-SCT-processed_control.Rdata")


# PLOTS SZBD CONTROL MBV-FILTERED GENE SET ANNOTATIONS #

cpList <- readRDS(args[[3L]])

## Prevent plot construction from creating an implicit Rplots.pdf.
pdf(NULL)

p1 <- DimPlot(seu_con, group.by="seurat_low.res",
	pt.size=.1, raster=F, label=F)+
	scale_color_manual(values=cpList$low.res.bright)+
	theme(axis.title=element_blank(), axis.text=element_blank(), plot.title=element_blank())

pdf(file="seu-con_umap_cell-type-annotations.pdf", height=6, width=6)
print(rasterize(p1+NoLegend(), layers="Point", dpi=300))
print(rasterize(p1, layers="Point", dpi=300))
invisible(dev.off())

p2 <- DimPlot(seu_con, group.by="azimuth_super.broad",
    pt.size=.1, raster=F, label=F)+
    scale_color_manual(values=cpList$super.broad)+
    theme(axis.title=element_blank(), axis.text=element_blank(), plot.title=element_blank())

pdf(file="seu-con_umap_super-broad-annotations.pdf", height=6, width=6)
print(rasterize(p2+NoLegend(), layers="Point", dpi=300))
print(rasterize(p2, layers="Point", dpi=300))
invisible(dev.off())
invisible(dev.off())
cat("Saved MBv-filtered SCT control reference and UMAP plots.\n")
