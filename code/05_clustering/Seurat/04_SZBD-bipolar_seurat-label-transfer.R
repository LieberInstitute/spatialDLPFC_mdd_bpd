args <- commandArgs(trailingOnly=TRUE)
if (length(args) != 5L) {
    stop("Usage: Rscript 04_SZBD-bipolar_seurat-label-transfer.R <bipolar_rdata> <filtered_features> <processed_control_rdata> <svg_gene_list> <qual_gene_order_helper>")
}
suppressPackageStartupMessages({
	library(Seurat)
})
set.seed(123)


# LOAD SZBDMultiseq BIPOLAR DATASET #

load(args[[1L]])
if (!exists("seu_bd",inherits=FALSE)) stop("Bipolar input must contain seu_bd.")
stopifnot(all(c("azimuth","azimuth_super.broad") %in% colnames(seu_bd[[]])))
dim(seu_bd)


# MATCH MBV GENE FILTERS BY ENSEMBL ID BEFORE SEURAT PROCESSING #

features <- read.csv(args[[2L]],check.names=FALSE)
stopifnot(all(c("featureid","MBv.filtered_genes") %in% colnames(features)),
          is.logical(features$MBv.filtered_genes), !anyNA(features$MBv.filtered_genes))
normalize_id <- function(x) sub("\\.[0-9]+$","",as.character(x))
feature_ids <- normalize_id(features$featureid)
rna_features <- seu_bd[["RNA"]][[]]
stopifnot("featureid" %in% colnames(rna_features),
          identical(rownames(rna_features),rownames(seu_bd[["RNA"]])),
          !anyNA(feature_ids), !anyDuplicated(feature_ids), all(nzchar(feature_ids)))
feature_index <- match(normalize_id(rna_features$featureid),feature_ids)
if (anyNA(feature_index)) stop("Bipolar RNA features are missing from the filtered feature CSV.")
keep.genes <- features$MBv.filtered_genes[feature_index]
if (!any(keep.genes)) stop("No bipolar genes pass MBv.filtered_genes.")
cat("Keeping",sum(keep.genes),"of",length(keep.genes),"bipolar genes using MBv.filtered_genes.\n")
## Subset in the Seurat object's existing order, regardless of CSV ordering.
seu_bd <- subset(seu_bd,features=rownames(rna_features)[keep.genes])
print(dim(seu_bd))

# SCT AND SEURAT PROCESSING #

seu_bd <- SCTransform(seu_bd, ncells=5000)
seu_bd <- RunPCA(seu_bd)
seu_bd <- FindNeighbors(seu_bd, dims = 1:20, k.param=50)


save(seu_bd, file="seurat_SZBDMultiseq_qc-filtered-SCT-processed_bipolar.Rdata")



# SEURAT LABEL TRANSFER #

load(args[[3L]])
stopifnot(all(c("azimuth","seurat_low.res") %in% colnames(seu_con[[]])),
          !anyNA(seu_con$azimuth), !anyNA(seu_con$seurat_low.res))
geneList <- readRDS(args[[4L]])
stopifnot(is.character(geneList$qual_genes), length(geneList$qual_genes)>0L,
          !anyNA(geneList$qual_genes))
#### FindTransferAnchors is sensitive to order of feature input
#### In order to maintain perfect reproducibility of original analysis, reorder SVG list with helper function.
#### See additional notes in restore_original_qual_gene_order.R
source(args[[5L]])
geneList$qual_genes <- order_qual_genes_to_original(geneList$qual_genes)

## Find anchors to integrate.
cat("\nFindTransferAnchors...\n")
print(Sys.time())
anchors <- FindTransferAnchors(reference = seu_con,
       features=geneList$qual_genes,
       query = seu_bd, normalization.method = "SCT",
       k.anchor=50, k.score=50, max.features=500, npcs=30, dims=1:30, mapping.score.k=T)
save(anchors, file="anchors_SZBDMultiseq_ref-control_query-bipolar.Rdata")

## Use anchors to transfer labels.
cat("\nTransfer labels (azimuth)...\n")
print(Sys.time())

bd_query <- TransferData(anchorset = anchors, refdata = seu_con$azimuth,
        weight.reduction = seu_bd[["pca"]], 
        dims = 1:30, k.weight=50)

write.csv(bd_query, "results_label-transfer_ref-control_query-bipolar_azimuth.csv", row.names=T)


cat("\nTransfer labels (seurat_low.res)...\n")
print(Sys.time())

bd_query <- TransferData(anchorset = anchors, refdata = seu_con$seurat_low.res,
        weight.reduction = seu_bd[["pca"]],
        dims = 1:30, k.weight=50)

write.csv(bd_query, "results_label-transfer_ref-control_query-bipolar_low-res.csv", row.names=T)
cat("Saved processed bipolar reference and both label-transfer CSVs.\n")
print(sessioninfo::session_info())
