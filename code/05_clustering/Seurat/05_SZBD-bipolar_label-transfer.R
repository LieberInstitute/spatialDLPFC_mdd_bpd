args <- commandArgs(trailingOnly=TRUE)
if (length(args) != 4L) {
    stop("Usage: Rscript 05_SZBD-bipolar_label-transfer.R <processed_bipolar_rdata> <processed_control_rdata> <svg_gene_list> <qual_gene_order_helper>")
}
suppressPackageStartupMessages({
    library(Seurat)
})
set.seed(123)

# LOAD PROCESSED DATA #

load(args[[1L]]) # Load query bipolar dataset
load(args[[2L]]) # Load reference control dataset

## Load genes and reorder
geneList <- readRDS(args[[3L]])
#### FindTransferAnchors is sensitive to order of feature input
#### In order to maintain perfect reproducibility of original analysis, reorder SVG list with helper function.
#### See additional notes in restore_original_qual_gene_order.R
source(args[[4L]])
geneList$qual_genes <- order_qual_genes_to_original(geneList$qual_genes)


# SEURAT LABEL TRANSFER #

cat("\nFindTransferAnchors...\n")
print(format(Sys.time()))
anchors <- FindTransferAnchors(reference = seu_con,
       features=geneList$qual_genes,
       query = seu_bd, normalization.method = "SCT",
       k.anchor=50, k.score=50, max.features=500, npcs=30, dims=1:30, mapping.score.k=T)
save(anchors, file="anchors_SZBDMultiseq_ref-control_query-bipolar.Rdata")

## Use anchors to transfer labels.
cat("\nTransfer labels (azimuth)...\n")
print(format(Sys.time()))

bd_query <- TransferData(anchorset = anchors, refdata = seu_con$azimuth,
        weight.reduction = seu_bd[["pca"]], 
        dims = 1:30, k.weight=50)

write.csv(bd_query, "results_label-transfer_ref-control_query-bipolar_azimuth.csv", row.names=T)


cat("\nTransfer labels (seurat_low.res)...\n")
print(format(Sys.time()))

bd_query <- TransferData(anchorset = anchors, refdata = seu_con$seurat_low.res,
        weight.reduction = seu_bd[["pca"]],
        dims = 1:30, k.weight=50)

write.csv(bd_query, "results_label-transfer_ref-control_query-bipolar_low-res.csv", row.names=T)

cat("\nReproducibility information:\n\n")
print(sessioninfo::session_info(info = c("platform", "packages", "external")))
