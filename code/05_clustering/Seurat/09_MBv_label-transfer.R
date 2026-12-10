args <- commandArgs(trailingOnly=TRUE)
if (length(args) != 5L) {
    stop("Usage: Rscript 09_MBv_label-transfer.R <processed_mbv_rdata> <processed_control_rdata> <svg_gene_list> <precast_rdata> <qual_gene_order_helper>")
}
suppressPackageStartupMessages({
    library(Seurat)
    library(future)
})
set.seed(123)
cat("\nIncrease max size of global variables to fix error...\n")
options(future.globals.maxSize = 1000 * 1024^2) #1GB


# LOAD PROCESSED DATA #

load(args[[2L]])
load(args[[1L]])
geneList <- readRDS(args[[3L]])
## Match the historical feature order, as in SZBD bipolar transfer.
source(args[[5L]])
geneList$qual_genes <- order_qual_genes_to_original(geneList$qual_genes)


# SEURAT LABEL TRANSFER #

cat(format(Sys.time()), "Finding MBv transfer anchors\n")

anchors <- FindTransferAnchors(reference = seu_con, 
	features=geneList$qual_genes,
	query = seu_mbv, normalization.method = "SCT",
	k.anchor=50, k.score=50, max.features=500, npcs=30, dims=1:30, mapping.score.k=T)
save(anchors, file="anchors_SZBDMultiseq_ref-control_query-MBv.Rdata")

## Load PRECAST embeddings for the query dataset to use as the weight reduction in label transfer.
load(args[[4L]])
emb_mtx = seuInt[["PRECAST"]]@cell.embeddings
seurat_key = paste(seu_mbv$sample_id, colnames(seu_mbv), sep="_")
emb_mtx = emb_mtx[seurat_key,]
rownames(emb_mtx) = colnames(seu_mbv)
seu_mbv = PRECAST::Add_embed(emb_mtx, seu_mbv, embed_name="PRECAST", assay="SCT")

## Use anchors to transfer labels.
cat("\nTransfer labels (seurat_low.res)...\n")
print(format(Sys.time()))

mbv_query <- TransferData(anchorset = anchors, refdata = seu_con$seurat_low.res,
	weight.reduction = seu_mbv[["PRECAST"]], dims=1:15, k.weight=50)


write.csv(mbv_query, "results_label-transfer_ref-control_query-MBv_low-res.csv", row.names=T)

cat("\nReproducibility information:\n\n")
print(sessioninfo::session_info(info = c("platform", "packages", "external")))