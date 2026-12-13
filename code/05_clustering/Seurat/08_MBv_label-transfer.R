args <- commandArgs(trailingOnly=TRUE)
if (length(args) != 4L) {
    stop("Usage: Rscript 08_MBv_label-transfer.R <processed_mbv_rdata> <processed_control_rdata> <anchors_rdata> <precast_rdata>")
}
suppressPackageStartupMessages({
    library(Seurat)
    library(future)
})
set.seed(123)
cat("\nIncrease max size of global variables to fix error...\n")
options(future.globals.maxSize = 1000 * 1024^2) #1GB


# LOAD PROCESSED DATA AND ANCHORS #

load(args[[2L]]) # Load seu_con reference
load(args[[1L]]) # Load MBv query
load(args[[3L]]) # Load anchors and the anchor_genes mode used to generate them
stopifnot(exists("anchors",inherits=FALSE),
          exists("anchor_genes",inherits=FALSE), anchor_genes %in% c("svg","seurat_default"))

## Load PRECAST embeddings for the query dataset to use as the weight reduction in label transfer.
load(args[[4L]])
emb_mtx = seuInt[["PRECAST"]]@cell.embeddings
emb_mtx = emb_mtx[colnames(seu_mbv),]
seu_mbv = PRECAST::Add_embed(emb_mtx, seu_mbv, embed_name="PRECAST", assay="SCT")

## Use anchors to transfer labels.
cat("\nTransfer labels (seurat_low.res)...\n")
print(format(Sys.time()))

mbv_query <- TransferData(anchorset = anchors, refdata = seu_con$seurat_low.res,
	weight.reduction = seu_mbv[["PRECAST"]], dims=1:15, k.weight=50)

write.csv(mbv_query, paste0("results_label-transfer_ref-control_query-MBv_", gsub("_", "-", anchor_genes), "_low-res.csv"), row.names=T)

cat("\nReproducibility information:\n\n")
print(sessioninfo::session_info(info = c("platform", "packages", "external")))
