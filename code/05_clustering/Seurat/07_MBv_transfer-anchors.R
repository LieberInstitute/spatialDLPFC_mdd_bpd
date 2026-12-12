args <- commandArgs(trailingOnly=TRUE)
if (length(args) != 5L) {
    stop("Usage: Rscript 07_MBv_transfer-anchors.R <processed_mbv_rdata> <processed_control_rdata> <svg_gene_list_or_empty> <qual_gene_order_helper_or_empty> <anchor_genes>")
}
anchor_genes <- args[[5L]]
if (!anchor_genes %in% c("svg","seurat_default")) {
    stop("anchor_genes must be svg or seurat_default.")
}
suppressPackageStartupMessages({
    library(Seurat)
    library(future)
})
set.seed(123)
cat("\nIncrease max size of global variables to fix error...\n")
options(future.globals.maxSize = 1000 * 1024^2) #1GB


# LOAD PROCESSED DATA #

load(args[[2L]]) # Load seu_con reference
load(args[[1L]]) # Load MBv query

## Use NULL to retain Seurat's reference-variable-feature default.
features <- NULL
if (anchor_genes == "svg") {
    geneList <- readRDS(args[[3L]])
    ## Match the historical feature order, as in SZBD bipolar transfer.
    source(args[[4L]])
    features <- order_qual_genes_to_original(geneList$qual_genes)
}


# FIND SEURAT TRANSFER ANCHORS #

cat(format(Sys.time()), "Finding MBv transfer anchors\n")
anchors <- FindTransferAnchors(reference = seu_con,
	features=features,
	query = seu_mbv, normalization.method = "SCT",
	k.anchor=50, k.score=50, max.features=500, npcs=30, dims=1:30, mapping.score.k=T)
save(anchors, anchor_genes, file=paste0("anchors_SZBDMultiseq_ref-control_query-MBv_", gsub("_", "-", anchor_genes), ".Rdata"))

cat("\nReproducibility information:\n\n")
print(sessioninfo::session_info(info = c("platform", "packages", "external")))
