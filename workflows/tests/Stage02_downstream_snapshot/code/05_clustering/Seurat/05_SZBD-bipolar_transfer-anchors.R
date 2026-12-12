args <- commandArgs(trailingOnly=TRUE)
if (length(args) != 5L) {
    stop("Usage: Rscript 05_SZBD-bipolar_transfer-anchors.R <processed_bipolar_rdata> <processed_control_rdata> <svg_gene_list_or_empty> <qual_gene_order_helper_or_empty> <anchor_genes>")
}
anchor_genes <- args[[5L]]
if (!anchor_genes %in% c("svg","seurat_default")) {
    stop("anchor_genes must be svg or seurat_default.")
}

suppressPackageStartupMessages({
    library(Seurat)
})
set.seed(123)

# LOAD PROCESSED DATA #

load(args[[1L]]) # Load query bipolar dataset
load(args[[2L]]) # Load reference control dataset

## Use NULL to retain Seurat's reference-variable-feature default.
features <- NULL
if (anchor_genes == "svg") {
    geneList <- readRDS(args[[3L]])
    #### FindTransferAnchors is sensitive to order of feature input.
    #### Preserve the historical SVG order for reproducibility.
    source(args[[4L]])
    features <- order_qual_genes_to_original(geneList$qual_genes)
}


# FIND SEURAT TRANSFER ANCHORS #

cat("\nFindTransferAnchors...\n")
print(format(Sys.time()))
anchors <- FindTransferAnchors(reference = seu_con,
       features=features,
       query = seu_bd, normalization.method = "SCT",
       k.anchor=50, k.score=50, max.features=500, npcs=30, dims=1:30, mapping.score.k=T)
save(anchors, anchor_genes, file=paste0("anchors_SZBDMultiseq_ref-control_query-bipolar_", gsub("_", "-", anchor_genes), ".Rdata"))

cat("\nReproducibility information:\n\n")
print(sessioninfo::session_info(info = c("platform", "packages", "external")))
