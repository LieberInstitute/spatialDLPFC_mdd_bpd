args <- commandArgs(trailingOnly=TRUE)
if (length(args)!=1L) {
    stop("Usage: Rscript 02_filter_SZBD-control_genes.R <szbd_control_pseudobulk>")
}

suppressPackageStartupMessages({
    library(SingleCellExperiment)
    library(edgeR)
})


# IDENTIFY EXPRESSED GENES IN SZBD CONTROL PSEUDOBULK #

load(args[[1L]])
rowData(se_pseudo)$high_expr_group_sample_id <- filterByExpr(se_pseudo,group=se_pseudo$sample_id)
rowData(se_pseudo)$high_expr_group_cluster <- filterByExpr(se_pseudo,group=se_pseudo$seurat_low.res)
with(rowData(se_pseudo),table(high_expr_group_sample_id,high_expr_group_cluster))
keep.genes <- rownames(se_pseudo)[rowData(se_pseudo)$high_expr_group_sample_id &
                                rowData(se_pseudo)$high_expr_group_cluster]
cat("\nGenes passing both SZBD control edgeR filters:",length(keep.genes),"\n")

## Both annotation modes will supply this gene-ID/provenance object downstream.
gene_filter <- list(
    gene_ids=keep.genes,
    source="rebuild",
    reference="SZBD_control",
    annotation="seurat_low.res",
    grouping=c("sample_id","seurat_low.res"),
    label_source=metadata(se_pseudo)$pseudobulk$label_source
)
saveRDS(gene_filter,file="SZBD-control_gene-filter.rds")

cat("\nReproducibility information:\n\n")
print(sessioninfo::session_info(info = c("platform", "packages", "external")))
