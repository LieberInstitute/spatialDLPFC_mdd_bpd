args <- commandArgs(trailingOnly=TRUE)
if (length(args)!=4L) {
    stop("Usage: Rscript 06_normalize-QC_pseudobulk.R <pseudobulk_file> <annotation> <svg_gene_list> <edgeR_cluster>")
}
pseudobulk_file <- args[[1L]]
annotation <- args[[2L]]
gene_list_file <- args[[3L]]
edgeR_cluster <- args[[4L]]

suppressPackageStartupMessages({
	library(SingleCellExperiment)
	library(edgeR)
	library(scater)
	library(scuttle)
})
set.seed(123)

load(pseudobulk_file)
stopifnot(all(c("sample_id",annotation) %in% colnames(colData(se_pseudo))))
dim(se_pseudo)


# FILTER PSEUDOBULK GENES BY EXPRESSION BEFORE NORMALIZATION #
rowData(se_pseudo)$high_expr_group_sample_id <- filterByExpr(se_pseudo, group = se_pseudo$sample_id)
if (edgeR_cluster=="missing_column") {
    if (edgeR_cluster %in% colnames(colData(se_pseudo))) stop("The historical missing_column setting must refer to an absent column.")
    cat("\nHistorical edgeR compatibility: missing_column is absent; using group=NULL.\n")
} else if (!edgeR_cluster %in% colnames(colData(se_pseudo))) {
    stop("Requested edgeR cluster column is absent: ",edgeR_cluster)
}
rowData(se_pseudo)$high_expr_group_cluster <- filterByExpr(se_pseudo, group = colData(se_pseudo)[[edgeR_cluster]])
metadata(se_pseudo)$pseudobulk$edgeR_cluster <- edgeR_cluster
metadata(se_pseudo)$pseudobulk$edgeR_group_null <- edgeR_cluster=="missing_column"

with(rowData(se_pseudo), table(high_expr_group_sample_id, high_expr_group_cluster))

pseudo_keep.genes = rownames(se_pseudo)[rowData(se_pseudo)$high_expr_group_sample_id & rowData(se_pseudo)$high_expr_group_cluster]
cat("\nGenes to keep from edgeR filtered pseudobulk gene set:", length(pseudo_keep.genes), "\n")

## The shared rowData filter is resolved before annotation-specific pseudobulking.
szbd_filter <- rowData(se_pseudo)$high_expr_SZBDMultiseq
if (!is.logical(szbd_filter) || length(szbd_filter)!=nrow(se_pseudo) || anyNA(szbd_filter)) {
    stop("rowData must contain a non-missing logical high_expr_SZBDMultiseq filter. Run Stage03 rowData preparation first.")
}
szbd_keep.genes <- rownames(se_pseudo)[szbd_filter]
## Keep the historical order: native genes first, then additional SZBD genes
## in their reference order. Membership remains defined by the rowData boolean.
szbd_gene_order <- metadata(se_pseudo)$pseudobulk_gene_filter$gene_ids
if (is.null(szbd_gene_order) || !all(szbd_keep.genes %in% szbd_gene_order)) {
    stop("SZBD gene-filter metadata must preserve the eligible reference gene IDs and order.")
}
szbd_keep.genes <- intersect(szbd_gene_order,szbd_keep.genes)
cat("Genes eligible from the inherited SZBD control filter:",length(szbd_keep.genes),"\n")

keep.genes = union(pseudo_keep.genes, szbd_keep.genes)
stopifnot(length(setdiff(keep.genes, rownames(se_pseudo)))==0)

cat("\nNumber of genes to keep (union of input pseudobulk and eligible SZBDMulti-seq):", length(keep.genes), "\n")
se_pseudo <- se_pseudo[keep.genes, ]

#calculate QC metrics, then remove MT genes prior to normalizing

#pseudobulk qc
mt.genes = rownames(se_pseudo)[grep("MT-",rowData(se_pseudo)$gene_name)]
cat("\nNumber of mito genes:\n")
length(mt.genes) #13

ribo.genes = rownames(se_pseudo)[grep("RPS|RPL",rowData(se_pseudo)$gene_name)]
cat("\nNumber of ribo genes:\n")
length(ribo.genes) #180

se_pseudo <- addPerCellQC(se_pseudo, subsets = list(mito = mt.genes, ribo=ribo.genes))

#remove MT- genes prior to calculating norm factors (this improves histogram of norm factors)
se_pseudo = se_pseudo[!rownames(se_pseudo) %in% mt.genes,]
tmp = calcNormFactors(se_pseudo)
x = cpm(tmp, log=T, prior.count=2)
if(min(x)>0) warning("Minimum logCPM value is positive, which may indicate an issue with the normalization.")
dimnames(x) <- dimnames(se_pseudo)
logcounts(se_pseudo) <- x

#PCA before filtering reveals one component dominated by low detected genes samples
geneList <- readRDS(gene_list_file)
n1663.ids <- rownames(se_pseudo)[rownames(se_pseudo) %in% names(geneList$qual_genes)]
length(n1663.ids)

se_pseudo <- runPCA(se_pseudo, subset_row=n1663.ids, exprs_values="logcounts", name="PCA_1663")
RNG.seed <- .Random.seed # Freeze post-PCA seed state, retained with the normalized object.

output_file <- sub("\\.Rdata$","_norm.Rdata",basename(pseudobulk_file))
save(se_pseudo, RNG.seed, file=output_file)

cat("\nReproducibility information:\n\n")
print(sessioninfo::session_info(info = c("platform", "packages", "external")))
