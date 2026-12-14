args <- commandArgs(trailingOnly=TRUE)
if (!length(args) %in% c(3L,4L)) {
    stop("Usage: Rscript 02_normalize-QC_pseudobulk.R <pseudobulk_file> <annotation> <svg_gene_list> [szbd_control_pseudobulk]")
}
pseudobulk_file <- args[[1L]]
annotation <- args[[2L]]
gene_list_file <- args[[3L]]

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
rowData(se_pseudo)$high_expr_group_cluster <- filterByExpr(se_pseudo, group = colData(se_pseudo)[[annotation]])

with(rowData(se_pseudo), table(high_expr_group_sample_id, high_expr_group_cluster))

pseudo_keep.genes = rownames(se_pseudo)[rowData(se_pseudo)$high_expr_group_sample_id & rowData(se_pseudo)$high_expr_group_cluster]
cat("\nGenes to keep from edgeR filtered pseudobulk gene set:", length(pseudo_keep.genes), "\n")

## Include eligible genes from SZBD control without overwriting the input se_pseudo.
szbd_keep.genes <- character()
if (length(args)==4L) {
    szbd_env <- new.env()
    load(args[[4L]],envir=szbd_env)
    szbd_pseudo <- szbd_env$se_pseudo
    rm(szbd_env)
    rowData(szbd_pseudo)$high_expr_group_sample_id <- filterByExpr(szbd_pseudo, group=szbd_pseudo$sample_id)
    rowData(szbd_pseudo)$high_expr_group_cluster <- filterByExpr(szbd_pseudo, group=szbd_pseudo$seurat_low.res)
    szbd_keep.genes <- rownames(szbd_pseudo)[rowData(szbd_pseudo)$high_expr_group_sample_id & rowData(szbd_pseudo)$high_expr_group_cluster]
    cat("Genes to keep from edgeR filtered SZBDMulti-seq gene set:",length(szbd_keep.genes),"\n")
    cat("SZBDMulti-seq genes missing from the input pseudobulk:",length(setdiff(szbd_keep.genes,rownames(se_pseudo))),"\n")
    szbd_keep.genes <- intersect(szbd_keep.genes,rownames(se_pseudo))
    rm(szbd_pseudo)
} else {
    cat("SZBD control gene-filter reference unavailable; retaining genes from this pseudobulk only.\n")
}
rowData(se_pseudo)$high_expr_SZBDMultiseq <- rownames(se_pseudo) %in% szbd_keep.genes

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
stopifnot(min(x)>0)
dimnames(x) <- dimnames(se_pseudo)
logcounts(se_pseudo) <- x

#PCA before filtering reveals one component dominated by low detected genes samples
geneList <- readRDS(gene_list_file)
n1663.ids = rownames(se_pseudo)[rowData(se_pseudo)$gene_name %in% geneList$qual_genes]
length(n1663.ids)

se_pseudo <- runPCA(se_pseudo, subset_row=n1663.ids, exprs_values="logcounts", name="PCA_1663")
RNG.seed <- .Random.seed # Freeze post-PCA seed state, retained with the normalized object.

output_file <- sub("\\.Rdata$","_norm.Rdata",basename(pseudobulk_file))
save(se_pseudo, RNG.seed, file=output_file)

cat("\nReproducibility information:\n\n")
print(sessioninfo::session_info(info = c("platform", "packages", "external")))
