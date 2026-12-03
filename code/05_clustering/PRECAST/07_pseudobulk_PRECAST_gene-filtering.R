# Deferred downstream draft: not called by Stage02.
# Its filtering has NOT reproduced the historical ~12k gene set; validate before use.
args <- commandArgs(trailingOnly=TRUE)
if (length(args) != 3L) {
    stop("Usage: Rscript 07_pseudobulk_PRECAST_gene-filtering.R <assay_h5> <cluster_coldata> <cluster_column>")
}
h5_prefix <- sub("assays\\.h5$", "", basename(args[[1L]]))
cluster_column <- args[[3L]]
stopifnot(grepl("^precast_k[0-9]+_n[0-9]+$", cluster_column))

suppressPackageStartupMessages({
    library(SpatialExperiment)
    library(HDF5Array)
    library(scuttle)
    library(edgeR)
})
set.seed(123)
setAutoBlockSize(1e9)

# LOAD NORMALIZED SPE AND ONE INITIAL PRECAST RESULT #
spe <- loadHDF5SummarizedExperiment(dir=".", prefix=h5_prefix)
clus.df <- read.csv(args[[2L]], row.names=1, check.names=FALSE)
stopifnot(all(c("key", cluster_column) %in% colnames(clus.df)),
          !anyNA(clus.df$key), !anyDuplicated(clus.df$key),
          !anyNA(spe$key), !anyDuplicated(spe$key))
spot_index <- match(spe$key, clus.df$key)
if (anyNA(spot_index) || anyNA(clus.df[[cluster_column]][spot_index])) {
    stop("Every normalized SPE spot must have an assignment for ", cluster_column)
}
cluster_levels <- paste0("prc", sort(unique(as.integer(sub("^prc", "", clus.df[[cluster_column]][spot_index])))))
colData(spe)[[cluster_column]] <- factor(clus.df[[cluster_column]][spot_index], levels=cluster_levels)
stopifnot(!anyNA(colData(spe)[[cluster_column]]))



# PSEUDOBULK COUNTS BY SAMPLE AND INITIAL (UNANNOTATED) CLUSTER #

## A SingleCellExperiment avoids carrying spatial coordinates/images into pseudobulk.
sce <- SingleCellExperiment(assays=list(counts=counts(spe)), colData=colData(spe), rowData=rowData(spe))
spe_pseudo <- aggregateAcrossCells(sce,
    ids=colData(sce)[,c("sample_id", cluster_column),drop=FALSE],
    statistics="sum", store.number="nspots", use.assay.type="counts")
## This scuttle version appends grouping columns and names the count ncells.
colData(spe_pseudo) <- colData(spe_pseudo)[,!duplicated(colnames(colData(spe_pseudo)), fromLast=TRUE),drop=FALSE]
if (!"nspots" %in% colnames(colData(spe_pseudo)) && "ncells" %in% colnames(colData(spe_pseudo))) {
    colnames(colData(spe_pseudo))[colnames(colData(spe_pseudo)) == "ncells"] <- "nspots"
}
metadata_columns <- c("sample_id", "brnum", "MBv_sample", "dx", "sex", "age", "RIN", "batch", "slide", cluster_column, "nspots")
stopifnot(all(c("sample_id",cluster_column,"nspots") %in% colnames(colData(spe_pseudo))))
metadata_columns <- intersect(metadata_columns,colnames(colData(spe_pseudo)))
colData(spe_pseudo) <- colData(spe_pseudo)[,metadata_columns,drop=FALSE]
if ("dx" %in% colnames(colData(spe_pseudo))) {
    spe_pseudo$dx <- factor(spe_pseudo$dx, levels=c("NTC", "MDD", "BD"))
}
spe_pseudo$unfiltered_library_size <- colSums(counts(spe_pseudo))
cat("Pseudobulk dimensions:", dim(spe_pseudo), "\n")


# IDENTIFY THE MBV EXPRESSION FILTER SET BEFORE MITOCHONDRIAL REMOVAL #
rowData(spe_pseudo)$high_expr_group_sample_id <- filterByExpr(spe_pseudo, group=spe_pseudo$sample_id)
rowData(spe_pseudo)$high_expr_group_cluster <- filterByExpr(spe_pseudo, group=colData(spe_pseudo)[[cluster_column]])
keep.genes <- rowData(spe_pseudo)$high_expr_group_sample_id & rowData(spe_pseudo)$high_expr_group_cluster
print(with(as.data.frame(rowData(spe_pseudo)), table(high_expr_group_sample_id, high_expr_group_cluster)))
cat("Genes passing both edgeR filters:", sum(keep.genes), "\n")
if (!any(keep.genes)) stop("No genes pass the pseudobulk expression filters.")
spe_pseudo <- spe_pseudo[keep.genes,]


# CALCULATE QC, REMOVE MITOCHONDRIAL GENES, AND NORMALIZE #
mito <- grepl("MT-", rowData(spe_pseudo)$gene_name)
ribo <- grepl("RPS|RPL", rowData(spe_pseudo)$gene_name)
spe_pseudo <- addPerCellQC(spe_pseudo, subsets=list(mito=which(mito), ribo=which(ribo)))
spe_pseudo <- spe_pseudo[!mito,]
if (nrow(spe_pseudo) < 2L || any(colSums(counts(spe_pseudo)) <= 0)) {
    stop("Insufficient genes or empty pseudobulk libraries after mitochondrial removal.")
}
dge <- calcNormFactors(DGEList(counts=counts(spe_pseudo)))
normalized_counts <- cpm(dge, log=TRUE, prior.count=2)
dimnames(normalized_counts) <- dimnames(spe_pseudo)
logcounts(spe_pseudo) <- normalized_counts
## Log-CPM can legitimately be negative; require finite values, not positivity.
stopifnot(all(is.finite(logcounts(spe_pseudo))))


save(spe_pseudo, file=paste0("spe_pseudo_",cluster_column,".Rdata"))
cat("Saved deferred sample-by-cluster pseudobulk draft for ",cluster_column,"\n")
