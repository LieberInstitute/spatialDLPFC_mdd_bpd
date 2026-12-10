args <- commandArgs(trailingOnly=TRUE)
if (length(args) != 3L) {
    stop("Usage: Rscript 08_MBv_seurat-processing.R <assay_h5> <rowdata_csv> <szbd_filtered_features>")
}
h5_prefix <- sub("assays\\.h5$","",basename(args[[1L]]))

suppressPackageStartupMessages({
    library(SpatialExperiment)
    library(HDF5Array)
    library(DelayedArray)
    library(Matrix)
    library(Seurat)
})
set.seed(123)
setAutoBlockSize(1e9)


# LOAD NORMALIZED SPE AND MATCH THE COMPREHENSIVE GENE TABLE #

spe <- loadHDF5SummarizedExperiment(dir=".",prefix=h5_prefix)
rdata <- read.csv(args[[2L]],row.names=1,check.names=FALSE)
stopifnot("MBv.filtered_genes" %in% colnames(rdata),
          is.logical(rdata$MBv.filtered_genes), !anyNA(rdata$MBv.filtered_genes))
normalize_id <- function(x) sub("\\.[0-9]+$","",as.character(x))
gene_ids <- normalize_id(rownames(rdata))
stopifnot(!anyNA(gene_ids), !anyDuplicated(gene_ids), all(nzchar(gene_ids)))
gene_index <- match(normalize_id(rownames(spe)),gene_ids)
if (anyNA(gene_index)) stop("Normalized SPE genes are missing from the rowData CSV.")
keep.genes <- rdata$MBv.filtered_genes[gene_index]
szbd_features <- read.csv(args[[3L]],check.names=FALSE)
stopifnot("featureid" %in% colnames(szbd_features))
szbd_ids <- normalize_id(szbd_features$featureid)
stopifnot(!anyNA(szbd_ids),all(nzchar(szbd_ids)))
mbv_gene_count <- sum(keep.genes)
keep.genes <- keep.genes & normalize_id(rownames(spe)) %in% szbd_ids
if (!any(keep.genes)) stop("No MBv-filtered genes overlap the SZBD filtered features.")
cat("Keeping",sum(keep.genes),"of",mbv_gene_count,
    "MBv-filtered genes after intersecting with SZBD filtered features.\n")

## Preserve SPE feature and spot order; rowData also contains excluded genes.
spe <- spe[keep.genes,]
rdata <- rdata[gene_index[keep.genes],,drop=FALSE]
print(dim(spe))


# USE GENE SYMBOLS AS SEURAT FEATURE NAMES AND RETAIN GENE IDS #

symbol_column <- if ("gene_name" %in% colnames(rdata)) "gene_name" else "symbol"
if (!symbol_column %in% colnames(rdata)) stop("rowData must contain gene_name or symbol.")
gene_symbols <- as.character(rdata[[symbol_column]])
if (anyNA(gene_symbols) || any(!nzchar(trimws(gene_symbols)))) {
    stop("Selected MBv genes have missing or empty gene symbols.")
}
## Apply Seurat's feature-name substitutions before making duplicate symbols unique.
## Keep distinct gene IDs as separate rows rather than combining their counts.
feature_names <- make.unique(gsub("[_|]","-",gene_symbols))
cat("Disambiguated",sum(duplicated(gsub("[_|]","-",gene_symbols))),"repeated feature names.\n")
rdata$featureid <- rownames(spe)
rdata$gene_symbol <- gene_symbols
rownames(rdata) <- feature_names


# REALIZE SPARSE COUNTS AND CREATE THE MBV SEURAT OBJECT #

cat(format(Sys.time()),"Realizing filtered counts as a sparse matrix\n")
sparse_matrix_counts <- as(counts(spe),"dgCMatrix")
rownames(sparse_matrix_counts) <- feature_names
cdata <- as.data.frame(colData(spe))
stopifnot(identical(rownames(cdata),colnames(sparse_matrix_counts)))
seu_mbv <- CreateSeuratObject(counts=sparse_matrix_counts, meta.data=cdata)
stopifnot(identical(rownames(seu_mbv[["RNA"]]),rownames(rdata)))
seu_mbv[["RNA"]] <- AddMetaData(object=seu_mbv[["RNA"]], metadata=rdata)
rm(sparse_matrix_counts,spe,rdata)
gc()


# SCT AND SEURAT PROCESSING #

cat(format(Sys.time()),"Running MBv SCTransform and PCA\n")
seu_mbv <- SCTransform(seu_mbv,ncells=10000, verbose=TRUE)
seu_mbv <- RunPCA(seu_mbv)
save(seu_mbv,file="seurat_MBv_processed-SCT.Rdata")

cat("\nReproducibility information:\n\n")
print(sessioninfo::session_info(info = c("platform", "packages", "external")))
