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


# LOAD NORMALIZED SPE AND SUBSET GENES #

spe <- loadHDF5SummarizedExperiment(dir=".",prefix=h5_prefix)

## Subset genes by MBv filtered intersection with SZBD features
#### Load MBv filtered genes
rdata <- read.csv(args[[2L]],row.names=1,check.names=FALSE)

#### Get gene_ids to subset SPE
normalize_id <- function(x) sub("\\.[0-9]+$","",as.character(x))
gene_ids <- normalize_id(rownames(rdata))
keep.genes <- gene_ids[rdata$MBv.filtered_genes]
mbv_gene_count <- length(keep.genes)

#### Load SZBD filtered features
szbd_features <- read.csv(args[[3L]],check.names=FALSE)
szbd_ids <- normalize_id(szbd_features$featureid)

keep.genes <- intersect(szbd_ids, keep.genes)
cat("Keeping", length(keep.genes), "of", mbv_gene_count,
    "MBv-filtered genes after intersecting with SZBD filtered features.\n")

## Match feature order to original run
spe <- spe[match(keep.genes, normalize_id(rownames(spe))),]
rdata <- rdata[
    match(keep.genes, normalize_id(rownames(rdata))),,
    drop=FALSE
]

## Match spot order to original run
fix.order = order(paste(spe$batch, spe$sample_id, spe$array_col, spe$array_row))
spe <- spe[,fix.order]
print(dim(spe))


# USE GENE SYMBOLS AS SEURAT FEATURE NAMES AND RETAIN GENE IDS #

feature_names <- as.character(
    szbd_features$featurekey[match(keep.genes, szbd_ids)]
)
if (anyNA(feature_names) || any(!nzchar(trimws(feature_names)))) {
    stop("Selected MBv genes have missing or empty feature names.")
}

rdata$featureid <- rownames(spe)
rdata$gene_symbol <- feature_names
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