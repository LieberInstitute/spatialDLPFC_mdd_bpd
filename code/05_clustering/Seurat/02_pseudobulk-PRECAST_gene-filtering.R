args <- commandArgs(trailingOnly=TRUE)
if (length(args) != 4L) {
    stop("Usage: Rscript 02_pseudobulk-PRECAST_gene-filtering.R <assay_h5> <cluster_coldata> <cluster_column> <szbd_filtered_features>")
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

## Exclude low-UMI spots using descriptive annotations, not raw prc IDs.
annotation_column <- paste0(cluster_column,"_f")
if (!annotation_column %in% colnames(clus.df)) stop("Missing annotations: ",annotation_column)
annotation_labels <- clus.df[[annotation_column]][spot_index]
if (anyNA(annotation_labels)) stop("Every normalized spot requires a PRECAST annotation.")
keep_spots <- annotation_labels != "low UMI"
cat("Removing",sum(!keep_spots),"low-UMI spots before pseudobulking.\n")
if (!any(keep_spots)) stop("No spots remain after excluding low UMI.")
spe <- spe[,keep_spots]



# PSEUDOBULK COUNTS BY SAMPLE AND INITIAL (UNANNOTATED) CLUSTER #

## A SingleCellExperiment avoids carrying spatial coordinates/images into pseudobulk.
sce <- SingleCellExperiment(assays=list(counts=counts(spe)), colData=colData(spe), rowData=rowData(spe))
cat(format(Sys.time()), "Aggregating sample-by-cluster counts for ",cluster_column,"\n")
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
cat(format(Sys.time()), "Pseudobulk aggregation complete:", dim(spe_pseudo), "\n")


# IDENTIFY THE MBV EXPRESSION FILTER SET BEFORE MITOCHONDRIAL REMOVAL #
rowData(spe_pseudo)$high_expr_group_sample_id <- filterByExpr(spe_pseudo, group=spe_pseudo$sample_id)
rowData(spe_pseudo)$high_expr_group_cluster <- filterByExpr(spe_pseudo, group=colData(spe_pseudo)[[cluster_column]])
keep.genes <- rowData(spe_pseudo)$high_expr_group_sample_id & rowData(spe_pseudo)$high_expr_group_cluster
print(with(as.data.frame(rowData(spe_pseudo)), table(high_expr_group_sample_id, high_expr_group_cluster)))
cat("Genes passing both edgeR filters:", sum(keep.genes), "\n")
if (!any(keep.genes)) stop("No genes pass the pseudobulk expression filters.")

# ADD THE MBV FILTER TO SZBD FEATURES, PRESERVING THEIR ROWS AND ORDER #

features <- read.csv(args[[4L]],check.names=FALSE)
if (!"featureid" %in% colnames(features)) stop("SZBD features must contain Ensembl IDs in featureid.")
feature_ids <- as.character(features$featureid)
if (anyNA(feature_ids) || any(!nzchar(feature_ids))) stop("SZBD feature IDs contain missing or empty values.")
## Match Ensembl IDs rather than potentially ambiguous gene symbols.
normalize_id <- function(x) sub("\\.[0-9]+$","",as.character(x))
mbv_ids <- normalize_id(rownames(spe_pseudo))
if (!any(normalize_id(feature_ids) %in% mbv_ids)) {
    stop("No SZBD feature IDs overlap the SRT gene IDs; check identifier conventions.")
}
features$MBv.filtered_genes <- normalize_id(feature_ids) %in% mbv_ids[keep.genes]
cat("SZBD features passing the MBv filter:",sum(features$MBv.filtered_genes),"of",nrow(features),"\n")
write.csv(features,"SZBDMultiseq_control-BD_filtered_features.csv",row.names=FALSE)
