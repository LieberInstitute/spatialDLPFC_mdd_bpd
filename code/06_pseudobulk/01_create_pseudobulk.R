args <- commandArgs(trailingOnly=TRUE)
if (length(args) != 2L) {
    stop("Usage: Rscript 01_create_pseudobulk.R <assay_h5> <annotation>")
}
h5_prefix <- sub("assays\\.h5$", "", basename(args[[1L]]))
annotation <- args[[2L]]

suppressPackageStartupMessages({
    library(SpatialExperiment)
    library(HDF5Array)
    library(DelayedArray)
    library(SingleCellExperiment)
    library(scuttle)
})
set.seed(123)
setAutoBlockSize(1e9)


# LOAD ANNOTATED SPE AND SELECT SPOTS WITH DOMAIN LABELS #

spe <- loadHDF5SummarizedExperiment(dir=".", prefix=h5_prefix)
stopifnot(all(c("sample_id",annotation) %in% colnames(colData(spe))))
## Preserve the Stage02 annotation order, including levels absent from this subset.
annotation_levels <- levels(colData(spe)[[annotation]])
if (is.null(annotation_levels)) annotation_levels <- levels(factor(colData(spe)[[annotation]]))
keep_spots <- !is.na(colData(spe)[[annotation]])
cat("\nSpots excluded for missing",annotation,"labels:",sum(!keep_spots),"\n")
if (!any(keep_spots)) stop("No spots have labels for ",annotation)
spe <- spe[,keep_spots]
stopifnot(!anyNA(spe$sample_id))


# PSEUDOBULK COUNTS BY SAMPLE AND ANNOTATION #

metadata_columns <- c("sample_id","brnum","MBv_sample","dx","sex",
  "age","RIN",
  "batch","slide",
  annotation)
missing_columns <- setdiff(metadata_columns,colnames(colData(spe)))
if (length(missing_columns)) {
    stop("Required colData columns are missing: ",paste(missing_columns,collapse=", "))
}

ids <- colData(spe)[,c("sample_id",annotation),drop=FALSE]

## Keep delayed counts; spatial coordinates, images, logcounts, and reduced dims are not needed in a sample-by-domain SingleCellExperiment.
sce <- SingleCellExperiment(assays=list(counts=counts(spe)),
    rowData=rowData(spe),
    colData=colData(spe)[,setdiff(metadata_columns,c("sample_id",annotation)),drop=FALSE],
    metadata=metadata(spe))


cat(format(Sys.time()),"Pseudobulk counts by sample_id and",annotation,"\n")
se_pseudo <- aggregateAcrossCells(sce,ids=ids,
    statistics="sum",store.number="nobs",use.assay.type="counts")
## Preserve feature metadata, which is not retained by all scuttle versions.
rowData(se_pseudo) <- rowData(sce)
if (!"nobs" %in% colnames(colData(se_pseudo)) && "ncells" %in% colnames(colData(se_pseudo))) {
    colnames(colData(se_pseudo))[colnames(colData(se_pseudo))=="ncells"] <- "nobs"
}
colData(se_pseudo) <- colData(se_pseudo)[,c(metadata_columns,"nobs"),drop=FALSE]
se_pseudo$sex <- factor(se_pseudo$sex,levels=c("F","M"))
colData(se_pseudo)[[annotation]] <- factor(colData(se_pseudo)[[annotation]],levels=annotation_levels)
if ("dx" %in% colnames(colData(se_pseudo))) {
    se_pseudo$dx <- factor(se_pseudo$dx,levels=c("NTC","MDD","BD"))
}
## Shared downstream processing uses nobs for spots or nuclei.
metadata(se_pseudo) <- metadata(sce)
metadata(se_pseudo)$pseudobulk <- list(
    source="MBv",
    observation_unit="spot",
    grouping=c("sample_id",annotation)
)
cat(format(Sys.time()),"Pseudobulk aggregation complete:",dim(se_pseudo),"\n")


# SAVE PSEUDOBULK OBJECT #

output_prefix <- sub("postQC_norm_$","",h5_prefix)
output_file <- paste0(output_prefix,"pseudo_sample-",gsub("_","-",annotation),".Rdata")
save(se_pseudo,file=output_file)
cat("\nPseudobulk saved to:",output_file,"\n")

cat("\nReproducibility information:\n\n")
print(sessioninfo::session_info(info = c("platform", "packages", "external")))
