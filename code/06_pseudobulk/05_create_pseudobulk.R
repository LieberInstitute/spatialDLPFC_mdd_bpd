args <- commandArgs(trailingOnly=TRUE)
if (length(args) != 2L) {
    stop("Usage: Rscript 05_create_pseudobulk.R <assay_h5> <annotation>")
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

## Keep only spots with non-missing annotation labels for the specified annotation column.
#### Missing domain_sp/PRECAST annotation levels reflect dropped spots.
keep_spots <- !is.na(colData(spe)[[annotation]])
cat("\nSpots excluded for missing",annotation,"labels:",sum(!keep_spots),"\n")
if (!any(keep_spots)) stop("No spots have labels for ",annotation)
spe <- spe[,keep_spots]
stopifnot(!anyNA(spe$sample_id))


## Prepare various metadata
metadata_columns <- c("sample_id","brnum","MBv_sample","dx","sex",
  "age","RIN",
  "batch","slide",
  annotation)
missing_columns <- setdiff(metadata_columns,colnames(colData(spe)))
if (length(missing_columns)) {
    stop("Required colData columns are missing: ",paste(missing_columns,collapse=", "))
}

ids <- colData(spe)[,c("sample_id",annotation),drop=FALSE]

## Convert to SingleCellExperiment for simpler pseudobulk aggregation.
sce <- SingleCellExperiment(assays=list(counts=counts(spe)),
    rowData=rowData(spe),
    colData=colData(spe)[,setdiff(metadata_columns,c("sample_id",annotation)),drop=FALSE],
    metadata=metadata(spe))



# PSEUDOBULK COUNTS BY SAMPLE AND ANNOTATION #

cat(format(Sys.time()),"Pseudobulk counts by sample_id and",annotation,"\n")
se_pseudo <- aggregateAcrossCells(sce,ids=ids,
    statistics="sum",store.number="nobs",use.assay.type="counts")
cat(format(Sys.time()),"Pseudobulk aggregation complete:",dim(se_pseudo),"\n")

## Preserve feature metadata, which is not retained by all scuttle versions.
rowData(se_pseudo) <- rowData(sce)

## Fix column name for number of observations if necessary.
if (!"nobs" %in% colnames(colData(se_pseudo)) && "ncells" %in% colnames(colData(se_pseudo))) {
    colnames(colData(se_pseudo))[colnames(colData(se_pseudo))=="ncells"] <- "nobs"
}
colData(se_pseudo) <- colData(se_pseudo)[,c(metadata_columns,"nobs"),drop=FALSE]

## Maintain consistent factor levels.
se_pseudo$sex <- factor(se_pseudo$sex,levels=c("F","M"))
colData(se_pseudo)[[annotation]] <- factor(colData(se_pseudo)[[annotation]],levels=annotation_levels)
if ("dx" %in% colnames(colData(se_pseudo))) {
    se_pseudo$dx <- factor(se_pseudo$dx,levels=c("NTC","MDD","BD"))
}
colnames(se_pseudo) <- paste(se_pseudo$sample_id,colData(se_pseudo)[[annotation]],sep="_")
stopifnot(!anyDuplicated(colnames(se_pseudo)))

## Add pseudobulking to object metadata.
metadata(se_pseudo) <- metadata(sce)
metadata(se_pseudo)$pseudobulk$source <- "MBv"
metadata(se_pseudo)$pseudobulk$observation_unit <- "spot"
metadata(se_pseudo)$pseudobulk$grouping <- c("sample_id",annotation)


# SAVE PSEUDOBULK OBJECT #

output_prefix <- sub("postQC_norm_$","",h5_prefix)
run_id <- metadata(se_pseudo)$pseudobulk$id
if (is.null(run_id)) run_id <- gsub("_","-",annotation)
save(se_pseudo,file=paste0(output_prefix,"pseudo_sample-",run_id,".Rdata"))

cat("\nReproducibility information:\n\n")
print(sessioninfo::session_info(info = c("platform", "packages", "external")))
