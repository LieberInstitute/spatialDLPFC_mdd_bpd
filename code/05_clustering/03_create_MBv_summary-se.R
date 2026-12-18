args <- commandArgs(trailingOnly=TRUE)
if (length(args)!=2L) {
    stop("Usage: Rscript 03_create_per-sample_summary-se.R <assay_h5> <aggregation_functions>")
}
h5_prefix <- sub("assays\\.h5$","",basename(args[[1L]]))
output_prefix <- sub("postQC_norm_$","",h5_prefix)

suppressPackageStartupMessages({
    library(SpatialExperiment)
    library(HDF5Array)
    library(SingleCellExperiment)
    library(DelayedArray)
    library(scuttle)
})
set.seed(123)
setAutoBlockSize(1e9)

source(args[[2L]])

spe <- loadHDF5SummarizedExperiment(dir=dirname(args[[1L]]), prefix=h5_prefix)

## Prepare various metadata
metadata_columns <- c("brnum","MBv_sample","dx","sex",
  "age","RIN",
  "batch","slide")
missing_columns <- setdiff(c("sample_id","domain_sp","domain_ct",metadata_columns),colnames(colData(spe)))
if (length(missing_columns)) {
    stop("Required colData columns are missing: ",paste(missing_columns,collapse=", "))
}

ids1 <- colData(spe)[,c("sample_id"),drop=FALSE]
ids2 <- colData(spe)[,c("domain_sp"),drop=FALSE]
ids3 <- colData(spe)[,c("domain_ct"),drop=FALSE]

## Convert to SingleCellExperiment for simpler pseudobulk aggregation.
sce <- SingleCellExperiment(assays=list(logcounts=logcounts(spe)),
    rowData=rowData(spe),
    colData=colData(spe)[,metadata_columns,drop=FALSE],
    metadata=metadata(spe))

## Create a function that evaluates ids for NA to determine keep, then aggregates and factor processes aggregated se
aggregateSCE <- function(.sce, .ids) {
    if(any(colSums(is.na(.ids))>0)) {
        keep_spots <- rowSums(is.na(.ids))==0
        .sce = .sce[,keep_spots]
        .ids = .ids[keep_spots,,drop=FALSE]
    }
    if (!ncol(.sce)) stop("No observations remain for grouping by ",paste(colnames(.ids),collapse=", "))
    .se_summ <- aggregateAcrossCells(.sce,ids=.ids,
        statistics=c("mean","prop.detected"),use.assay.type="logcounts",store.number="nobs")
    .se_summ <- SummarizedExperiment(assays=assays(.se_summ),rowData=rowData(.sce),
        colData=colData(.se_summ),metadata=metadata(.se_summ))
    ## Fix column name for number of observations if necessary.
    if (!"nobs" %in% colnames(colData(.se_summ)) && "ncells" %in% colnames(colData(.se_summ))) {
        colnames(colData(.se_summ))[colnames(colData(.se_summ))=="ncells"] <- "nobs"
    }
    ## Reorder colData columns
    colData(.se_summ) <- colData(.se_summ)[,c(colnames(.ids),setdiff(colnames(colData(.se_summ)), c(colnames(.ids),"nobs")),"nobs"),drop=FALSE]
    ## Maintain consistent factor levels.
    .se_summ$sex <- factor(.se_summ$sex,levels=c("F","M"))
    .se_summ$dx <- factor(.se_summ$dx,levels=c("NTC","MDD","BD"))
    make_factor <- colnames(.ids)[vapply(as.list(.ids),is.factor,logical(1))]
    for (column in make_factor) {
        colData(.se_summ)[[column]] <- factor(colData(.se_summ)[[column]],levels=levels(.ids[[column]]))
    }
    colnames(.se_summ) <- do.call(paste,c(as.data.frame(colData(.se_summ)[,colnames(.ids),drop=FALSE]),sep="_"))
    stopifnot(!anyDuplicated(colnames(.se_summ)))
    return(.se_summ)
}

cat(format(Sys.time()),"Aggregate logcounts by:", paste(colnames(ids1), collapse=", "),"\n")
se_summ <- aggregateSCE(sce, ids1)
cat("\nTotal spots aggregated:", sum(se_summ$nobs),"\n")
print(dim(se_summ))
print(colSums(!is.na(colData(se_summ))))
save(se_summ,file=paste0(output_prefix,"summarized_sample.Rdata"))

cat("\n\n")
cat(format(Sys.time()),"Aggregate logcounts by:", paste(colnames(ids2), collapse=", "),"\n")
se_summ <- aggregateSCE(sce, ids2)
cat("\nTotal spots aggregated:", sum(se_summ$nobs),"\n")
print(dim(se_summ))
print(colSums(!is.na(colData(se_summ))))
save(se_summ,file=paste0(output_prefix,"summarized_domain-sp.Rdata"))

cat("\n\n")
cat(format(Sys.time()),"Aggregate logcounts by:", paste(colnames(ids3), collapse=", "),"\n")
se_summ <- aggregateSCE(sce, ids3)
cat("\nTotal spots aggregated:", sum(se_summ$nobs),"\n")
print(dim(se_summ))
print(colSums(!is.na(colData(se_summ))))
save(se_summ,file=paste0(output_prefix,"summarized_domain-ct.Rdata"))

cat("\nReproducibility information:\n\n")
print(sessioninfo::session_info(info = c("platform", "packages", "external")))
