args <- commandArgs(trailingOnly=TRUE)
stopifnot(length(args)==2L)
suppressPackageStartupMessages({library(SpatialExperiment);library(HDF5Array);library(Matrix)})
manifest <- read.csv(args[[1L]])
stopifnot(nrow(manifest)==7L,!anyDuplicated(manifest$sample_id))
prefix <- sub("assays\\.h5$","",basename(args[[2L]]))
spe <- loadHDF5SummarizedExperiment(".",prefix=prefix)
stopifnot(length(unique(spe$sample_id))==119L,!anyNA(sizeFactors(spe)),all(sizeFactors(spe)>0))
# Freeze the full-data post-QC gene filter and normalization scale.
# Refiltering genes or centering factors on seven samples would change the baseline.
for (id in manifest$sample_id) {
    idx <- which(as.character(spe$sample_id)==id)
    stopifnot(length(idx)>0L)
    payload <- list(sample_id=id,
        counts=as(counts(spe)[,idx,drop=FALSE],"dgCMatrix"),
        reference_logcounts=as(logcounts(spe)[,idx,drop=FALSE],"dgCMatrix"),
        reference_size_factors=sizeFactors(spe)[idx])
    saveRDS(payload,paste0(id,".input.rds"))
    rm(payload);gc()
}
print(sessionInfo())
