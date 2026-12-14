args <- commandArgs(trailingOnly=TRUE)
if (length(args)!=2L) {
    stop("Usage: Rscript 00_subset-spe.R <assay_h5> <n_samples>")
}
n_samples <- as.integer(args[[2L]])
stopifnot(!is.na(n_samples),n_samples>0L)

suppressPackageStartupMessages({
    library(SpatialExperiment)
    library(HDF5Array)
})


# SELECT THE FIRST SAMPLES IN THE COMPLETED STAGE02 SPE #

h5_prefix <- sub("assays\\.h5$","",basename(args[[1L]]))
spe <- loadHDF5SummarizedExperiment(dir=dirname(args[[1L]]),prefix=h5_prefix)
sample_ids <- unique(as.character(spe$sample_id))
stopifnot(!anyNA(sample_ids),length(sample_ids)>=n_samples)
sample_ids <- head(sample_ids,n_samples)
cat("\nStage03 test samples, in SPE order:\n")
print(sample_ids)
spe <- spe[,spe$sample_id %in% sample_ids]
metadata(spe)$stage03_test <- list(sample_ids=sample_ids)


# WRITE A SMALL TASK-LOCAL HDF5 SPE, LEAVING STAGE02 UNCHANGED #

saveHDF5SummarizedExperiment(spe,dir=".",prefix=paste0("spe_n",n_samples,"_postQC_norm_"))

cat("\nReproducibility information:\n\n")
print(sessioninfo::session_info(info = c("platform", "packages", "external")))
