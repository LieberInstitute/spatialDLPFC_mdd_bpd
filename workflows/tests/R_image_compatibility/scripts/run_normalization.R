args <- commandArgs(trailingOnly=TRUE)
stopifnot(length(args)==2L)
suppressPackageStartupMessages({library(SingleCellExperiment);library(scuttle)})
set.seed(123)
x <- readRDS(args[[1L]])
stopifnot(identical(x$sample_id,args[[2L]]))
spe <- SingleCellExperiment(assays=list(counts=x$counts))
# Check fresh factor computation and normalization under both images.
spe <- computeLibraryFactors(spe)
spe <- logNormCounts(spe)
sample_size_factors <- sizeFactors(spe)
sample_logcounts <- as.matrix(logcounts(spe))
# Match the saved 119-sample rebuild centering for reference-output validation.
sizeFactors(spe) <- x$reference_size_factors
spe <- logNormCounts(spe,center.size.factors=FALSE)
actual <- as.matrix(logcounts(spe)); expected <- as.matrix(x$reference_logcounts)
result <- list(sample_id=x$sample_id,genes=rownames(spe),spots=colnames(spe),
    sample_size_factors=sample_size_factors,sample_logcounts=sample_logcounts,
    reference_scale_logcounts=actual,reference_exact=identical(actual,expected),
    reference_n_different=sum(actual!=expected),reference_max_abs=max(abs(actual-expected)))
saveRDS(result,paste0(x$sample_id,".rds"))
print(sessionInfo())
