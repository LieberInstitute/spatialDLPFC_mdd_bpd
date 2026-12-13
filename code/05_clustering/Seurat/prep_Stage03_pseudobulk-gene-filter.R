args <- commandArgs(trailingOnly=TRUE)
if (length(args) != 4L) {
    stop("Usage: Rscript prep_Stage03_pseudobulk-gene-filter.R <assay_h5> <rowdata_csv> <szbd_filtered_features> <szbd_filtered_observations>")
}
h5_prefix <- sub("assays\\.h5$","",basename(args[[1L]]))

suppressPackageStartupMessages({
    library(SpatialExperiment)
    library(HDF5Array)
})


# LOAD GENE METADATA AND THE NORMALIZED SPE SPOT COUNT #

rdata <- read.csv(args[[2L]],row.names=1,check.names=FALSE)
szbd.features <- read.csv(args[[3L]],check.names=FALSE)
szbd.obs <- read.csv(args[[4L]],check.names=FALSE)
## Load only the SPE metadata; do not realize counts or logcounts.
spe <- loadHDF5SummarizedExperiment(dir=".",prefix=h5_prefix)
stopifnot(ncol(spe)>0L, nrow(szbd.obs)>0L)


# ADD PROPORTIONAL GENE MEMBERSHIP FOR DOWNSTREAM PSEUDOBULKING #

normalize_id <- function(x) sub("\\.[0-9]+$","",as.character(x))
szbd_ids <- normalize_id(szbd.features$featureid)
stopifnot(!anyDuplicated(szbd_ids))
gene_index <- match(normalize_id(rownames(rdata)),szbd_ids)

prop_obs_SZBD <- (szbd.features$n_cells_filtered/nrow(szbd.obs))[gene_index]
## All QC-retained spots contribute, including low-UMI spots.
prop_obs_mbv <- rdata$n_spots/ncol(spe)

## Determine downstream pseudobulk filter for consistent layer-enrichment
#### Asynchronously checked that this filter includes all edgeR DE filtered genes for both MBv pseudobulk annotations 
rdata$pseudobulk_gene_filter <-
    (!is.na(prop_obs_SZBD) & prop_obs_SZBD > 0.005) | prop_obs_mbv > 0.001
cat("\nNumber of genes for downstream Stage03 pseudobulk filters:\n")
print(table(rdata$pseudobulk_gene_filter))
write.csv(rdata,basename(args[[2L]]),row.names=TRUE)

cat("\nReproducibility information:\n\n")
print(sessioninfo::session_info(info = c("platform", "packages", "external")))
