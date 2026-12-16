args <- commandArgs(trailingOnly=TRUE)
if (length(args)!=1L) {
    stop("Usage: Rscript TMP_export_rowData_GEO-reference.R <se_rds>")
}

suppressPackageStartupMessages({
    library(SpatialExperiment)
    library(HDF5Array)
})


# TEMPORARY GEO FEATURES REFERENCE: EXPORT GENE METADATA ONLY #

## Read the metadata RDS without loading or rewriting the HDF5 assays.
spe <- readRDS(args[[1L]])
rdata <- as.data.frame(rowData(spe))
stopifnot(is.logical(rdata$SZBD.filtered_genes),
          length(rdata$SZBD.filtered_genes)==nrow(spe),
          !anyNA(rdata$SZBD.filtered_genes))
write.csv(rdata,"TMP_rowData_pseudobulk.csv",row.names=TRUE)
cat("\nExported",nrow(rdata),"genes with SZBD edgeR filter membership.\n")

cat("\nReproducibility information:\n\n")
print(sessioninfo::session_info(info = c("platform", "packages", "external")))
