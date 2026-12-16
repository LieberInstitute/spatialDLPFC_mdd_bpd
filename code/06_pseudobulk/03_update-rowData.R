args <- commandArgs(trailingOnly=TRUE)
if (length(args)!=2L) {
    stop("Usage: Rscript 03_update-rowData.R <se_rds> <szbd_gene_filter>")
}

suppressPackageStartupMessages({
    library(SpatialExperiment)
    library(HDF5Array)
})


# ADD THE SZBD FILTER WITHOUT LOADING OR REWRITING ASSAYS #

spe <- readRDS(args[[1L]])
if (!is.logical(rowData(spe)$SVG) || anyNA(rowData(spe)$SVG)) {
    stop("Stage02 SPE rowData must contain non-missing logical SVG membership. Rerun the final Stage02 SPE update first.")
}
gene_filter <- readRDS(args[[2L]])
rowData(spe)$high_expr_SZBDMultiseq <- rownames(spe) %in% gene_filter$gene_ids
## Store filter provenance; gene membership is retained in rowData.
metadata(spe)$pseudobulk_gene_filter <- gene_filter[setdiff(names(gene_filter),"gene_ids")]
cat("\nSZBD eligible genes present in the SPE:",sum(rowData(spe)$high_expr_SZBDMultiseq),"\n")
cat("SZBD eligible genes absent from the SPE:",length(setdiff(gene_filter$gene_ids,rownames(spe))),"\n")


# SAVE ONLY A NEW TASK-LOCAL RDS #

output_rds <- basename(args[[1L]])
output_link <- Sys.readlink(output_rds)
if (identical(normalizePath(args[[1L]]),normalizePath(output_rds,mustWork=FALSE)) ||
    (!is.na(output_link) && nzchar(output_link))) {
    stop("The updated RDS must not overwrite an input file or upstream symlink.")
}
base::saveRDS(spe,file=output_rds)

cat("\nReproducibility information:\n\n")
print(sessioninfo::session_info(info = c("platform", "packages", "external")))
