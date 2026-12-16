args <- commandArgs(trailingOnly=TRUE)
if (length(args)!=2L) {
    stop("Usage: Rscript 03_update-SZBD-rowData.R <pseudobulk_file> <szbd_gene_filter>")
}

suppressPackageStartupMessages({
    library(SingleCellExperiment)
})


# ADD THE SHARED GENE FILTER TO EACH SZBD CONTROL ANNOTATION RUN #

load(args[[1L]])
gene_filter <- readRDS(args[[2L]])
rowData(se_pseudo)$high_expr_SZBDMultiseq <- rownames(se_pseudo) %in% gene_filter$gene_ids
## Store filter provenance; gene membership is retained in rowData.
metadata(se_pseudo)$pseudobulk_gene_filter <- gene_filter[setdiff(names(gene_filter),"gene_ids")]

## The input is staged under input/; save a new copy in the task root.
output_file <- basename(args[[1L]])
output_link <- Sys.readlink(output_file)
if (identical(normalizePath(args[[1L]]),normalizePath(output_file,mustWork=FALSE)) ||
    (!is.na(output_link) && nzchar(output_link))) {
    stop("The updated pseudobulk must not overwrite an input file.")
}
save(se_pseudo,file=output_file)

cat("\nReproducibility information:\n\n")
print(sessioninfo::session_info(info = c("platform", "packages", "external")))
