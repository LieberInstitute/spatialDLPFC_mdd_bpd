args <- commandArgs(trailingOnly=TRUE)
if (length(args) != 1L || !file.exists(args[[1L]])) {
    stop("Usage: Rscript test_zellkonverter.R <reference.h5ad>")
}
suppressPackageStartupMessages({
    library(zellkonverter)
    library(SingleCellExperiment)
})
h5_file <- normalizePath(args[[1L]], mustWork=TRUE)
cat("Input:", h5_file, "\nStarted:", format(Sys.time()), "\n")
cat("zellkonverter version:", as.character(packageVersion("zellkonverter")), "\n")
print(sessionInfo())

# This is a FULL import, not a subset import. HDF5 backing is requested, but
# metadata/sparse conversion can still require substantial memory. Run only
# after the structure inspection; the submitter defaults to a 350 GB job.
# The explicit native R reader avoids reticulate/Python environment creation.
import_time <- system.time({
    sce <- readH5AD(h5_file, reader="R", use_hdf5=TRUE, verbose=TRUE)
})
cat("\nIMPORT TIMING\n"); print(import_time)

# Inspect the actual returned representation rather than assuming raw/X maps
# to the main assay. Never realize or densify the full expression matrix.
summarize_sce <- function(x, label) {
    cat("\nOBJECT:", label, "\nDimensions:", dim(x), "\n")
    cat("Assays:", assayNames(x), "\n")
    cat("Cell metadata:", colnames(colData(x)), "\n")
    cat("Feature metadata:", colnames(rowData(x)), "\n")
    stopifnot(!is.null(rownames(x)), !is.null(colnames(x)),
              !anyNA(rownames(x)), !anyNA(colnames(x)),
              !anyDuplicated(rownames(x)), !anyDuplicated(colnames(x)))
    assays <- lapply(assayNames(x), function(name) {
        mat <- assay(x, name, withDimnames=FALSE)
        cat("Assay:", name, "Class:", class(mat), "Dimensions:", dim(mat), "\n")
        nr <- seq_len(min(5L, nrow(mat))); nc <- seq_len(min(5L, ncol(mat)))
        preview <- as.matrix(mat[nr,nc,drop=FALSE])
        print(preview)
        list(name=name, class=class(mat), dimensions=dim(mat), preview=preview)
    })
    list(label=label, dimensions=dim(x), assays=assays,
         first_gene_ids=head(rownames(x),20L), first_cell_ids=head(colnames(x),20L),
         feature_columns=colnames(rowData(x)), cell_columns=colnames(colData(x)),
         feature_preview=as.data.frame(head(rowData(x),5L)),
         cell_preview=as.data.frame(head(colData(x),5L)))
}
summary <- list(import_timing=import_time, main=summarize_sce(sce,"main"))
cat("\nAlternative experiments:", altExpNames(sce), "\n")
summary$alternative_experiments <- lapply(altExpNames(sce),function(name) {
    summarize_sce(altExp(sce,name), paste0("altExp:",name))
})
summary$metadata_names <- names(metadata(sce))
cat("\nOther metadata names:", summary$metadata_names, "\n")
summary$session_info <- sessionInfo()
saveRDS(summary,"zellkonverter_summary.rds")
write.csv(data.frame(metric=c("elapsed_seconds","user_seconds","system_seconds"),
                     value=unname(import_time[c("elapsed","user.self","sys.self")])),
          "zellkonverter_timing.csv",row.names=FALSE)
cat("\nDiagnostic import completed. Raw-count identity and historical Seurat equivalence\n")
cat("have NOT been established by this test. No full imported object was saved.\n")
cat("Completed:", format(Sys.time()), "\n")
