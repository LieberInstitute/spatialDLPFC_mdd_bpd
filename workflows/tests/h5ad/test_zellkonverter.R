args <- commandArgs(trailingOnly=TRUE)
if (length(args) != 1L || !file.exists(args[[1L]])) {
    stop("Usage: Rscript test_zellkonverter.R <reference.h5ad>")
}
suppressPackageStartupMessages({
    library(zellkonverter)
    library(SingleCellExperiment)
    library(HDF5Array)
    library(rhdf5)
})
h5_file <- normalizePath(args[[1L]], mustWork=TRUE)
cat("Input:", h5_file, "\nStarted:", format(Sys.time()), "\n")
cat("zellkonverter version:", as.character(packageVersion("zellkonverter")), "\n")
print(sessionInfo())

# This is a FULL import, not a subset import. HDF5 backing is requested, but
# metadata/sparse conversion can still require substantial memory. Run only
# after the structure inspection; the submitter defaults to a 32 GB job.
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
# Read the raw sparse group explicitly: this native reader did not import raw/X.
# H5SparseMatrix transposes the H5AD CSR layout into genes-by-nuclei in R.
raw_time <- system.time({
    raw_counts <- H5SparseMatrix(h5_file, group="/raw/X")
})
cat("\nRAW MATRIX CONSTRUCTION TIMING\n"); print(raw_time)

read_index <- function(group) {
    index_name <- h5readAttributes(h5_file, group)[["_index"]]
    if (length(index_name) != 1L) stop("Missing dataframe index attribute: ", group)
    as.character(h5read(h5_file, paste0(group, "/", index_name)))
}
raw_genes <- read_index("/raw/var")
var_genes <- read_index("/var")
cell_ids <- read_index("/obs")
raw_gene_ids <- as.character(h5read(h5_file,"/raw/var/featureid"))
var_gene_ids <- as.character(h5read(h5_file,"/var/featureid"))
checks <- data.frame(check=character(), passed=logical())
record <- function(label, passed) {
    checks[nrow(checks)+1L,] <<- list(label,isTRUE(passed))
}
record("raw_dimensions", identical(dim(raw_counts),dim(sce)))
record("raw_and_var_gene_order", identical(raw_genes,var_genes))
record("raw_and_var_featureid_order", identical(raw_gene_ids,var_gene_ids))
record("imported_gene_order", identical(rownames(sce),raw_genes))
record("imported_cell_order", identical(colnames(sce),cell_ids))
record("unique_raw_genes", !anyNA(raw_genes) && !anyDuplicated(raw_genes))
record("unique_cell_ids", !anyNA(cell_ids) && !anyDuplicated(cell_ids))
record("n_cells_metadata_present", "n_cells" %in% colnames(rowData(sce)))
if ("n_cells" %in% colnames(rowData(sce))) {
    n_cells <- as.numeric(h5read(h5_file,"/var/n_cells"))
    record("n_cells_metadata_values", identical(as.numeric(rowData(sce)$n_cells), n_cells))
}
write.csv(checks,"raw_counts_checks.csv",row.names=FALSE)
if (!all(checks$passed)) {
    print(checks); stop("Raw counts or metadata alignment failed; see raw_counts_checks.csv.")
}

# Independently reconstruct eight bounded CSR rows (nuclei) with rhdf5. Compare
# all genes, including zeros, with the corresponding H5SparseMatrix columns.
# No full counts matrix or complete sparse data/index vector is loaded.
shape <- as.integer(h5readAttributes(h5_file,"/raw/X")$shape)
if (length(shape) != 2L || !identical(shape,rev(dim(raw_counts)))) {
    stop("Unexpected CSR shape/orientation.")
}
sample_cells <- unique(as.integer(round(seq(1L,shape[[1L]],length.out=8L))))
expected <- matrix(0,nrow=shape[[2L]],ncol=length(sample_cells))
for (j in seq_along(sample_cells)) {
    cell <- sample_cells[[j]]
    ptr <- as.numeric(h5read(h5_file,"/raw/X/indptr",index=list(c(cell,cell+1L))))
    n_entries <- ptr[[2L]]-ptr[[1L]]
    if (n_entries < 0 || n_entries > 100000L) stop("CSR row exceeds bounded-read limit.")
    if (n_entries == 0L) next
    index <- seq.int(ptr[[1L]]+1,ptr[[2L]])
    genes <- as.integer(h5read(h5_file,"/raw/X/indices",index=list(index)))+1L
    values <- as.numeric(h5read(h5_file,"/raw/X/data",index=list(index)))
    stopifnot(all(genes >= 1L & genes <= shape[[2L]]), !anyDuplicated(genes))
    expected[genes,j] <- values
}
preview_time <- system.time({
    observed <- as.matrix(raw_counts[,sample_cells,drop=FALSE])
})
record("sampled_raw_counts_exact", identical(as.numeric(observed),as.numeric(expected)))
record("sampled_raw_counts_nonnegative_integer", all(is.finite(observed)) &&
       all(observed >= 0 & observed == round(observed)))
write.csv(checks,"raw_counts_checks.csv",row.names=FALSE)
print(checks,row.names=FALSE)
if (!all(checks$passed)) stop("Raw-count verification failed; see raw_counts_checks.csv.")

# Attach lazily, preserving n_cells from var and cell metadata from the import.
assay(sce,"counts",withDimnames=FALSE) <- raw_counts
summary$raw_counts <- list(class=class(raw_counts),dimensions=dim(raw_counts),
    construction_timing=raw_time, verification_timing=preview_time,
    checks=checks, sampled_cell_indices=sample_cells,
    sampled_cell_ids=cell_ids[sample_cells],
    nonzero_preview=head(observed[observed > 0],20L))
cat("\nRAW COUNTS: attached as counts; eight sampled nuclei match direct CSR reads exactly.\n")
h5closeAll()

summary$session_info <- sessionInfo()
saveRDS(summary,"zellkonverter_summary.rds")
write.csv(data.frame(metric=c("elapsed_seconds","user_seconds","system_seconds"),
                     value=unname(import_time[c("elapsed","user.self","sys.self")])),
          "zellkonverter_timing.csv",row.names=FALSE)
cat("\nDiagnostic import and sampled raw-count checks completed.\n")
cat("Full-matrix equality and historical Seurat equivalence remain untested.\n")
cat("No full imported object was saved.\n")
cat("Completed:", format(Sys.time()), "\n")
