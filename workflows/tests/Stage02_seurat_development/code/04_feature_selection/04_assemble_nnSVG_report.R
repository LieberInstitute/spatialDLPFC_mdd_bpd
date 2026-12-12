args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 2L) {
    stop("Usage: Rscript assemble_nnSVG_report.R <sample_manifest> <sample_metrics_dir>")
}
manifest_file <- args[[1L]]
metrics_dir <- args[[2L]]


# LOAD EXPECTED SAMPLES AND PER-SAMPLE RUN METRICS #

manifest <- read.csv(manifest_file)
stopifnot(all(c("sample_id", "nnSVG_seed") %in% colnames(manifest)),
          nrow(manifest) > 0L, !anyNA(manifest$sample_id),
          !anyDuplicated(manifest$sample_id), !anyNA(manifest$nnSVG_seed))
columns <- c("sample_id", "nnSVG_seed", "n_rows", "n_cols", "min.genes_per.spot",
             "min.spots_per.gene", "exit_status", "error_desc")
metrics_files <- list.files(metrics_dir, pattern="^nnSVG_run_specifics[.]tsv$",
                            recursive=TRUE, full.names=TRUE)
metrics <- lapply(metrics_files, function(x) {
    df <- read.delim(x, check.names=FALSE, stringsAsFactors=FALSE)
    if (nrow(df) != 1L || !all(columns %in% colnames(df))) {
        stop("Expected one complete metrics row in ", x, ". Missing columns: ",
             paste(setdiff(columns, colnames(df)), collapse=", "))
    }
    df[,columns,drop=FALSE]
})
metrics <- do.call(rbind, metrics)
if (is.null(metrics) || anyNA(metrics$sample_id) || anyDuplicated(metrics$sample_id) ||
    !setequal(manifest$sample_id, metrics$sample_id)) {
    stop("Run report requires exactly one metrics row for every manifest sample. Missing: ",
         paste(setdiff(manifest$sample_id, metrics$sample_id), collapse=", "),
         "; unexpected: ", paste(setdiff(metrics$sample_id, manifest$sample_id), collapse=", "))
}
metrics <- metrics[match(manifest$sample_id, metrics$sample_id),,drop=FALSE]


# VALIDATE AND SAVE THE COMPLETED REPORT SNAPSHOT #

if (anyNA(metrics$exit_status) || any(metrics$exit_status != 0) ||
    any(!is.finite(metrics$n_cols)) || any(metrics$n_cols <= 0) ||
    any(metrics$n_cols != floor(metrics$n_cols))) {
    stop("Completed run report requires successful nnSVG tasks with positive integer n_cols.")
}
if (!identical(as.integer(metrics$nnSVG_seed), as.integer(manifest$nnSVG_seed))) {
    stop("nnSVG seeds do not match the preparation manifest.")
}
write.csv(metrics, "nnSVG_run_specifics_complete.csv", row.names=FALSE, na="NA")
cat("Assembled completed nnSVG report for", nrow(metrics), "samples.\n")

cat("\nReproducibility information:\n\n")
print(sessioninfo::session_info(info = c("platform", "packages", "external")))
