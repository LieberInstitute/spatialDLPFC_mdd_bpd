args <- commandArgs(trailingOnly=TRUE)
if (length(args) != 1L || !file.exists(args[[1L]])) {
    stop("Usage: Rscript inspect_h5ad.R <reference.h5ad>")
}
suppressPackageStartupMessages(library(rhdf5))
h5_file <- normalizePath(args[[1L]], mustWork=TRUE)
cat("Input:", h5_file, "\nFile bytes:", file.info(h5_file)$size, "\n")
cat("Started:", format(Sys.time()), "\n")

# h5ls inspects object metadata; it does not read the large expression arrays.
listing <- h5ls(h5_file, recursive=TRUE, all=TRUE)
write.csv(listing, "h5ad_structure.csv", row.names=FALSE)
cat("\nHDF5 objects (full listing saved in h5ad_structure.csv):\n")
print(listing, row.names=FALSE)
paths <- ifelse(listing$group == "/", paste0("/", listing$name),
                paste0(listing$group, "/", listing$name))
summary <- list(file=h5_file, file_bytes=file.info(h5_file)$size)
for (path in c("/", "/X", "/raw", "/raw/X", "/obs", "/var", "/raw/var", "/layers")) {
    if (path != "/" && !path %in% paths) next
    attrs <- h5readAttributes(h5_file, path)
    cat("\nAttributes:", path, "\n")
    # AnnData encoding, sparse shape, and dataframe index/column names.
    str(attrs, max.level=1, vec.len=20)
    summary[[path]] <- attrs
}

# Read at most 16 entries from selected one-dimensional datasets. Never read
# an entire X, sparse data/indices/indptr vector, or dense expression matrix.
previews <- list()
for (parent in c("/X", "/raw/X", "/obs", "/var", "/raw/var")) {
    entries <- which(listing$group == parent & listing$otype == "H5I_DATASET")
    if (parent %in% c("/obs", "/var", "/raw/var")) {
        attrs <- summary[[parent]]
        index_name <- attrs[["_index"]]
        wanted <- unique(c("_index", "index", index_name, "gene_ids", "gene_name", "n_cells"))
        entries <- entries[listing$name[entries] %in% wanted]
    } else {
        entries <- entries[listing$name[entries] %in% c("data", "indices", "indptr")]
    }
    for (i in entries) {
        dims <- as.numeric(strsplit(gsub(" ", "", listing$dim[[i]]), "x", fixed=TRUE)[[1L]])
        if (length(dims) != 1L || is.na(dims) || dims < 1) next
        value <- h5read(h5_file, paths[[i]], index=list(seq_len(min(16L, dims))))
        previews[[paths[[i]]]] <- value
        cat("\nBounded preview:", paths[[i]], "\n"); print(value)
    }
}
summary$previews <- previews
saveRDS(summary, "h5ad_structure_summary.rds")
h5closeAll()
cat("\nCompleted:", format(Sys.time()), "\n")
print(sessionInfo())
