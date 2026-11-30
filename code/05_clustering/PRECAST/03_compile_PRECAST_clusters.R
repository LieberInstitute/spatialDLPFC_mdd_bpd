args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 4L) {
    stop("Usage: Rscript 03_compile_PRECAST_clusters.R <assay_h5> <seurat_dir> <k_values> <svg_gene_list>")
}
h5_prefix <- sub("assays\\.h5$", "", basename(args[[1L]]))
k_values <- as.integer(strsplit(args[[3L]], ",", fixed=TRUE)[[1L]])

suppressPackageStartupMessages({
    library(SpatialExperiment)
    library(HDF5Array)
    library(Seurat)
})


# LOAD FULL SPE METADATA AND PER-K CLUSTER LABELS #

spe <- loadHDF5SummarizedExperiment(dir=".", prefix=h5_prefix)
cdata <- as.data.frame(colData(spe))
stopifnot("key" %in% colnames(cdata), "remove_spots" %in% colnames(cdata),
          !anyNA(cdata$key), !anyDuplicated(cdata$key),
          is.logical(cdata$remove_spots), !anyNA(cdata$remove_spots))

geneList <- readRDS(args[[4L]])
cluster_columns <- paste0("precast_k", k_values, "_n", length(geneList$qual_genes))
expected_keys <- cdata$key[!cdata$remove_spots]
seurat_names <- paste0("srt_precast_k-", k_values, "_n", length(geneList$qual_genes), ".Rdata")
seurat_files <- list.files(args[[2L]], pattern="\\.Rdata$", full.names=TRUE)
if (!setequal(basename(seurat_files), seurat_names)) {
    stop("PRECAST Seurat files do not match the requested K values and SVG count.")
}


# MATCH CLUSTERS BY SPOT KEY, PRESERVING ALL SPE ROWS AND COLUMNS #

for (i in seq_along(cluster_columns)) {
    cluster_column <- cluster_columns[[i]]
    ## Isolate each load so only one integrated Seurat object is held at a time.
    model_env <- new.env(parent=baseenv())
    load(file.path(args[[2L]], seurat_names[[i]]), envir=model_env)
    if (!exists("seuInt", envir=model_env, inherits=FALSE)) {
        stop("Missing seuInt in ", seurat_names[[i]])
    }
    metadata <- model_env$seuInt@meta.data
    stopifnot("cluster" %in% colnames(metadata),
              !anyNA(rownames(metadata)), !anyDuplicated(rownames(metadata)),
              !anyNA(metadata$cluster))
    clusters <- data.frame(key=rownames(metadata), check.names=FALSE)
    clusters[[cluster_column]] <- paste0("prc", as.character(metadata$cluster))
    rm(metadata, model_env)
    gc(verbose=FALSE)
    if (!setequal(clusters$key, expected_keys)) {
        stop("PRECAST spot keys do not match the QC-retained SPE spots for ", cluster_column)
    }
    if (cluster_column %in% colnames(cdata)) {
        stop("Cluster column already exists in SPE metadata: ", cluster_column)
    }
    cdata[[cluster_column]] <- clusters[[cluster_column]][match(cdata$key, clusters$key)]
}

## QC-excluded spots are retained with NA cluster assignments.
write.csv(cdata, "colData_clusters.csv", row.names=TRUE)
cat("Saved", nrow(cdata), "spots and", length(cluster_columns), "PRECAST cluster columns.\n")
