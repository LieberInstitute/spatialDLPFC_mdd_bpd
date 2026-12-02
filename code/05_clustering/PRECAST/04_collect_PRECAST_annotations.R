args <- commandArgs(trailingOnly=TRUE)
if (length(args) != 2L) {
    stop("Usage: Rscript 04_collect_PRECAST_annotations.R <cluster_coldata> <annotation_dir>")
}
clus.df <- read.csv(args[[1L]], row.names=1, check.names=FALSE)
stopifnot(!anyNA(clus.df$key), !anyDuplicated(clus.df$key))
cluster_columns <- grep("^precast_k[0-9]+_n[0-9]+$",colnames(clus.df),value=TRUE)
files <- list.files(args[[2L]], pattern="_annotations\\.csv$",full.names=TRUE)
expected_files <- paste0(cluster_columns,"_annotations.csv")
if (!setequal(basename(files),expected_files)) stop("Per-K annotation files do not match the PRECAST cluster columns.")
for (cluster_column in cluster_columns) {
    annotation_column <- paste0(cluster_column,"_f")
    result <- read.csv(file.path(args[[2L]],paste0(cluster_column,"_annotations.csv")),check.names=FALSE)
    stopifnot(identical(colnames(result),c("key",annotation_column)),
              !anyNA(result$key), !anyDuplicated(result$key), setequal(result$key,clus.df$key))
    result <- result[match(clus.df$key,result$key),,drop=FALSE]
    if (any(is.na(result[[annotation_column]]) != is.na(clus.df[[cluster_column]]))) {
        stop("Annotated and unannotated spot coverage differs for ",cluster_column)
    }
    clus.df[[annotation_column]] <- result[[annotation_column]]
}
write.csv(clus.df,"colData_clusters.csv",row.names=TRUE)
cat("Collected annotations for",length(cluster_columns),"PRECAST results.\n")
