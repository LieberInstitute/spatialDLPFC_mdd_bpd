args <- commandArgs(trailingOnly=TRUE)
if (length(args) != 2L) {
    stop("Usage: Rscript 05_collect_PRECAST_annotations.R <cluster_coldata> <annotation_dir>")
}
clus.df <- read.csv(args[[1L]], row.names=1, check.names=FALSE)
stopifnot("key" %in% colnames(clus.df), !anyNA(clus.df$key), !anyDuplicated(clus.df$key))
cluster_columns <- grep("^precast_k[0-9]+_n[0-9]+$",colnames(clus.df),value=TRUE)
files <- list.files(args[[2L]], pattern="_cluster-annotations\\.csv$",full.names=TRUE)
expected_files <- paste0(cluster_columns,"_cluster-annotations.csv")
if (!length(cluster_columns) || !setequal(basename(files),expected_files)) {
    stop("Per-K annotation mappings do not match the PRECAST cluster columns.")
}


# APPLY EACH CLUSTER-TO-LABEL MAPPING, PRESERVING ALL SPOT ROWS #

for (cluster_column in cluster_columns) {
    annotation_column <- paste0(cluster_column,"_f")
    result <- read.csv(file.path(args[[2L]],paste0(cluster_column,"_cluster-annotations.csv")),check.names=FALSE)
    stopifnot(all(c("PRECAST_clus","annotation") %in% colnames(result)),
              !anyNA(result$PRECAST_clus), !anyDuplicated(result$PRECAST_clus),
              !anyNA(result$annotation), all(nzchar(trimws(result$annotation))))
    assigned <- !is.na(clus.df[[cluster_column]])
    if (!setequal(result$PRECAST_clus,unique(clus.df[[cluster_column]][assigned]))) {
        stop("Mapping cluster IDs do not match the assigned spots for ",cluster_column)
    }
    labels <- result$annotation[match(clus.df[[cluster_column]],result$PRECAST_clus)]
    if (any(is.na(labels) != !assigned)) {
        stop("Annotated and unannotated spot coverage differs for ",cluster_column)
    }
    ## The annotation CSV's row order records the biological ordering from process 04.
    ## Multiple raw clusters may legitimately share the same descriptive label.
    clus.df[[annotation_column]] <- factor(labels,levels=unique(result$annotation))
}
write.csv(clus.df,"colData_clusters.csv",row.names=TRUE)
cat("Collected annotations for",length(cluster_columns),"PRECAST results.\n")
