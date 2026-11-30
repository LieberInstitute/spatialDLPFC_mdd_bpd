args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 3L) {
    stop("Usage: Rscript 05_smooth_PRECAST.R <assay_h5> <cluster_coldata> <smoother_script>")
}
h5_prefix <- sub("assays\\.h5$", "", basename(args[[1L]]))

suppressPackageStartupMessages({
    library(SpatialExperiment)
    library(HDF5Array)
})
set.seed(123)
source(args[[3L]])


# LOAD ANNOTATED CLUSTERS #

clus.df <- read.csv(args[[2L]], row.names=1, check.names=FALSE)
cluster_column <- "precast_k9_n1663_f"
smoothed_column <- "smoothed_k9_n1663_f"
if (!cluster_column %in% colnames(clus.df)) {
    warning("Skipping smoothing: ", cluster_column, " is absent. The published smoothing requires K=9, n1663 annotations.")
    write.csv(clus.df, "colData_clusters.csv", row.names=TRUE)
    quit(save="no", status=0)
}
spe <- loadHDF5SummarizedExperiment(dir=".", prefix=h5_prefix)
spot_index <- match(spe$key, clus.df$key)
if (anyNA(spot_index)) stop("Normalized SPE spots are missing from cluster metadata.")


# DEFINE SMOOTHING SENSITIVITIES FOR FIRST AND SECOND PASS # 

props_first <- c("GABA"=.05, "L1"=.8, "L2"=.8, "L3.4"=.8, "L5"=.8,
                 "L6"=.8, "low UMI"=.05, "Mng"=.8, "WM"=.4)
props_second <- c("GABA"=.05, "L1"=.4, "L2"=.5, "L3.4"=.5, "L5"=.5,
                  "L6"=.5, "low UMI"=.05, "Mng"=.4, "WM"=.4)
labels <- clus.df[[cluster_column]][spot_index]
clus.df[[smoothed_column]] <- NA_character_


# SMOOTH EACH SAMPLE IN TWO PASSES #

for (sample_id in unique(spe$sample_id)) {
    cat(format(Sys.time()), "Smoothing PRECAST sample:", sample_id, "\n")
    sample_index <- which(spe$sample_id == sample_id)
    locs <- spatialCoords(spe)[sample_index,,drop=FALSE]
    if (nrow(locs) <= 10L || anyNA(locs) || any(!is.finite(locs))) {
        stop("Sample ", sample_id, " requires more than 10 spots with finite spatial coordinates.")
    }
    ## Character labels ensure the smoother selects thresholds by label name.
    first_pass <- smoother(labels_curr=as.character(labels[sample_index]), locs=locs,
                           props=props_first, k=10, max_iter=2)
    second_pass <- smoother(labels_curr=first_pass, locs=locs,
                            props=props_second, k=6, max_iter=2)
    clus.df[[smoothed_column]][spot_index[sample_index]] <- as.character(second_pass)
}


# SAVE ALL METADATA WITH SMOOTHED LABELS #

print(table(clus.df[[smoothed_column]], useNA="ifany"))
clus.df$domain_sp = ifelse(clus.df[[smoothed_column]] %in% c("GABA", "low UMI", "Mng"), 
    paste0("dropped.", gsub(" ", "",clus.df[[smoothed_column]])), 
    clus.df[[smoothed_column]])
write.csv(clus.df, "colData_clusters.csv", row.names=TRUE)
cat("Saved updated colData to: colData_clusters.csv\n")
