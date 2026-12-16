args <- commandArgs(trailingOnly=TRUE)
if (!length(args) %in% c(2L,3L)) {
    stop("Usage: Rscript 04_prepare_pseudobulk.R <se_rds> <run_json> [cluster_coldata]")
}

suppressPackageStartupMessages({
    library(SpatialExperiment)
    library(HDF5Array)
    library(jsonlite)
})
run <- fromJSON(args[[2L]])
annotation <- run$annotation
keep_labels <- unlist(run$keep_labels,use.names=FALSE)


# LOAD ONLY THE SERIALIZED SPE METADATA #

## Keep the relative assay links as saved by HDF5Array. No HDF5 file is needed
## in this task, and no assays are loaded, subset, or rewritten here.
spe <- readRDS(args[[1L]])
annotation_source <- "spe"


# RESOLVE THE REQUESTED ANNOTATION, ADDING FROM COLDATA #

if (!annotation %in% colnames(colData(spe))) {
    if (length(args)!=3L || !nzchar(args[[3L]])) {
        stop("Annotation ",annotation," is absent from the SPE and no Stage02 cluster CSV is available.")
    }
    clus.df <- read.csv(args[[3L]],row.names=1,check.names=FALSE)
    stopifnot(all(c("key",annotation) %in% colnames(clus.df)),
              !anyNA(clus.df$key), !anyDuplicated(clus.df$key))
    spot_index <- match(spe$key,clus.df$key)
    if (anyNA(spot_index)) stop("SPE spots are missing from the Stage02 cluster CSV.")
    colData(spe)[[annotation]] <- clus.df[[annotation]][spot_index]
    annotation_source <- "colData_clusters.csv"
}


# APPLY THE RUN'S LABEL SELECTION WITHOUT CHANGING ASSAY DIMENSIONS #

labels <- colData(spe)[[annotation]]
annotation_levels <- levels(labels)
if (length(keep_labels)) {
    ## Match alternate separators and lowUMI spelling, retaining YAML label names.
    normalize_labels <- function(x) {
        x <- gsub("/",".",as.character(x),fixed=TRUE)
        x[x %in% c("low UMI","lowUMI")] <- "low UMI"
        x
    }
    keep_matches <- normalize_labels(keep_labels)
    if (anyDuplicated(keep_matches)) stop("keep_labels contains equivalent labels for run ",run$id)
    labels <- keep_labels[match(normalize_labels(labels),keep_matches)]
    annotation_levels <- keep_labels
} else if (is.null(annotation_levels)) {
    annotation_levels <- levels(factor(labels))
}
if (!is.null(run$exclude)) {
    exclusion_annotation <- run$exclude$annotation
    if (!exclusion_annotation %in% colnames(colData(spe))) {
        if (length(args)!=3L) stop("Exclusion annotation requires the Stage02 cluster CSV: ",exclusion_annotation)
        clus.df <- read.csv(args[[3L]],row.names=1,check.names=FALSE)
        stopifnot(exclusion_annotation %in% colnames(clus.df), !anyDuplicated(clus.df$key))
        spot_index <- match(spe$key,clus.df$key)
        if (anyNA(spot_index)) stop("SPE spots are missing from the Stage02 cluster CSV.")
        exclusion_labels <- clus.df[[exclusion_annotation]][spot_index]
    } else {
        exclusion_labels <- colData(spe)[[exclusion_annotation]]
    }
    normalize_exclusion <- function(x) {
        x <- gsub("/",".",as.character(x),fixed=TRUE)
        x[x %in% c("low UMI","lowUMI","low.UMI")] <- "low UMI"
        x
    }
    if (anyNA(exclusion_labels)) stop("Missing exclusion labels for run ",run$id)
    excluded <- normalize_exclusion(exclusion_labels) %in% normalize_exclusion(unlist(run$exclude$labels))
    labels[excluded] <- NA
    cat("\nSpots excluded by",exclusion_annotation,":",sum(excluded),"\n")
}
colData(spe)[[annotation]] <- factor(labels,levels=annotation_levels)
if (all(is.na(colData(spe)[[annotation]]))) stop("No labeled observations remain for run ",run$id)
print(table(colData(spe)[[annotation]],useNA="ifany"))
metadata(spe)$pseudobulk <- list(
    id=run$id,
    annotation_column=annotation,
    annotation_source=annotation_source,
    keep_labels=keep_labels
)

if (!is.null(run$exclude)) metadata(spe)$pseudobulk$exclude <- run$exclude

# SAVE A TASK-LOCAL RDS, LEAVING THE UPSTREAM RDS AND HDF5 UNCHANGED #

## Nextflow stages the input under input/; save the new RDS in the task root.
## Do not use quickResave: its assay links can point back through upstream symlinks.
output_rds <- basename(args[[1L]])
output_link <- Sys.readlink(output_rds)
if (identical(normalizePath(args[[1L]]),normalizePath(output_rds,mustWork=FALSE)) ||
    (!is.na(output_link) && nzchar(output_link))) {
    stop("The prepared RDS must not overwrite an input file or upstream symlink.")
}
base::saveRDS(spe, file=output_rds)
cat("\nPrepared pseudobulk input for",run$id,":",output_rds,"\n")

cat("\nReproducibility information:\n\n")
print(sessioninfo::session_info(info = c("platform", "packages", "external")))
