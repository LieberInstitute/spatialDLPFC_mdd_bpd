args <- commandArgs(trailingOnly=TRUE)
if (length(args)!=3L) {
    stop("Usage: Rscript 07_filter-normalize-QC_pseudobulk.R <normalized_pseudobulk> <annotation> <filter_json>")
}
annotation <- args[[2L]]

suppressPackageStartupMessages({
    library(SingleCellExperiment)
    library(edgeR)
    library(scater)
    library(jsonlite)
})


# RESTORE THE STATE AFTER UNFILTERED PCA #

load(args[[1L]])
assign(".Random.seed",RNG.seed,envir=.GlobalEnv)
filter_settings <- fromJSON(args[[3L]])
stopifnot(all(c(annotation,"detected") %in% colnames(colData(se_pseudo))),
          !anyNA(se_pseudo$detected),
          is.logical(rowData(se_pseudo)$SVG),!anyNA(rowData(se_pseudo)$SVG))


# FILTER OBSERVATIONS USING THE EXISTING QC METRICS #

n_before <- ncol(se_pseudo)
keep <- se_pseudo$detected > filter_settings$min_detected
for (label in names(filter_settings$min_detected_by_annotation)) {
    in_group <- colData(se_pseudo)[[annotation]] %in% label
    keep[in_group] <- keep[in_group] & se_pseudo$detected[in_group] > filter_settings$min_detected_by_annotation[[label]]
}
print(table(annotation=colData(se_pseudo)[[annotation]],keep=keep))
if (sum(keep)<2L) stop("Fewer than two pseudobulk groups pass the observation filters.")
se_pseudo <- se_pseudo[,keep]
metadata(se_pseudo)$pseudobulk$filtering <- c(filter_settings,list(n_before=n_before,n_after=ncol(se_pseudo)))
cat("\nPseudobulk groups retained:",ncol(se_pseudo),"of",n_before,"\n")


# RENORMALIZE AND RECOMPUTE PCA WITHOUT REFILTERING GENES OR QC METRICS #

tmp <- calcNormFactors(se_pseudo)
x <- cpm(tmp,log=TRUE,prior.count=2)
stopifnot(all(is.finite(x)))
if(min(x)>0) warning("Minimum logCPM value is positive, which may indicate an issue with the normalization.")
dimnames(x) <- dimnames(se_pseudo)
logcounts(se_pseudo) <- x

n1663.ids <- rownames(se_pseudo)[rowData(se_pseudo)$SVG]
se_pseudo <- runPCA(se_pseudo,subset_row=n1663.ids,exprs_values="logcounts",name="PCA_1663")
RNG.seed <- .Random.seed

output_file <- sub("_norm\\.Rdata$","_norm-filt.Rdata",basename(args[[1L]]))
save(se_pseudo,RNG.seed,file=output_file)

cat("\nReproducibility information:\n\n")
print(sessioninfo::session_info(info = c("platform", "packages", "external")))
