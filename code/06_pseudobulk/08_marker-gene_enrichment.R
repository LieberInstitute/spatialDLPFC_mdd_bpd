args <- commandArgs(trailingOnly=TRUE)
if (length(args)!=3L) {
    stop("Usage: Rscript 08_marker-gene_enrichment.R <filtered_pseudobulk> <annotation> <n_threads>")
}
pseudobulk_file <- args[[1L]]
annotation <- args[[2L]]
n_threads <- as.integer(args[[3L]])
stopifnot(!is.na(n_threads),n_threads>0L)

suppressPackageStartupMessages({
    library(SingleCellExperiment)
    library(limma)
    library(BiocParallel)
})
set.seed(123)


# LOAD FILTERED PSEUDOBULK AND SELECT THE HISTORICAL MODEL COVARIATES #

load(pseudobulk_file)
source <- metadata(se_pseudo)$pseudobulk$source
if (identical(source,"MBv")) {
    se_pseudo$pc3 <- reducedDim(se_pseudo,"PCA_1663")[,"PC3"]
    covars <- c("dx","sex","age","nobs","pc3")
} else if (identical(source,"SZBD_control")) {
    covars <- c("sex","age","nobs")
} else {
    stop("Pseudobulk source must be MBv or SZBD_control.")
}
stopifnot(all(c(annotation,"sample_id",covars) %in% colnames(colData(se_pseudo))))
colData(se_pseudo)[[annotation]] <- droplevels(factor(colData(se_pseudo)[[annotation]]))
cat("\nEnrichment model:",paste(c(annotation,covars),collapse=" + "),"\n")
cat("Block: sample_id; voom applied = FALSE\n")


# CREATE ONE CLUSTER-VERSUS-REST MODEL PER ANNOTATION LEVEL #

## Following the spatialLIBD approach to create contrast matrices.
cluster_idx <- split(seq_len(ncol(se_pseudo)),colData(se_pseudo)[[annotation]],drop=TRUE)
modelList <- lapply(cluster_idx,function(x) {
    res <- rep(0,ncol(se_pseudo))
    res[x] <- 1
    model.matrix(reformulate(c("res",covars)),data=colData(se_pseudo))
})


# ESTIMATE THE SHARED CORRELATION AND FIT LOGCOUNTS MODELS #

cor_mod <- model.matrix(reformulate(c(annotation,covars),intercept=FALSE),data=colData(se_pseudo))
corfit <- duplicateCorrelation(logcounts(se_pseudo),design=cor_mod,block=se_pseudo$sample_id)
fitList <- bplapply(modelList,function(x) {
    lmFit(logcounts(se_pseudo),design=x,block=se_pseudo$sample_id,correlation=corfit$consensus)
},BPPARAM=MulticoreParam(workers=n_threads))


# SAVE THE FIT LIST FOR DOWNSTREAM MARKER SUMMARIES #

output_prefix <- sub("_norm-filt\\.Rdata$","",basename(pseudobulk_file))
output_file <- paste0("lmFit-list_",output_prefix,"_covars-",paste(covars,collapse="-"),".rds")
saveRDS(fitList,file=output_file)
cat("\nEnrichment fit list saved to:",output_file,"\n")

cat("\nReproducibility information:\n\n")
print(sessioninfo::session_info(info = c("platform", "packages", "external")))
