args <- commandArgs(trailingOnly=TRUE)
if (length(args)!=2L) {
    stop("Usage: Rscript 02_whole-tissue_model.R <prepared_pseudobulk> <model_json>")
}
suppressPackageStartupMessages({
	library(SingleCellExperiment)
	library(edgeR)
    library(limma)
    library(jsonlite)
})
set.seed(123)

## Read the model-specific options, not the union of covariates in the shared object.
run <- fromJSON(args[[2L]],simplifyVector=FALSE)
annotation <- run$annotation
covariates <- as.character(unlist(run$covariates,use.names=FALSE))
input <- new.env()
load(args[[1L]],envir=input)
se_pseudo <- input$se_pseudo
cdata <- as.data.frame(colData(se_pseudo))
stopifnot(all(c("sample_id","dx","sex",annotation,covariates) %in% colnames(cdata)))
if (anyDuplicated(covariates) || any(covariates %in% c("group","dx","sex",annotation))) {
    stop("Additional covariates must be distinct from the core diagnosis, sex and annotation terms.")
}
if (anyNA(cdata[,unique(c("sample_id","dx","sex",annotation,covariates)),drop=FALSE])) {
    stop("Missing values in requested model inputs.")
}


# BUILD THE WHOLE-TISSUE MODEL DESIGN #

cdata$group <- interaction(cdata$dx,cdata$sex)
print(table(cdata$group))
cdata[[annotation]] <- as.factor(cdata[[annotation]])

## Scale continuous covariates; retain the historical unscaled PC3.
scaled_covariates <- character()
for (i in covariates) {
    covar <- cdata[[i]]
    if (is.numeric(covar) && any(!is.finite(covar))) stop("Nonfinite model covariate: ",i)
    #### Numeric covariates with at most eight distinct values remain numeric.
    if (i!="pc3" && is.numeric(covar) && length(unique(covar))>8L) {
        cdata[[i]] <- as.numeric(scale(covar))
        scaled_covariates <- c(scaled_covariates,i)
    }
    if (!is.numeric(covar) && !is.factor(covar)) cdata[[i]] <- as.factor(covar)
}

## An empty covariate list retains only group and annotation adjustment.
model_formula <- reformulate(c("group",annotation,covariates),intercept=FALSE)
cat("\nWhole-tissue model:",paste(deparse(model_formula),collapse=" "),"\n")
dx_mod <- model.matrix(model_formula,data=cdata)
if (nrow(dx_mod)!=ncol(se_pseudo) || !is.fullrank(dx_mod)) {
    stop("Model design must retain all pseudobulk observations and have full rank.")
}


# FIT GEX MODEL #

dge_pseudo <- DGEList(counts(se_pseudo))
dge_pseudo <- calcNormFactors(dge_pseudo)
y <- voom(dge_pseudo,dx_mod,plot=FALSE)
corfit <- duplicateCorrelation(y,block=cdata$sample_id)
fit <- lmFit(y,design=dx_mod,block=cdata$sample_id,correlation=corfit$consensus)


# SAVE THE FIT FOR THIS MODEL OPTION #

fit$DE <- list(
    run=run, pseudobulk_file=args[[1L]], formula=paste(deparse(model_formula),collapse=" "),
    scaled_covariates=scaled_covariates, block="sample_id", correlation=corfit$consensus
)
## Nextflow's model prefix already appends the named covariate-set ID once.
output_file <- paste0("lmFit-voom_whole-tissue-model_",run$output_prefix,".rda")
saveRDS(fit,output_file)
cat("\nWhole-tissue model fit saved to:",output_file,"\n")

cat("\nReproducibility information:\n\n")
print(sessioninfo::session_info(info = c("platform", "packages", "external")))
