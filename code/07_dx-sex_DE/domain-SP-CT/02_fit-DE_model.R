args <- commandArgs(trailingOnly=TRUE)
if (length(args)!=3L) {
    stop("Usage: Rscript 02_fit-DE_model.R <prepared_pseudobulk> <whole-tissue|domain-restricted> <output_dir>")
}
suppressPackageStartupMessages({
	library(SingleCellExperiment)
	library(edgeR)
    library(limma)
})
set.seed(123)
model_type <- args[[2L]]
output_dir <- args[[3L]]
if (!model_type %in% c("whole-tissue","domain-restricted")) {
    stop("Model type must be whole-tissue or domain-restricted.")
}

input <- new.env()
load(args[[1L]],envir=input)
se_pseudo <- input$se_pseudo
run <- metadata(se_pseudo)$DE
annotation <- run$annotation
covariates <- as.character(unlist(run$covariates,use.names=FALSE))
if (!identical(annotation,"domain_sp") || !run$domain_ct %in% c("Ast","Inb")) stop("Prepare a CT-specific intersection DE input first.")
cdata <- as.data.frame(colData(se_pseudo))
stopifnot(all(c("sample_id","dx","sex",annotation,covariates) %in% colnames(cdata)))
if (anyDuplicated(covariates) || any(covariates %in% c("group","dx","sex",annotation))) {
    stop("Additional covariates must be distinct from the core diagnosis, sex and annotation terms.")
}
if (anyNA(cdata[,unique(c("sample_id","dx","sex",annotation,covariates)),drop=FALSE])) {
    stop("Missing values in requested model inputs.")
}


# BUILD THE SELECTED MODEL DESIGN #

cdata[[annotation]] <- droplevels(as.factor(cdata[[annotation]]))
cdata$group <- if (model_type=="whole-tissue") interaction(cdata$dx,cdata$sex) else
    interaction(cdata$dx,cdata[[annotation]],cdata$sex)
print(table(cdata$group))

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

## Whole-tissue adjusts for annotation; domain-restricted includes it within group.
model_terms <- c("group",if (model_type=="whole-tissue") annotation,covariates)
model_formula <- reformulate(model_terms,intercept=FALSE)
cat("\n",model_type," model:",paste(deparse(model_formula),collapse=" "),"\n",sep="")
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
    run=run, model_type=model_type, pseudobulk_file=args[[1L]], formula=paste(deparse(model_formula),collapse=" "),
    scaled_covariates=scaled_covariates, block="sample_id", correlation=corfit$consensus
)
fit_dir <- file.path(output_dir,"fitted-models")
if (!dir.exists(fit_dir)) dir.create(fit_dir,recursive=TRUE)
output_file <- file.path(fit_dir,paste0("lmFit-voom_",model_type,"-model_",run$output_prefix,".rda"))
saveRDS(fit,output_file)
cat("\n",model_type," model fit saved to: ",output_file,"\n",sep="")

cat("\nReproducibility information:\n\n")
print(sessioninfo::session_info(info = c("platform", "packages", "external")))
