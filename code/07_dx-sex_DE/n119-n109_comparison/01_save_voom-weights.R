args <- commandArgs(trailingOnly=TRUE)
if (!length(args) %in% 2:3) {
    stop("Usage: Rscript 01_save_voom-weights.R <stage04_dir> <output_dir> [run_id]")
}
stage04_dir <- args[[1L]]
output_dir <- args[[2L]]
run_id <- if (length(args)==3L) args[[3L]] else "n109-sensitivity"

suppressPackageStartupMessages({
    library(SingleCellExperiment)
    library(edgeR)
    library(limma)
})
set.seed(123)
if (!dir.exists(output_dir)) dir.create(output_dir,recursive=TRUE)

for (annotation in c("sp","ct")) {
    prefix <- paste0(run_id,"_mbv-",annotation)
    pseudobulk_file <- file.path(stage04_dir,"DE-input",paste0(prefix,"_prepared.Rdata"))
    input <- new.env()
    load(pseudobulk_file,envir=input)
    se_pseudo <- input$se_pseudo
    stopifnot(all(c("sample_id",paste0("domain_",annotation)) %in% colnames(colData(se_pseudo))),
              !anyDuplicated(rownames(se_pseudo)),!anyDuplicated(colnames(se_pseudo)))

    for (model_type in c("whole-tissue","domain-restricted")) {
        cat("\nCompute voom:",run_id,model_type,paste0("domain-",annotation),"\n")

        # REUSE THE EXACT DESIGN FROM THE COMPLETED MODEL #

        ## Includes the original model-specific grouping and covariate scaling.
        ## Read the saved fit only for its design and provenance; do not refit it.
        fit_file <- file.path(stage04_dir,"fitted-models",
                             paste0("lmFit-voom_",model_type,"-model_",prefix,".rda"))
        fit <- readRDS(fit_file)
        dx_mod <- fit$design
        stopifnot(!is.null(dx_mod),!anyDuplicated(rownames(dx_mod)),
                  setequal(colnames(se_pseudo),rownames(dx_mod)),
                  setequal(rownames(se_pseudo),rownames(fit)),is.fullrank(dx_mod))
        counts_mtx <- counts(se_pseudo)[match(rownames(fit),rownames(se_pseudo)),
                                        match(rownames(dx_mod),colnames(se_pseudo)),drop=FALSE]
        stopifnot(all(is.finite(dx_mod)),identical(colnames(counts_mtx),rownames(dx_mod)))


        # RECOMPUTE TMM AND VOOM, STOPPING BEFORE CORRELATION OR MODEL FITTING #

        dge_pseudo <- DGEList(counts_mtx)
        dge_pseudo <- calcNormFactors(dge_pseudo)
        ## save.plot retains the mean-variance points/curve without opening a device.
        y <- voom(dge_pseudo,dx_mod,plot=FALSE,save.plot=TRUE)
        y$DE <- list(
            run=fit$DE$run,model_type=model_type,pseudobulk_file=pseudobulk_file,
            fit_file=fit_file,formula=fit$DE$formula,scaled_covariates=fit$DE$scaled_covariates,
            annotation=paste0("domain_",annotation),
            n_genes=nrow(counts_mtx),n_pseudobulks=ncol(counts_mtx),
            n_samples=length(unique(se_pseudo$sample_id)),
            description="TMM and voom only; original design reused, no duplicateCorrelation or downstream lmFit."
        )
        output_file <- file.path(output_dir,paste0("voom_",model_type,"-model_",prefix,".rds"))
        saveRDS(y,file=output_file)
        cat("\nSaved",nrow(y),"genes and",ncol(y),"pseudobulks to:",output_file,"\n")
        rm(fit,counts_mtx,dge_pseudo,y)
        invisible(gc())
    }
    rm(input,se_pseudo)
    invisible(gc())
}

cat("\nReproducibility information:\n\n")
print(sessioninfo::session_info(info = c("platform", "packages", "external")))
