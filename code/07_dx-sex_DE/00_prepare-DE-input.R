args <- commandArgs(trailingOnly=TRUE)
if (!length(args) %in% c(2L,3L)) {
    stop("Usage: Rscript 00_prepare-DE-input.R <pseudobulk_file> <run_json> [protected_covariates_csv]")
}
suppressPackageStartupMessages({
    library(SingleCellExperiment)
    library(jsonlite)
})
run <- fromJSON(args[[2L]],simplifyVector=FALSE)
covariates <- unlist(run$covariates,use.names=FALSE)


# LOAD PSEUDOBULK WITHOUT OVERWRITING RUN SETTINGS #

load(args[[1L]])
cdata <- as.data.frame(colData(se_pseudo))
stopifnot(all(c("sample_id",run$annotation) %in% colnames(cdata)))
n_before <- ncol(se_pseudo)



# APPLY PSEUDOBULK SAMPLE SUBSETS DECLARED IN YAML #

keep <- rep(TRUE,nrow(cdata))
for (column in names(run$subset)) {
    if (!column %in% colnames(cdata)) stop("Subset column is absent: ",column)
    rule <- run$subset[[column]]
    if (!is.list(rule) || !length(rule) || !all(names(rule) %in% c("include","exclude"))) {
        stop("Subset rules must contain include and/or exclude lists: ",column)
    }
    for (selection in names(rule)) {
        values <- unlist(rule[[selection]],use.names=FALSE)
        if (anyNA(values) || !length(values)) stop("Subset selections must be nonempty and non-missing: ",column)
        missing_values <- setdiff(as.character(values),as.character(cdata[[column]]))
        if (length(missing_values)) stop("Unknown subset values for ",column,": ",paste(missing_values,collapse=", "))
        matched <- as.character(cdata[[column]]) %in% as.character(values)
        keep <- keep & if (selection=="include") matched else !matched
    }
}
if (!any(keep)) stop("No pseudobulk observations remain for ",run$id)
se_pseudo <- se_pseudo[,keep]
cdata <- cdata[keep,,drop=FALSE]



# RESOLVE REQUESTED COVARIATES, WITH PROTECTED VALUES TAKING PRECEDENCE #

sources <- rep("colData",length(covariates))
names(sources) <- covariates
protected_columns <- character()
join_key <- NA_character_

## If protected file path exists, replace qualifying covariates with protected versions.
if (length(args)==3L) {
    protected <- read.csv(args[[3L]],check.names=FALSE,stringsAsFactors=FALSE)
    protected_columns <- intersect(covariates,colnames(protected))
    if (length(protected_columns)) {
        keys <- intersect(c("sample_id","brnum"),intersect(colnames(cdata),colnames(protected)))
        keys <- keys[vapply(keys,function(key) !anyNA(protected[[key]]) && !anyDuplicated(protected[[key]]),logical(1))]
        if (!length(keys)) stop("Protected metadata requires a unique sample_id and brnum.")
        join_key <- keys[[1L]]
        index <- match(as.character(cdata[[join_key]]),as.character(protected[[join_key]]))
        if (anyNA(index)) stop("Protected metadata is missing selected samples/donors for key ",join_key)
        for (column in protected_columns) {
            cdata[[column]] <- protected[[column]][index]
            sources[[column]] <- "protected_metadata"
        }
    }
}

## Stage03 stores the SVG PCA as a reducedDim; expose its third component.
if ("pc3" %in% covariates && !"pc3" %in% colnames(cdata)) {
    if (!"PCA_1663" %in% reducedDimNames(se_pseudo) || ncol(reducedDim(se_pseudo,"PCA_1663"))<3L) {
        stop("Requested pc3 is absent from colData and PCA_1663.")
    }
    cdata$pc3 <- reducedDim(se_pseudo,"PCA_1663")[,3L]
    sources[["pc3"]] <- "PCA_1663[,3]"
}

## Stop if missing declared covariates.
missing_columns <- setdiff(covariates,colnames(cdata))
if (length(missing_columns)) stop("Requested covariates are absent: ",paste(missing_columns,collapse=", "))
for (column in covariates) {
    values <- cdata[[column]]
    if (anyNA(values) || (is.numeric(values) && any(!is.finite(values))) ||
        (is.character(values) && any(!nzchar(trimws(values))))) stop("Missing/invalid requested covariate: ",column)
    colData(se_pseudo)[[column]] <- values
}



# RECORD PREPARATION WITHOUT RECALCULATING FILTERS, NORMALIZATION OR PCA #

metadata(se_pseudo)$DE <- list(
    id=run$id, analysis_id=run$analysis_id, input_id=run$input_id,
    annotation=run$annotation, covariates=covariates,
    subset=run$subset, n_before=n_before, n_after=ncol(se_pseudo),
    pseudobulk_file=args[[1L]],
    protected_covariates_file=if (length(args)==3L) args[[3L]] else NA_character_,
    protected_join_key=join_key, covariate_sources=sources
)
provenance <- data.frame(covariate=covariates,source=unname(sources),
                         join_key=ifelse(sources=="protected_metadata",join_key,NA_character_))
writeLines(c(
    paste0("DE run: ",run$id),
    paste0("Pseudobulk input: ",args[[1L]]),
    paste0("Annotation: ",run$annotation),
    paste0("Pseudobulk observations retained: ",ncol(se_pseudo)," of ",n_before),
    paste0("Protected metadata: ",if (length(args)==3L) args[[3L]] else "not supplied"),
    "Covariate sources:",
    paste0("  ",provenance$covariate,": ",provenance$source,
           ifelse(is.na(provenance$join_key),"",paste0(" (matched by ",provenance$join_key,")"))),
    "Gene filters, normalization and PCA were retained from the input object.",
    "Covariate values are not included in this provenance file."
),paste0(run$id,"_provenance.txt"))



# SAVE PREPARED PSEUDOBULK OBJECT #

output_file <- paste0(run$id,"_prepared.Rdata")
save(se_pseudo,file=output_file)

cat("\nPrepared",run$id,":",n_before,"->",ncol(se_pseudo),"pseudobulks;",nrow(se_pseudo),"genes unchanged.\n")
print(provenance)

cat("\nReproducibility information:\n\n")
print(sessioninfo::session_info(info = c("platform", "packages", "external")))
