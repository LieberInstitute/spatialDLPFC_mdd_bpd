annotation_labels <- c("Ast"="Ast-CT","Inb"="Inb-CT")

## Adapted from the shared Stage03 helper; objects are loaded once by the caller.
prepareCovariatePseudobulk <- function(se_pseudo,annotation,protected_file=NULL) {
    cdata <- as.data.frame(colData(se_pseudo))
    stopifnot(all(c("sample_id",annotation,"dx","sex","nobs","detected","sum","age","RIN","slide","batch","subsets_mito_percent") %in% colnames(cdata)))
    stopifnot("PCA_1663" %in% reducedDimNames(se_pseudo),ncol(reducedDim(se_pseudo,"PCA_1663"))>=3)
    cdata$pc3 <- reducedDim(se_pseudo,"PCA_1663")[,3]
    cdata$chrM_ratio <- cdata$subsets_mito_percent

    ## Protected-only variables are never inherited accidentally from a saved object.
    protected_only <- c("BMI","Smoking","PMI")
    cdata <- cdata[,setdiff(colnames(cdata),protected_only),drop=FALSE]
    sources <- c(age="colData",RIN="colData",pc3="PCA_1663[,3]")
    join_key <- NA_character_
    if (!is.null(protected_file)) {
        demo <- read.csv(protected_file,check.names=FALSE,stringsAsFactors=FALSE)
        columns <- intersect(c("age","RIN",protected_only),colnames(demo))
        keys <- intersect(c("sample_id","brnum"),intersect(colnames(cdata),colnames(demo)))
        keys <- keys[vapply(keys,function(key) !anyNA(demo[[key]]) && !anyDuplicated(demo[[key]]),logical(1))]
        if (!length(keys)) stop("Protected metadata requires a unique sample_id or brnum.")
        join_key <- keys[[1L]]
        index <- match(as.character(cdata[[join_key]]),as.character(demo[[join_key]]))
        if (anyNA(index)) stop("Protected metadata is missing selected samples/donors for ",join_key)
        for (column in columns) {
            cdata[[column]] <- demo[[column]][index]
            sources[[column]] <- "protected_metadata"
        }
        missing <- setdiff(protected_only,columns)
        if (length(missing)) warning("Protected file does not supply: ",paste(missing,collapse=", "),"; omitting these covariates.")
    }
    covariates <- intersect(c("age","RIN",protected_only),colnames(cdata))
    for (column in c(annotation,"sample_id","dx","sex","nobs","detected","sum","chrM_ratio","pc3","slide","batch",covariates)) {
        values <- cdata[[column]]
        if (anyNA(values) || (is.numeric(values) && any(!is.finite(values))) ||
            (is.character(values) && any(!nzchar(trimws(values))))) stop("Missing/invalid covariate: ",column)
    }
    colData(se_pseudo) <- S4Vectors::DataFrame(droplevels(cdata))
    metadata(se_pseudo)$covariate_selection <- list(
        annotation=annotation,covariates=covariates,sources=sources,join_key=join_key,
        protected_file=if (is.null(protected_file)) "not supplied" else protected_file)
    cat("\n",annotation," covariate sources:\n",sep="")
    print(sources)
    return(se_pseudo)
}

writeCovariateProvenance <- function(seList,file) {
    text <- unlist(lapply(names(seList),function(annotation) {
        info <- metadata(seList[[annotation]])$covariate_selection
        c(paste0("Annotation: ",annotation),paste0("Protected metadata: ",info$protected_file),
          paste0("Metadata join key: ",ifelse(is.na(info$join_key),"not applicable",info$join_key)),
          paste0("  ",names(info$sources),": ",info$sources),
          "Domain-SP is the varying annotation within each CT subset.",
          "PC3 comes from the separate PCA saved with each CT-specific object.",
          "nobs is the historical nspots variable; batch replaces the historical seq field.",
          "Covariates are modified in memory for these diagnostics only; published pseudobulk objects are unchanged.","")
    }))
    writeLines(text,file)
}

covariateCorrelation <- function(cdata,variables) {
    values <- as.data.frame(cdata[,variables,drop=FALSE])
    if (!all(vapply(values,is.numeric,logical(1)))) stop("Correlation variables must be numeric.")
    result <- suppressWarnings(cor(values,method="pearson"))
    result[result==1 & !is.na(result)] <- NA
    result
}

varianceExplained <- function(se_pseudo,variables) {
    ## A constant covariate has no estimable association in this subset.
    varying <- vapply(variables,function(column) length(unique(colData(se_pseudo)[[column]]))>1,logical(1))
    result <- matrix(NA_real_,nrow=nrow(se_pseudo),ncol=length(variables),dimnames=list(rownames(se_pseudo),variables))
    if (any(varying)) result[,varying] <- scater::getVarianceExplained(se_pseudo,variables=variables[varying],exprs_values="logcounts")
    if (any(!varying)) warning("Constant covariates omitted from variance estimates: ",paste(variables[!varying],collapse=", "))
    result
}
