args <- commandArgs(trailingOnly=TRUE)
if (!length(args) %in% c(2L,3L)) {
    stop("Usage: Rscript 01_prepare-DE-input.R <pseudobulk_file> <run_json> [protected_covariates_csv]")
}
suppressPackageStartupMessages({
    library(SingleCellExperiment)
    library(jsonlite)
    library(edgeR)
})
run <- fromJSON(args[[2L]],simplifyVector=FALSE)
covariates <- as.character(unlist(run$covariates,use.names=FALSE))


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


# SUBSET GENES FOR DE INPUT USING YAML-DEFINED METHOD #

if (!run$DE_gene_input %in% c("edgeR_generated","published")) {
    stop("DE_gene_input must be edgeR_generated or published.")
}
n_genes_before <- nrow(se_pseudo)

## Load published gene sets for comparison against edgeR-generated or use directly for filtering.
feature_file <- "GSE333974_MBv_n119_features.csv.gz"
geo_url <- paste0("https://ftp.ncbi.nlm.nih.gov/geo/series/GSE333nnn/GSE333974/suppl/",feature_file)
tmp_dir <- tempfile("DE-features",tmpdir=tempdir())
dir.create(tmp_dir,showWarnings=FALSE)
features_path <- file.path(tmp_dir,feature_file)
if (download.file(geo_url,features_path,mode="wb")!=0L) stop("GEO download failed: ",geo_url)
fdata <- read.csv(features_path,row.names=1,check.names=FALSE)

## Published filters are annotation-specific, independent of the requested subset.
annotation_name <- gsub("[_.]","-",run$annotation)
filter_column <- switch(annotation_name,"domain-sp"="DE_domain.sp","domain-ct"="DE_domain.ct",NULL)
published_genes <- NULL
if (!is.null(filter_column) && filter_column %in% colnames(fdata)) {
    published_filter <- fdata[[filter_column]]
    if (!is.logical(published_filter) || anyNA(published_filter)) {
        stop("Published gene filter must be a non-missing logical column: ",filter_column)
    }
    published_genes <- rownames(fdata)[published_filter]
    if (!length(published_genes)) stop("The published gene set is empty: ",filter_column)
} else {
    warning("No published gene set from historical analysis matching ",run$annotation)
    if (run$DE_gene_input!="edgeR_generated") {
        stop("Please set DE_gene_input to 'edgeR_generated' to calculate a new gene set.")
    }
}
published_match <- NA
missing_published_genes <- if (is.null(published_genes)) character() else setdiff(published_genes,rownames(se_pseudo))
if (run$DE_gene_input=="edgeR_generated") {
    ## Recalculate both filters after observation subsetting, as in the original DE scripts.
    rowData(se_pseudo)$high.expr_sample <- filterByExpr(se_pseudo,group=se_pseudo$sample_id)
    rowData(se_pseudo)$high.expr_annot <- filterByExpr(se_pseudo,group=colData(se_pseudo)[[run$annotation]])
    keep.genes <- rowData(se_pseudo)$high.expr_sample & rowData(se_pseudo)$high.expr_annot

    if (!is.null(published_genes)) {
        published_match <- setequal(rownames(se_pseudo)[keep.genes],published_genes)
        if (!published_match) warning("edgeR-generated gene filter for DE does not match the published gene set from historical analysis. This behavior may be desired.")
        else message("edgeR-generated gene filter for DE matches the published gene set from historical analysis.")
    }
} else {
    if (length(missing_published_genes)) {
        warning(length(missing_published_genes)," genes from the published gene set are missing from the current pseudobulk object.")
    }
    ## Select by membership to retain the input gene order.
    keep.genes <- rownames(se_pseudo) %in% published_genes
    published_match <- !length(missing_published_genes)
}
if (!any(keep.genes)) stop("No genes remain for DE input: ",run$id)
se_pseudo <- se_pseudo[keep.genes,]
cat("\nGenes selected for DE input:", nrow(se_pseudo), "\n")



# RECORD PREPARATION WITHOUT RECALCULATING NORMALIZATION OR PCA #

metadata(se_pseudo)$DE <- list(
    id=run$id, analysis_id=run$analysis_id, input_id=run$input_id, output_prefix=run$output_prefix,
    annotation=run$annotation, covariate_set_id=run$covariate_set_id, covariates=covariates,
    subset=run$subset, n_before=n_before, n_after=ncol(se_pseudo),
    pseudobulk_file=args[[1L]],
    protected_covariates_file=if (length(args)==3L) args[[3L]] else NA_character_,
    protected_join_key=join_key, covariate_sources=sources,
    DE_gene_input=run$DE_gene_input, published_features_source=geo_url,
    published_filter_column=filter_column, published_gene_set_match=published_match,
    missing_published_genes=missing_published_genes,
    n_genes_before=n_genes_before, n_genes_after=nrow(se_pseudo)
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
    if (!length(covariates)) "  None (no additional covariates)." else paste0("  ",provenance$covariate,": ",provenance$source,
           ifelse(is.na(provenance$join_key),"",paste0(" (matched by ",provenance$join_key,")"))),
    paste0("DE gene input: ",run$DE_gene_input),
    paste0("Published features source: ",geo_url),
    paste0("Published filter column: ",if (is.null(filter_column)) "not available" else filter_column),
    paste0("Retained genes: ",nrow(se_pseudo)," of ",n_genes_before),
    paste0("Matches the full published gene set: ",if (is.na(published_match)) "not evaluated" else published_match),
    paste0("Published genes absent from input: ",length(missing_published_genes)),
    "Normalization and PCA were retained from the input object; gene selection did not recalculate them.",
    "Covariate values are not included in this provenance file."
),paste0(run$output_prefix,"_provenance.txt"))



# SAVE PREPARED PSEUDOBULK OBJECT #

output_file <- paste0(run$output_prefix,"_prepared.Rdata")
save(se_pseudo,file=output_file)

cat("\nPrepared",run$id,":",n_before,"->",ncol(se_pseudo),"pseudobulks;",nrow(se_pseudo),"genes retained of",n_genes_before,"input genes.\n")
print(provenance)

cat("\nReproducibility information:\n\n")
print(sessioninfo::session_info(info = c("platform", "packages", "external")))
