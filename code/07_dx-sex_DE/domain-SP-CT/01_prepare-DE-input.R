args <- commandArgs(trailingOnly=TRUE)
if (!length(args) %in% 2:4) {
    stop("Usage: Rscript 01_prepare-DE-input.R <filtered_intersection_pseudobulk> <output_dir> [protected_covariates_csv|none] [comma_separated_covariates]")
}
output_dir <- args[[2L]]
protected_file <- if (length(args)>=3L && !tolower(args[[3L]]) %in% c("","none","null")) args[[3L]] else NULL
covariates <- if (length(args)==4L && nzchar(args[[4L]])) trimws(strsplit(args[[4L]],",",fixed=TRUE)[[1L]]) else
    if (length(args)==4L) character() else c("pc3","nobs","age")
if (anyDuplicated(covariates) || any(!nzchar(covariates)) || any(covariates %in% c("group","dx","sex","domain_sp","domain_ct"))) {
    stop("Additional covariates must be distinct from the core diagnosis, sex and domain terms.")
}

suppressPackageStartupMessages({
    library(SingleCellExperiment)
})

## Load once, keeping the two CT-specific PCA objects separate from se_pseudo.
input <- new.env()
load(args[[1L]],envir=input)
if (!all(c("se_ast","se_inb") %in% ls(input))) stop("Input must contain se_ast and se_inb with their separate PCAs.")
seList <- list(Ast=input$se_ast,Inb=input$se_inb)
rm(input)
if (!is.null(protected_file)) protected <- read.csv(protected_file,check.names=FALSE,stringsAsFactors=FALSE)
input_dir <- file.path(output_dir,"DE-input")
if (!dir.exists(input_dir)) dir.create(input_dir,recursive=TRUE)

for (ct in names(seList)) {
    se_pseudo <- seList[[ct]]
    cdata <- as.data.frame(colData(se_pseudo))
    stopifnot(all(c("sample_id","domain_sp","domain_ct","dx","sex") %in% colnames(cdata)),
              all(as.character(cdata$domain_ct)==ct),!anyNA(cdata$domain_sp))
    cdata$domain_sp <- droplevels(factor(cdata$domain_sp))
    if (ct=="Inb" && any(cdata$domain_sp=="WM")) stop("The Inb input must exclude WM pseudobulks.")


    # RESOLVE COVARIATES, USING THE CT-SPECIFIC PCA #

    sources <- setNames(rep("colData",length(covariates)),covariates)
    join_key <- NA_character_
    if (!is.null(protected_file)) {
        ## PC3 always comes from the CT-specific saved PCA, never a metadata file.
        columns <- setdiff(intersect(covariates,colnames(protected)),"pc3")
        if (length(columns)) {
            keys <- intersect(c("sample_id","brnum"),intersect(colnames(cdata),colnames(protected)))
            keys <- keys[vapply(keys,function(key) !anyNA(protected[[key]]) && !anyDuplicated(protected[[key]]),logical(1))]
            if (!length(keys)) stop("Protected metadata requires a unique sample_id or brnum.")
            join_key <- keys[[1L]]
            index <- match(as.character(cdata[[join_key]]),as.character(protected[[join_key]]))
            if (anyNA(index)) stop("Protected metadata is missing selected samples/donors for ",join_key)
            for (column in columns) {
                cdata[[column]] <- protected[[column]][index]
                sources[[column]] <- "protected_metadata"
            }
        }
    }
    if ("pc3" %in% covariates) {
        if (!"PCA_1663" %in% reducedDimNames(se_pseudo) || ncol(reducedDim(se_pseudo,"PCA_1663"))<3L) {
            stop("Missing CT-specific PCA_1663 with at least three PCs for ",ct)
        }
        cdata$pc3 <- reducedDim(se_pseudo,"PCA_1663")[,3L]
        sources[["pc3"]] <- paste0("se_",tolower(ct),"$PCA_1663[,3]")
    }
    required <- unique(c("sample_id","domain_sp","dx","sex",covariates))
    if (!all(required %in% colnames(cdata))) stop("Missing requested model columns for ",ct,": ",paste(setdiff(required,colnames(cdata)),collapse=", "))
    for (column in required) {
        values <- cdata[[column]]
        if (anyNA(values) || (is.numeric(values) && any(!is.finite(values))) ||
            (is.character(values) && any(!nzchar(trimws(values))))) stop("Missing/invalid model input: ",column)
    }
    colData(se_pseudo) <- S4Vectors::DataFrame(cdata)


    # RETAIN THE EXISTING GENE SET, REMOVING ONLY EXTREMELY LOW-DETECTION GENES #

    n_genes_before <- nrow(se_pseudo)
    n_detected <- rowSums(counts(se_pseudo)>0)
    keep.genes <- n_detected>=100L
    if (!any(keep.genes)) stop("No genes are detected in at least 100 pseudobulks for ",ct)
    rowData(se_pseudo)$n_pseudobulks_detected <- n_detected
    se_pseudo <- se_pseudo[keep.genes,]
    cat("\n",ct,": retained ",nrow(se_pseudo)," of ",n_genes_before,
        " genes detected in at least 100 of ",ncol(se_pseudo)," pseudobulks.\n",sep="")

    ## Gene order, saved logcounts, QC metadata and CT-specific PC values are inherited.
    ## No new edgeR expression filters, normalization, or PCA are calculated here.
    output_prefix <- paste0(ct,"-CT-by-domain-SP")
    metadata(se_pseudo)$DE <- list(
        id=output_prefix,output_prefix=output_prefix,annotation="domain_sp",domain_ct=ct,
        covariates=covariates,covariate_sources=sources,
        protected_covariates_file=if (is.null(protected_file)) NA_character_ else protected_file,
        protected_join_key=join_key,pseudobulk_file=args[[1L]],
        input_object=paste0("se_",tolower(ct)),DE_gene_input="inherited_min100_pseudobulks",
        min_pseudobulks_detected=100L,n_genes_before=n_genes_before,n_genes_after=nrow(se_pseudo)
    )
    save(se_pseudo,file=file.path(input_dir,paste0(output_prefix,"_prepared.Rdata")))
    writeLines(c(paste0("DE input: ",ct,"-CT by Domain-SP"),
        paste0("Source: ",args[[1L]]," (se_",tolower(ct),")"),
        paste0("Pseudobulks: ",ncol(se_pseudo),"; samples: ",length(unique(se_pseudo$sample_id))),
        paste0("Gene input: current pseudobulk genes; detected in >=100 pseudobulk columns within ",ct,"."),
        paste0("Genes retained: ",nrow(se_pseudo)," of ",n_genes_before),
        "No new edgeR gene filters or PCA; model fitting recomputes TMM and voom from retained counts.",
        paste0("Covariates: ",if (length(covariates)) paste(covariates,collapse=", ") else "none"),
        paste0("  ",names(sources),": ",sources),
        paste0("Protected metadata: ",if (is.null(protected_file)) "not supplied" else protected_file),
        paste0("Join key: ",ifelse(is.na(join_key),"not applicable",join_key))),
        file.path(input_dir,paste0(output_prefix,"_provenance.txt")))
}

cat("\nReproducibility information:\n\n")
print(sessioninfo::session_info(info = c("platform", "packages", "external")))
