resolve_pseudobulk_gene_filter <- function(pub.features, rebuild_file, rebuild_path, geo_source) {
    normalize_id <- function(x) sub("\\.[0-9]+$","",as.character(x))
    gene_filter_source <- geo_source

    ## Until GEO includes this gene filter, use the completed rebuild reference.
    if (!"pseudobulk_gene_filter" %in% colnames(pub.features)) {
        if (!nzchar(rebuild_file) || !file.exists(rebuild_file)) {
            stop("The GEO features file does not contain pseudobulk_gene_filter and the rebuild reference was not found: ",
                 rebuild_path, ". A completed rebuild reference is required.")
        }
        rebuild.rdata <- read.csv(rebuild_file,row.names=1,check.names=FALSE)
        if (!"pseudobulk_gene_filter" %in% colnames(rebuild.rdata)) {
            stop("The rebuild reference lacks pseudobulk_gene_filter: ",rebuild_path,
                 ". The rebuild has not completed gene-filter preparation yet.")
        }
        rebuild_index <- match(normalize_id(rownames(pub.features)),normalize_id(rownames(rebuild.rdata)))
        if (anyNA(rebuild_index)) stop("The rebuild reference is missing GEO feature gene IDs: ",rebuild_path)
        pub.features$pseudobulk_gene_filter <- rebuild.rdata$pseudobulk_gene_filter[rebuild_index]
        gene_filter_source <- rebuild_path
    }
    stopifnot(is.logical(pub.features$pseudobulk_gene_filter),!anyNA(pub.features$pseudobulk_gene_filter))
    list(features=pub.features, source=gene_filter_source)
}
