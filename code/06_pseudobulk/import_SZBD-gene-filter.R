args <- commandArgs(trailingOnly=TRUE)
if (length(args)!=2L) {
    stop("Usage: Rscript import_SZBD-gene-filter.R <rebuild_rowdata_csv_or_empty> <rebuild_rowdata_path>")
}


# LOAD THE PUBLISHED SZBD EDGER GENE FILTER #

tmp_dir <- tempfile("geofilter",tmpdir=tempdir())
dir.create(tmp_dir,showWarnings=FALSE)
feature_file <- "GSE333974_MBv_n119_features.csv.gz"
geo_url <- paste0("https://ftp.ncbi.nlm.nih.gov/geo/series/GSE333nnn/GSE333974/suppl/",feature_file)
feature_path <- file.path(tmp_dir,feature_file)
if (download.file(geo_url,feature_path,mode="wb") != 0L) stop("GEO download failed: ",geo_url)
rdata <- read.csv(feature_path,row.names=1,check.names=FALSE)
features_source <- geo_url
filter_source <- "published"

## Temporary fallback until the GEO features file includes this column.
if (!"high_expr_SZBDMultiseq" %in% colnames(rdata)) {
    if (!nzchar(args[[1L]]) || !file.exists(args[[1L]])) {
        stop("The GEO features file lacks high_expr_SZBDMultiseq and the rebuild rowData reference was not found: ",
             args[[2L]],". Complete a Stage03 rebuild with the Synapse reference first.")
    }
    rdata <- read.csv(args[[1L]],row.names=1,check.names=FALSE)
    features_source <- args[[2L]]
    filter_source <- "rebuild_reference"
    cat("\nGEO lacks high_expr_SZBDMultiseq; using the completed Stage03 rebuild reference:\n",features_source,"\n")
} else {
    cat("\nUsing high_expr_SZBDMultiseq from GEO.\n")
}
if (!"high_expr_SZBDMultiseq" %in% colnames(rdata)) {
    stop("The rebuild rowData reference lacks high_expr_SZBDMultiseq: ",features_source)
}
stopifnot(is.logical(rdata$high_expr_SZBDMultiseq),!anyNA(rdata$high_expr_SZBDMultiseq))
gene_ids <- if ("gene_id" %in% colnames(rdata)) as.character(rdata$gene_id) else rownames(rdata)
gene_ids <- sub("\\.[0-9]+$","",gene_ids)
stopifnot(!anyNA(gene_ids),!anyDuplicated(gene_ids),all(nzchar(gene_ids)))

## Match the rebuild handoff; consumers use membership rather than CSV row order.
gene_filter <- list(
    gene_ids=gene_ids[rdata$high_expr_SZBDMultiseq],
    source=filter_source,
    reference="SZBD_control",
    annotation="seurat_low.res",
    grouping=c("sample_id","seurat_low.res"),
    features_source=features_source
)
saveRDS(gene_filter,file="SZBD-control_gene-filter.rds")
cat("\nEligible SZBD genes imported:",length(gene_filter$gene_ids),"\n")
writeLines(c(
    "Stage03 SZBD edgeR gene filter imported without protected reference processing.",
    paste0("high_expr_SZBDMultiseq source: ",features_source),
    paste0("GEO features checked: ",geo_url)
),"SZBD-control_gene-filter_provenance.txt")
