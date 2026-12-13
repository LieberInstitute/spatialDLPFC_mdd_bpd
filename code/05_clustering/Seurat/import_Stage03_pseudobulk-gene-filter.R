args <- commandArgs(trailingOnly=TRUE)
if (length(args) != 4L) {
    stop("Usage: Rscript import_Stage03_pseudobulk-gene-filter.R <rowdata_csv> <rebuild_rowdata_csv_or_empty> <rebuild_rowdata_path> <filter_helper>")
}
source(args[[4L]])


# LOAD THE REBUILT GENE TABLE AND PUBLIC GENE FILTER #

rdata <- read.csv(args[[1L]],row.names=1,check.names=FALSE)
tmp_dir <- tempfile("geofilter",tmpdir=tempdir())
dir.create(tmp_dir,showWarnings=FALSE)
feature_file <- "GSE333974_MBv_n119_features.csv.gz"
geo_url <- paste0("https://ftp.ncbi.nlm.nih.gov/geo/series/GSE333nnn/GSE333974/suppl/",feature_file)
feature_path <- file.path(tmp_dir,feature_file)
if (download.file(geo_url,feature_path,mode="wb") != 0L) stop("GEO download failed: ",geo_url)
pub.features <- read.csv(feature_path,row.names=1,check.names=FALSE)
resolved_filter <- resolve_pseudobulk_gene_filter(pub.features,args[[2L]],args[[3L]],geo_url)


# ADD ONLY PSEUDOBULK GENE MEMBERSHIP, PRESERVING THE REBUILT COLUMNS #

normalize_id <- function(x) sub("\\.[0-9]+$","",as.character(x))
gene_index <- match(normalize_id(rownames(rdata)),normalize_id(rownames(resolved_filter$features)))
stopifnot(!anyNA(gene_index))
rdata$pseudobulk_gene_filter <- resolved_filter$features$pseudobulk_gene_filter[gene_index]
cat("\nNumber of genes for downstream Stage03 pseudobulk filters:\n")
print(table(rdata$pseudobulk_gene_filter))
write.csv(rdata,basename(args[[1L]]),row.names=TRUE)

writeLines(c(
    "Annotation mode: rebuild; pseudobulk gene filter imported without SZBD preparation.",
    paste0("pseudobulk_gene_filter source: ",resolved_filter$source),
    "SVG, MBv.filtered_genes, n_spots, and other gene metadata were retained from the rebuilt input CSV."
),"rowData_provenance.txt")
