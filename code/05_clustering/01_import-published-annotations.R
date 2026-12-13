args <- commandArgs(trailingOnly=TRUE)
if (length(args) != 5L) {
    stop("Usage: Rscript 01_import-published-annotations.R <qc_coldata> <rowdata_csv> <rebuild_rowdata_csv_or_empty> <rebuild_rowdata_path> <filter_helper>")
}
source(args[[5L]])


# LOAD PUBLIC MBV OBSERVATIONS AND FEATURE ANNOTATIONS #

qc.df <- read.csv(args[[1L]],row.names=1,check.names=FALSE)
rdata <- read.csv(args[[2L]],row.names=1,check.names=FALSE)
tmp_dir <- tempfile("geoann",tmpdir=tempdir())
dir.create(tmp_dir,showWarnings=FALSE)
geo_url <- "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE333nnn/GSE333974/suppl/"
obs_file <- "GSE333974_MBv_n119_observations.csv.gz"
feature_file <- "GSE333974_MBv_n119_features.csv.gz"
for (filename in c(obs_file,feature_file)) {
    if (download.file(paste0(geo_url,filename),file.path(tmp_dir,filename),mode="wb") != 0L) {
        stop("GEO download failed: ",filename)
    }
}
pub.domain <- read.csv(file.path(tmp_dir,obs_file),row.names=1,check.names=FALSE)
pub.features <- read.csv(file.path(tmp_dir,feature_file),row.names=1,check.names=FALSE)


# ADD ONLY FINAL DOMAIN ANNOTATIONS, PRESERVING THE QC TABLE'S SPOT ORDER #

spot_index <- match(qc.df$key,pub.domain$key)
stopifnot(!anyNA(spot_index),!anyDuplicated(pub.domain$key))
qc.df$domain_sp <- pub.domain$domain_sp[spot_index]
qc.df$domain_ct <- pub.domain$domain_ct[spot_index]
## Translate legacy names only when present.
qc.df$domain_sp[qc.df$domain_sp %in% "L3/4"] <- "L3.4"
qc.df$domain_sp[qc.df$domain_sp %in% "dropped.Vasc"] <- "dropped.Mng"
qc.df$domain_ct[qc.df$domain_ct %in% "L2/3"] <- "L2.3"
qc.df$domain_ct[qc.df$domain_ct %in% "M/V"] <- "M.V"
## Reconstruct the historical smoothed annotation needed by downstream consumers.
qc.df$smoothed_k9_n1663_f <- qc.df$domain_sp
qc.df$smoothed_k9_n1663_f[qc.df$smoothed_k9_n1663_f %in% "dropped.Mng"] <- "Mng"
qc.df$smoothed_k9_n1663_f[qc.df$smoothed_k9_n1663_f %in% "dropped.GABA"] <- "GABA"
qc.df$smoothed_k9_n1663_f[qc.df$smoothed_k9_n1663_f %in% "dropped.lowUMI"] <- "low UMI"
## Retain dropped categories in the CSV; the SPE update converts them to NA.
## Newly retained spots under regenerated QC may lack published annotations.
if (anyNA(qc.df$domain_ct[!qc.df$remove_spots])) {
    stop("QC-retained spots lack published Domain-CT labels. Use published QC filters or rebuild annotations.")
}
write.csv(qc.df,"colData_clusters.csv",row.names=TRUE)


# IMPORT HISTORICAL SVG MEMBERSHIP WITHOUT REPLACING INPUT GENE METADATA #

normalize_id <- function(x) sub("\\.[0-9]+$","",as.character(x))
gene_index <- match(normalize_id(rownames(rdata)),normalize_id(rownames(pub.features)))
stopifnot(!anyNA(gene_index),is.logical(pub.features$SVG))
rdata$SVG <- pub.features$SVG[gene_index]
rdata$MBv.filtered_genes <- rep(NA,nrow(rdata))

resolved_filter <- resolve_pseudobulk_gene_filter(pub.features,args[[3L]],args[[4L]],paste0(geo_url,feature_file))
pub.features <- resolved_filter$features
gene_filter_source <- resolved_filter$source
rdata$pseudobulk_gene_filter <- pub.features$pseudobulk_gene_filter[gene_index]

write.csv(rdata,basename(args[[2L]]),row.names=TRUE)

writeLines(c(
    "Annotation mode: published",
    paste0("Domain-SP and Domain-CT source: ",geo_url,obs_file),
    paste0("SVG source: ",geo_url,feature_file),
    paste0("pseudobulk_gene_filter source: ",gene_filter_source),
    "SVG records historical MBv membership; nnSVG was not run on this input.",
    "smoothed_k9_n1663_f was reconstructed from published Domain-SP labels; PRECAST was not run.",
    "n_spots and gene metadata were retained from the input rowData CSV.",
    "MBv.filtered_genes: NA (not determined).",
    "The original PRECAST-based edgeR filter was not computed and is absent from the published features.",
    "NA does not mean that a gene failed the filter."
),"rowData_provenance.txt")
