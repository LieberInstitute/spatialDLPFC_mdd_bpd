args <- commandArgs(trailingOnly=TRUE)
if (length(args) != 6L) {
    stop("Usage: Rscript 02_update-spe.R <assay_h5> <cluster_coldata> <domain_ct_source> <annotation_mode> <szbd_filtered_features_or_empty> <szbd_filtered_observations_or_empty>")
}
h5_prefix <- sub("assays\\.h5$", "", basename(args[[1L]]))
domain_ct_source <- args[[3L]]
annotation_mode <- args[[4L]]

suppressPackageStartupMessages({
    library(SpatialExperiment)
    library(HDF5Array)
})


# LOAD NORMALIZED SPE AND PRECAST ANNOTATIONS #

spe <- loadHDF5SummarizedExperiment(dir=".", prefix=h5_prefix)
clus.df <- read.csv(args[[2L]],row.names=1,check.names=FALSE)

## Restrict cluster.df to spots present in QC-filtered spe
spot_index <- match(spe$key,clus.df$key)
stopifnot(!anyNA(spot_index), !anyDuplicated(clus.df$key))
clus.df <- clus.df[spot_index,,drop=FALSE]

## Dropped PRECAST annotations are not retained as Domain-SP labels.
domain_sp <- clus.df$domain_sp
domain_sp[grepl("^dropped",domain_sp)] <- NA
spe$domain_sp <- factor(domain_sp,levels=c("L1","L2","L3.4","L5","L6","WM"))


# ADD DOMAIN-CT LABELS FROM THE RESOLVED SOURCE #

if (annotation_mode == "published" || domain_ct_source == "reference") {
    spe$domain_ct <- clus.df$domain_ct
    domain_ct_reference <- if (annotation_mode=="published") {
        "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE333nnn/GSE333974/suppl/GSE333974_MBv_n119_observations.csv.gz"
    } else "Ruzicka SZBDMulti-Seq label transfer; colData_clusters.csv"
} else if (domain_ct_source == "published") {
    tmp_dir <- tempfile("geodom",tmpdir=tempdir())
    dir.create(tmp_dir,showWarnings=FALSE)
    obs_path <- file.path(tmp_dir,"GSE333974_MBv_n119_observations.csv.gz")
    geo_url <- paste0("https://ftp.ncbi.nlm.nih.gov/geo/series/GSE333nnn/GSE333974/suppl/",
                      "GSE333974_MBv_n119_observations.csv.gz")
    if (download.file(geo_url,obs_path,mode="wb") != 0L) {
        stop("GEO download failed: ",geo_url)
    }
    pub.domain <- read.csv(obs_path,row.names=1,check.names=FALSE)
    spot_index <- match(spe$key,pub.domain$key)
    stopifnot(!anyNA(spot_index), !anyDuplicated(pub.domain$key))
    domain_ct <- pub.domain$domain_ct[spot_index]
    ## Translate legacy names only when present; updated GEO labels are unchanged.
    domain_ct[domain_ct %in% "L2/3"] <- "L2.3"
    domain_ct[domain_ct %in% "M/V"] <- "M.V"
    spe$domain_ct <- domain_ct
    domain_ct_reference <- geo_url
} else {
    stop("domain_ct_source must be reference or published.")
}
spe$domain_ct <- factor(spe$domain_ct,
    levels=c("M.V","Ast","L2.3","L4","Inb","L5","L6","Olg"))
stopifnot(!anyNA(spe$domain_ct))
## Keep analysis provenance grouped by the part of the workflow that generated it.
## Accept older cached QC SPEs while moving their provenance into the new list.
if (is.null(metadata(spe)$qc) && !is.null(metadata(spe)$QC_filter_source)) {
    metadata(spe)$qc <- list(filter_source=metadata(spe)$QC_filter_source,
                            reference=metadata(spe)$QC_reference)
}
metadata(spe)$precast <- list(
    annotation_mode=annotation_mode,
    source=if (annotation_mode=="published") "published" else "rebuild",
    reference=if (annotation_mode=="published") domain_ct_reference else "PRECAST; colData_clusters.csv",
    annotation_column="domain_sp"
)
metadata(spe)$seurat <- list(
    annotation_mode=annotation_mode,
    source=domain_ct_source,
    reference=domain_ct_reference,
    annotation_column="domain_ct"
)
metadata(spe)[c("QC_filter_source","QC_reference","annotation_mode",
                "domain_sp_source","domain_sp_reference","domain_ct_source","domain_ct_reference")] <- NULL



# ADD GENE DETECTION PROPORTIONS NECESSARY FOR DOWNSTREAM PSEUDOBULK GENE FILTERS #

if (annotation_mode == "rebuild" && nzchar(args[[5L]]) && nzchar(args[[6L]])) {
    szbd.features <- read.csv(args[[5L]],check.names=FALSE)
    szbd.obs <- read.csv(args[[6L]],check.names=FALSE)
    normalize_id <- function(x) sub("\\.[0-9]+$","",as.character(x))
    szbd_ids <- normalize_id(szbd.features$featureid)
    stopifnot(nrow(szbd.obs)>0L, !anyDuplicated(szbd_ids))
    szbd.features$prop_obs_SZBD <- szbd.features$n_cells_filtered/nrow(szbd.obs)
    gene_index <- match(normalize_id(rownames(spe)),szbd_ids)
    ## Genes absent from the filtered SZBD features do not pass the SZBD threshold.
    prop_obs_SZBD <- szbd.features$prop_obs_SZBD[gene_index]
    prop_obs_mbv <- rowData(spe)$n_spots/ncol(spe)
    ## Downstream pseudobulk filters based on proportional limits
    rowData(spe)$pseudobulk_gene_filter <-
        (!is.na(prop_obs_SZBD) & prop_obs_SZBD > 0.005) | prop_obs_mbv > 0.001
}


# QUICK RESAVE: ASSAYS AND SPOT ORDER ARE UNCHANGED #

quickResaveHDF5SummarizedExperiment(spe)

cat("\nReproducibility information:\n\n")
print(sessioninfo::session_info(info = c("platform", "packages", "external")))
