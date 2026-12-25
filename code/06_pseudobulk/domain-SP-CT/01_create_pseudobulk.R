args <- commandArgs(trailingOnly=TRUE)
if (length(args)!=3L) {
    stop("Usage: Rscript 01_create_pseudobulk.R <annotated_assay_h5> <output_dir> <rowdata_csv>")
}
h5_prefix <- sub("assays\\.h5$", "", basename(args[[1L]]))
output_dir <- args[[2L]]
rowdata_file <- args[[3L]]

annotations <- c("domain_sp","domain_ct")

suppressPackageStartupMessages({
    library(SpatialExperiment)
    library(HDF5Array)
    library(DelayedArray)
    library(SingleCellExperiment)
    library(scuttle)
})
set.seed(123)
setAutoBlockSize(1e9)


# LOAD ANNOTATED SPE AND SELECT SPOTS WITH DOMAIN LABELS #

spe <- loadHDF5SummarizedExperiment(dir=dirname(args[[1L]]), prefix=h5_prefix)
stopifnot(all(c("sample_id",annotations) %in% colnames(colData(spe))))
n_input_spots <- ncol(spe)

## Preserve the annotation levels for post-pseudobulk JIC.
annotation_levels <- lapply(annotations,function(annotation) {
    labels <- colData(spe)[[annotation]]
    if (is.null(levels(labels))) levels(factor(labels)) else levels(labels)
})
names(annotation_levels) <- annotations

## Require both labels; missing domain_sp labels include dropped/low-UMI spots.
keep_spots <- !is.na(spe$domain_sp) & !is.na(spe$domain_ct)
cat("\nSpots excluded for missing domain-SP or domain-CT labels:",sum(!keep_spots),"\n")
if (!any(keep_spots)) stop("No spots have both domain-SP and domain-CT labels.")
spe <- spe[,keep_spots]
stopifnot(!anyNA(spe$sample_id))

## Subset to Ast and Inb
spe <- spe[,spe$domain_ct %in% c("Ast","Inb")]
cat("\nSubset to Ast and Inb:",ncol(spe),"\n")


# ADD THE EXISTING SZBD PSEUDOBULK GENE FILTER #

rdata <- read.csv(rowdata_file,row.names=1,check.names=FALSE)
stopifnot(is.logical(rdata$SZBD.filtered_genes),
          !anyNA(rdata$SZBD.filtered_genes),
          !anyDuplicated(rownames(rdata)))

gene_index <- match(rownames(spe),rownames(rdata))
stopifnot(!anyNA(gene_index))

rowData(spe)$SZBD.filtered_genes <- rdata$SZBD.filtered_genes[gene_index]

metadata(spe)$pseudobulk_gene_filter <- list(
    source="rebuild_reference",
    features_source=normalizePath(rowdata_file),
    reference="SZBD_control",
    annotation="seurat_low.res"
)


# CONVERT TO SCE FOR EASIER PSEUDOBULKING #
metadata_columns <- c("sample_id","brnum","MBv_sample","dx","sex",
  "age","RIN",
  "batch","slide",
  annotations)
missing_columns <- setdiff(metadata_columns,colnames(colData(spe)))
if (length(missing_columns)) {
    stop("Required colData columns are missing: ",paste(missing_columns,collapse=", "))
}

ids <- colData(spe)[,c("sample_id",annotations),drop=FALSE]

sce <- SingleCellExperiment(assays=list(counts=counts(spe)),
    rowData=rowData(spe),
    colData=colData(spe)[,setdiff(metadata_columns,c("sample_id",annotations)),drop=FALSE],
    metadata=metadata(spe))



# PSEUDOBULK COUNTS BY SAMPLE AND BOTH DOMAIN ANNOTATIONS #

## Aggregate only observed combinations; do not create all-zero missing groups.
cat(format(Sys.time()),"Pseudobulk counts by sample_id, domain_sp and domain_ct\n")
se_pseudo <- aggregateAcrossCells(sce,ids=ids,
    statistics="sum",store.number="nobs",use.assay.type="counts")
cat(format(Sys.time()),"Pseudobulk aggregation complete:",dim(se_pseudo),"\n")

## Preserve feature metadata, which is not retained by all scuttle versions.
rowData(se_pseudo) <- rowData(sce)

## Fix column name for number of observations if necessary.
if (!"nobs" %in% colnames(colData(se_pseudo)) && "ncells" %in% colnames(colData(se_pseudo))) {
    colnames(colData(se_pseudo))[colnames(colData(se_pseudo))=="ncells"] <- "nobs"
}
colData(se_pseudo) <- colData(se_pseudo)[,c(metadata_columns,"nobs"),drop=FALSE]

## Maintain consistent factor levels.
se_pseudo$sex <- factor(se_pseudo$sex,levels=c("F","M"))
for (annotation in annotations) {
    colData(se_pseudo)[[annotation]] <- factor(colData(se_pseudo)[[annotation]],levels=annotation_levels[[annotation]])
}
if ("dx" %in% colnames(colData(se_pseudo))) {
    se_pseudo$dx <- factor(se_pseudo$dx,levels=c("NTC","MDD","BD"))
}
colnames(se_pseudo) <- paste(se_pseudo$sample_id,se_pseudo$domain_sp,se_pseudo$domain_ct,sep="_")
stopifnot(!anyDuplicated(colnames(se_pseudo)))

## Add pseudobulking to object metadata.
metadata(se_pseudo) <- metadata(sce)
metadata(se_pseudo)$pseudobulk <- list(
    id="domain-sp-domain-ct",
    source="MBv",
    observation_unit="spot",
    grouping=c("sample_id",annotations),
    annotation_source="Stage02 SPE colData",
    n_input_spots=n_input_spots,
    n_retained_spots=ncol(sce),
    n_excluded_missing_labels=n_input_spots-ncol(sce)
)


# SAVE PSEUDOBULK OBJECT #

output_prefix <- sub("postQC_norm_$","",h5_prefix)
if (!dir.exists(output_dir)) dir.create(output_dir,recursive=TRUE)
output_file <- file.path(output_dir,paste0(output_prefix,"pseudo_Ast-Inb_sample-domain-sp-domain-ct.Rdata"))
save(se_pseudo,file=output_file)
cat("\nIntersection pseudobulk saved to:",output_file,"\n")

cat("\nReproducibility information:\n\n")
print(sessioninfo::session_info(info = c("platform", "packages", "external")))
