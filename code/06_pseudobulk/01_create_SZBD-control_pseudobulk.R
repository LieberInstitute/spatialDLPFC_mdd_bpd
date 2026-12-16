args <- commandArgs(trailingOnly=TRUE)
if (!length(args) %in% c(3L,4L)) {
    stop("Usage: Rscript 01_create_SZBD-control_pseudobulk.R <control_rdata> <annotation> <reference_rowdata_csv> [observations_csv]")
}
annotation <- args[[2L]]

suppressPackageStartupMessages({
    library(Seurat)
    library(SingleCellExperiment)
    library(scuttle)
})
set.seed(123)


# LOAD QC-FILTERED SZBD CONTROL COUNTS AND ANNOTATIONS #

load(args[[1L]])
stopifnot(exists("seu_con",inherits=FALSE))
cdata <- seu_con[[]]


# RETRIEVE ANNOTATION AND ANNOTATION PROVENANCE #

if (annotation == "seurat_low.res") {
    if (length(args) < 4L || !nzchar(args[[4L]])) {
        stop("seurat_low.res requires the Stage02 SZBD filtered observations CSV.")
    }
    mdata <- read.csv(args[[4L]],check.names=FALSE)
    stopifnot("key" %in% colnames(mdata), !anyNA(mdata$key), !anyDuplicated(mdata$key))
    nucleus_index <- match(rownames(cdata),mdata$key)
    if (anyNA(nucleus_index)) stop("Control nuclei are missing from the Stage02 observations CSV.")
    
    ## Compare only matched control nuclei; bipolar predictions may differ between modes.
    ## These should be identical since based on unsupervised clustering that is independent of anchor_genes so abort if not.
    mdata <- mdata[nucleus_index,,drop=FALSE]
    label_columns <- intersect(c("seurat_low.res_svg","seurat_low.res_seurat.default"),colnames(mdata))
    if (!length(label_columns)) stop("No mode-specific Seurat labels are available in the Stage02 observations CSV.")
    if (length(label_columns)==2L &&
        !identical(as.character(mdata[[label_columns[[1L]]]]),as.character(mdata[[label_columns[[2L]]]]))) {
        stop("Mode-specific Seurat labels disagree for control nuclei.")
    }

    label_column <- label_columns[[1L]] # Prefer SVG deterministically when both modes agree.
    
    ## Again, abort if provenance is not unsupervised clustering.
    source_column <- paste0(label_column,"_source")
    if (!source_column %in% colnames(mdata)) stop("Missing label provenance column: ",source_column)
    label_source <- unique(as.character(mdata[[source_column]]))
    stopifnot(!anyNA(label_source),all(label_source=="louvain_clustering"))

    ## Preserve factor order.
    cdata$seurat_low.res <- factor(mdata[[label_column]],
        levels=c("Micro.Vasc","Astro","L2","L3","L4","Inhb","L5","L6","Oligo"))
    stopifnot(!anyNA(cdata$seurat_low.res))
} else if (annotation %in% c("azimuth_broad","azimuth_super.broad")) {
    label_source <- "psychENCODE_azimuth"
}
stopifnot(all(c("individualID",annotation) %in% colnames(cdata)))

## Preserve Stage02 annotation factor levels before subsetting or aggregating.
annotation_levels <- levels(cdata[[annotation]])
if (is.null(annotation_levels)) annotation_levels <- levels(factor(cdata[[annotation]]))
keep_nuclei <- !is.na(cdata[[annotation]])
cat("\nNuclei excluded for missing",annotation,"labels:",sum(!keep_nuclei),"\n")
if (!any(keep_nuclei)) stop("No nuclei have labels for ",annotation)
cdata <- cdata[keep_nuclei,,drop=FALSE]
stopifnot(!anyNA(cdata$individualID))

## Match RNA feature metadata to the counts layer; preserve Ensembl identifiers.
mtx <- GetAssayData(seu_con,assay="RNA",layer="counts")
fdata <- seu_con[["RNA"]][[]]
fdata <- fdata[rownames(mtx),,drop=FALSE]
stopifnot("featureid" %in% colnames(fdata), !anyNA(fdata$featureid), !anyDuplicated(fdata$featureid))
fdata$gene_id <- as.character(fdata$featureid)
## Retain the reference gene symbols, including its original unique feature keys.
fdata$gene_name <- rownames(fdata)
rownames(fdata) <- fdata$gene_id
mtx <- mtx[,rownames(cdata),drop=FALSE]
rownames(mtx) <- fdata$gene_id
rm(seu_con)


# STANDARDIZE DONOR METADATA FOR SHARED PSEUDOBULK PROCESSING #

cdata$sample_id <- cdata$individualID
cdata$dx <- factor(cdata$Disorder,levels=c("control","Bipolar Disorder"),labels=c("NTC","BD"))
cdata$sex <- as.character(cdata$Biological_Sex)
cdata$sex[tolower(cdata$sex) %in% c("female","f")] <- "F"
cdata$sex[tolower(cdata$sex) %in% c("male","m")] <- "M"
cdata$sex <- factor(cdata$sex,levels=c("F","M"))
cdata$age <- as.numeric(as.character(cdata$Age_death))
metadata_columns <- intersect(c("individualID","dx","sex","age","batch","Cohort"),colnames(cdata))
ids <- S4Vectors::DataFrame(cdata[,c("sample_id",annotation),drop=FALSE])
sce <- SingleCellExperiment(assays=list(counts=mtx),rowData=fdata,
    colData=cdata[,metadata_columns,drop=FALSE])
rm(mtx,cdata)


# PSEUDOBULK ALL LABELED NUCLEI BY DONOR AND ANNOTATION #

cat(format(Sys.time()),"Pseudobulk control counts by individualID and",annotation,"\n")
se_pseudo <- aggregateAcrossCells(sce,ids=ids,
    statistics="sum",store.number="nobs",use.assay.type="counts")

cat(format(Sys.time()),"Pseudobulk aggregation complete:",dim(se_pseudo),"\n")

## Add row/colData and provenance metadata.
rowData(se_pseudo) <- rowData(sce)

## Append comprehensive Stage02 gene annotations by gene ID, preserving SZBD metadata.
rdata <- read.csv(args[[3L]],row.names=1,check.names=FALSE)
if (!"gene_id" %in% colnames(rdata)) rdata$gene_id <- rownames(rdata)
stopifnot(all(c("gene_name","gene_type","SVG") %in% colnames(rdata)),
          !anyNA(rdata$gene_id),!anyDuplicated(rdata$gene_id),
          is.logical(rdata$SVG),!anyNA(rdata$SVG))
gene_index <- match(rownames(se_pseudo),rdata$gene_id)
for (column in setdiff(colnames(rdata),colnames(rowData(se_pseudo)))) {
    rowData(se_pseudo)[[column]] <- rdata[[column]][gene_index]
}
## SVG membership is FALSE for genes absent from the reference table.
rowData(se_pseudo)$SVG <- rownames(se_pseudo) %in% rdata$gene_id[rdata$SVG]
if (anyNA(gene_index)) {
    warning(sum(is.na(gene_index))," SZBD genes are absent from the comprehensive rowData; SVG membership is FALSE and other added annotations will be NA.")
}

## Rename and refactor colData
if (!"nobs" %in% colnames(colData(se_pseudo)) && "ncells" %in% colnames(colData(se_pseudo))) {
    colnames(colData(se_pseudo))[colnames(colData(se_pseudo))=="ncells"] <- "nobs"
}
colData(se_pseudo) <- colData(se_pseudo)[,c("sample_id",metadata_columns,annotation,"nobs"),drop=FALSE]
se_pseudo$sex <- factor(se_pseudo$sex,levels=c("F","M"))
colData(se_pseudo)[[annotation]] <- factor(colData(se_pseudo)[[annotation]],levels=annotation_levels)
colnames(se_pseudo) <- paste(se_pseudo$sample_id,colData(se_pseudo)[[annotation]],sep="_")
stopifnot(!anyDuplicated(colnames(se_pseudo)))
metadata(se_pseudo)$pseudobulk <- list(
    source="SZBD_control",
    observation_unit="nucleus",
    grouping=c("sample_id",annotation)
)

metadata(se_pseudo)$pseudobulk$annotation_column <- annotation
metadata(se_pseudo)$pseudobulk$label_source <- label_source
metadata(se_pseudo)$pseudobulk$rowdata_reference <- basename(args[[3L]])
metadata(se_pseudo)$pseudobulk$rowdata_unmatched_genes <- sum(is.na(gene_index))


output_file <- paste0("sce_SZBD-control_pseudo_sample-", gsub("[_.]","-",annotation), ".Rdata")
save(se_pseudo, file=output_file)
cat("\nPseudobulk saved to:",output_file,"\n")

cat("\nReproducibility information:\n\n")
print(sessioninfo::session_info(info = c("platform", "packages", "external")))
