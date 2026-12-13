args <- commandArgs(trailingOnly=TRUE)
if (length(args) != 2L) {
    stop("Usage: Rscript 01_create_SZBD-control_pseudobulk.R <control_rdata> <annotation>")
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
stopifnot(exists("seu_con",inherits=FALSE),
          all(c("individualID",annotation) %in% colnames(seu_con[[]])))
cdata <- seu_con[[]]
## Preserve Stage02 Azimuth factor levels before subsetting or aggregating.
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
rowData(se_pseudo) <- rowData(sce)
if (!"nobs" %in% colnames(colData(se_pseudo)) && "ncells" %in% colnames(colData(se_pseudo))) {
    colnames(colData(se_pseudo))[colnames(colData(se_pseudo))=="ncells"] <- "nobs"
}
colData(se_pseudo) <- colData(se_pseudo)[,c("sample_id",metadata_columns,annotation,"nobs"),drop=FALSE]
se_pseudo$sex <- factor(se_pseudo$sex,levels=c("F","M"))
colData(se_pseudo)[[annotation]] <- factor(colData(se_pseudo)[[annotation]],levels=annotation_levels)
metadata(se_pseudo)$pseudobulk <- list(
    source="SZBD_control",
    observation_unit="nucleus",
    grouping=c("sample_id",annotation)
)
cat(format(Sys.time()),"Pseudobulk aggregation complete:",dim(se_pseudo),"\n")

output_file <- paste0("sce_SZBD-control_pseudo_sample-",gsub("_","-",annotation),".Rdata")
save(se_pseudo,file=output_file)
cat("\nPseudobulk saved to:",output_file,"\n")

cat("\nReproducibility information:\n\n")
print(sessioninfo::session_info(info = c("platform", "packages", "external")))
