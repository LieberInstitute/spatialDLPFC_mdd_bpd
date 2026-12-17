args <- commandArgs(trailingOnly=TRUE)
if (length(args)!=2L) {
    stop("Usage: Rscript 03_create_SZBD-per-sample_summary-se.R <control_rdata> <observations_csv>")
}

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
stopifnot(all(c("individualID","azimuth_broad","azimuth_super.broad","Disorder","Biological_Sex","Age_death") %in% colnames(cdata)))
stopifnot(!anyNA(cdata$individualID))

# RETRIEVE SEURAT_LOW.RES ANNOTATION #

mdata <- read.csv(args[[2L]],check.names=FALSE)
stopifnot("key" %in% colnames(mdata), !anyNA(mdata$key), !anyDuplicated(mdata$key))
nucleus_index <- match(rownames(cdata),mdata$key)
if (anyNA(nucleus_index)) stop("Control nuclei are missing from the Stage02 observations CSV.")
mdata <- mdata[nucleus_index,,drop=FALSE]
## Control labels must agree if both Stage02 anchor modes are present.
label_columns <- intersect(c("seurat_low.res_svg","seurat_low.res_seurat.default"),colnames(mdata))
if (!length(label_columns)) stop("No mode-specific Seurat labels are available in the Stage02 observations CSV.")
if (length(label_columns)==2L &&
    !identical(as.character(mdata[[label_columns[[1L]]]]),as.character(mdata[[label_columns[[2L]]]]))) {
    stop("Mode-specific Seurat labels disagree for control nuclei.")
}
label_column <- label_columns[[1L]]
source_column <- paste0(label_column,"_source")
stopifnot(source_column %in% colnames(mdata), !anyNA(mdata[[source_column]]),
          all(mdata[[source_column]]=="louvain_clustering"))
## Preserve factor order.
cdata$seurat_low.res <- factor(mdata[[label_column]], levels=c("Micro.Vasc","Astro","L2","L3","L4","Inhb","L5","L6","Oligo"))
stopifnot(!anyNA(cdata$seurat_low.res))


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

## Setup ids for different aggregation schema
ids1 <- S4Vectors::DataFrame(cdata[,c("sample_id"),drop=FALSE])
ids2 <- S4Vectors::DataFrame(cdata[,c("sample_id","seurat_low.res"),drop=FALSE])
ids3 <- S4Vectors::DataFrame(cdata[,c("sample_id","azimuth_broad"),drop=FALSE])
ids4 <- S4Vectors::DataFrame(cdata[,c("sample_id","azimuth_super.broad"),drop=FALSE])

sce <- SingleCellExperiment(assays=list(counts=mtx),rowData=fdata,
    colData=cdata[,metadata_columns,drop=FALSE])
#rm(mtx,cdata)

cat(format(Sys.time()), "Compute library factors and normalize counts\n")
sce <- computeLibraryFactors(sce)
sce <- logNormCounts(sce)


## Create a function that evaluates ids for NA to determine keep, then aggregates and factor processes aggregated se
aggregateSCE <- function(.sce, .ids) {
    if(any(colSums(is.na(.ids))>0)) {
        keep_spots <- rowSums(is.na(.ids))==0
        .sce = .sce[,keep_spots]
        .ids = .ids[keep_spots,,drop=FALSE]
    }
    if (!ncol(.sce)) stop("No observations remain for grouping by ",paste(colnames(.ids),collapse=", "))
    .se_summ <- aggregateAcrossCells(.sce,ids=.ids,
        statistics=c("mean","prop.detected"),use.assay.type="logcounts",store.number="nobs")
    .se_summ <- SummarizedExperiment(assays=assays(.se_summ),rowData=rowData(.sce),
        colData=colData(.se_summ),metadata=metadata(.se_summ))
    ## Fix column name for number of observations if necessary.
    if (!"nobs" %in% colnames(colData(.se_summ)) && "ncells" %in% colnames(colData(.se_summ))) {
        colnames(colData(.se_summ))[colnames(colData(.se_summ))=="ncells"] <- "nobs"
    }
    ## Reorder colData columns
    colData(.se_summ) <- colData(.se_summ)[,c(colnames(.ids),setdiff(colnames(colData(.se_summ)), c(colnames(.ids),"nobs")),"nobs"),drop=FALSE]
    ## Maintain consistent factor levels.
    .se_summ$sex <- factor(.se_summ$sex,levels=c("F","M"))
    .se_summ$dx <- factor(.se_summ$dx,levels=c("NTC",#"MDD",
        "BD"))
    make_factor <- colnames(.ids)[vapply(as.list(.ids),is.factor,logical(1))]
    for (column in make_factor) {
        colData(.se_summ)[[column]] <- factor(colData(.se_summ)[[column]],levels=levels(.ids[[column]]))
    }
    colnames(.se_summ) <- do.call(paste,c(as.data.frame(colData(.se_summ)[,colnames(.ids),drop=FALSE]),sep="_"))
    stopifnot(!anyDuplicated(colnames(.se_summ)))
    return(.se_summ)
}

cat(format(Sys.time()),"Aggregate logcounts by:", paste(colnames(ids1), collapse=", "),"\n")
se_summ <- aggregateSCE(sce, ids1)
cat("\nTotal nuclei aggregated:", sum(se_summ$nobs),"\n")
print(dim(se_summ))
print(colSums(!is.na(colData(se_summ))))
save(se_summ,file="sce_SZBD-control_summarized_sample.Rdata")

cat(format(Sys.time()),"Aggregate logcounts by:", paste(colnames(ids2), collapse=", "),"\n")
se_summ <- aggregateSCE(sce, ids2)
cat("\nTotal nuclei aggregated:", sum(se_summ$nobs),"\n")
print(dim(se_summ))
print(colSums(!is.na(colData(se_summ))))
save(se_summ,file="sce_SZBD-control_summarized_sample-seurat-low-res.Rdata")

cat(format(Sys.time()),"Aggregate logcounts by:", paste(colnames(ids3), collapse=", "),"\n")
se_summ <- aggregateSCE(sce, ids3)
cat("\nTotal nuclei aggregated:", sum(se_summ$nobs),"\n")
print(dim(se_summ))
print(colSums(!is.na(colData(se_summ))))
save(se_summ,file="sce_SZBD-control_summarized_sample-azimuth-broad.Rdata")

cat(format(Sys.time()),"Aggregate logcounts by:", paste(colnames(ids4), collapse=", "),"\n")
se_summ <- aggregateSCE(sce, ids4)
cat("\nTotal nuclei aggregated:", sum(se_summ$nobs),"\n")
print(dim(se_summ))
print(colSums(!is.na(colData(se_summ))))
save(se_summ,file="sce_SZBD-control_summarized_sample-azimuth-super-broad.Rdata")

cat("\nReproducibility information:\n\n")
print(sessioninfo::session_info(info = c("platform", "packages", "external")))
