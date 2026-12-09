args <- commandArgs(trailingOnly=TRUE)
if (length(args) != 2L) {
    stop("Usage: Rscript 04_SZBD-bipolar_seurat-processing.R <bipolar_rdata> <rowdata_csv>")
}
suppressPackageStartupMessages({
	library(Seurat)
})
set.seed(123)


# LOAD SZBDMultiseq BIPOLAR DATASET #

load(args[[1L]])
if (!exists("seu_bd",inherits=FALSE)) stop("Bipolar input must contain seu_bd.")
stopifnot(all(c("azimuth","azimuth_super.broad") %in% colnames(seu_bd[[]])))
dim(seu_bd)


# MATCH MBV GENE FILTERS BY ENSEMBL ID BEFORE SEURAT PROCESSING #

rdata <- read.csv(args[[2L]],row.names=1,check.names=FALSE)
stopifnot("MBv.filtered_genes" %in% colnames(rdata),
          is.logical(rdata$MBv.filtered_genes), !anyNA(rdata$MBv.filtered_genes))
normalize_id <- function(x) sub("\\.[0-9]+$","",as.character(x))
mbv_ids <- normalize_id(rownames(rdata))
rna_features <- seu_bd[["RNA"]][[]]
stopifnot("featureid" %in% colnames(rna_features),
          identical(rownames(rna_features),rownames(seu_bd[["RNA"]])),
          !anyNA(mbv_ids), !anyDuplicated(mbv_ids), all(nzchar(mbv_ids)))
feature_ids <- normalize_id(rna_features$featureid)
if (anyNA(feature_ids) || any(!nzchar(feature_ids))) stop("RNA feature IDs contain missing or empty values.")
## Reference-only genes are FALSE, matching the former SZBD feature CSV flags.
keep.genes <- feature_ids %in% mbv_ids[rdata$MBv.filtered_genes]
if (!any(keep.genes)) stop("No bipolar genes pass MBv.filtered_genes.")
cat("Keeping",sum(keep.genes),"of",length(keep.genes),"bipolar genes using MBv.filtered_genes.\n")
## Subset in the Seurat object's existing order, regardless of CSV ordering.
seu_bd <- subset(seu_bd,features=rownames(rna_features)[keep.genes])
print(dim(seu_bd))

# SCT AND SEURAT PROCESSING #

seu_bd <- SCTransform(seu_bd, ncells=5000)
seu_bd <- RunPCA(seu_bd)
seu_bd <- FindNeighbors(seu_bd, dims = 1:20, k.param=50)


save(seu_bd, file="seurat_SZBDMultiseq_qc-filtered-SCT-processed_bipolar.Rdata")
cat("Saved processed bipolar object.\n")
print(sessioninfo::session_info())
