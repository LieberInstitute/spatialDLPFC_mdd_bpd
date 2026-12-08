args <- commandArgs(trailingOnly=TRUE)
if (length(args) != 2L) {
    stop("Usage: Rscript 04_SZBD-bipolar_seurat-processing.R <bipolar_rdata> <filtered_features>")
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

features <- read.csv(args[[2L]],check.names=FALSE)
stopifnot(all(c("featureid","MBv.filtered_genes") %in% colnames(features)),
          is.logical(features$MBv.filtered_genes), !anyNA(features$MBv.filtered_genes))
normalize_id <- function(x) sub("\\.[0-9]+$","",as.character(x))
feature_ids <- normalize_id(features$featureid)
rna_features <- seu_bd[["RNA"]][[]]
stopifnot("featureid" %in% colnames(rna_features),
          identical(rownames(rna_features),rownames(seu_bd[["RNA"]])),
          !anyNA(feature_ids), !anyDuplicated(feature_ids), all(nzchar(feature_ids)))
feature_index <- match(normalize_id(rna_features$featureid),feature_ids)
if (anyNA(feature_index)) stop("Bipolar RNA features are missing from the filtered feature CSV.")
keep.genes <- features$MBv.filtered_genes[feature_index]
if (!any(keep.genes)) stop("No bipolar genes pass MBv.filtered_genes.")
cat("Keeping",sum(keep.genes),"of",length(keep.genes),"bipolar genes using MBv.filtered_genes.\n")
## Subset in the Seurat object's existing order, regardless of CSV ordering.
seu_bd <- subset(seu_bd,features=rownames(rna_features)[keep.genes])
print(dim(seu_bd))

# SCT AND SEURAT PROCESSING #

seu_bd <- SCTransform(seu_bd, ncells=5000)
seu_bd <- RunPCA(seu_bd)
seu_bd <- FindNeighbors(seu_bd, dims = 1:20, k.param=50)


## Preserve the RNG stream for label transfer in its separate R session.
bipolar_processing_rng_state <- .Random.seed
save(seu_bd, bipolar_processing_rng_state, file="seurat_SZBDMultiseq_qc-filtered-SCT-processed_bipolar.Rdata")
cat("Saved processed bipolar object.\n")
print(sessioninfo::session_info())
