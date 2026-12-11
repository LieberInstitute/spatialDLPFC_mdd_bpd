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
dim(seu_bd)

# SUBSET TO MBV FILTERED GENES USING COMPREHENSIVE ROWDATA CSV #

rdata <- read.csv(args[[2L]],row.names=1,check.names=FALSE)
normalize_id <- function(x) sub("\\.[0-9]+$","",as.character(x))
mbv_ids <- normalize_id(rownames(rdata))

rna_features <- seu_bd[["RNA"]][[]]
feature_ids <- normalize_id(rna_features$featureid)

keep.genes <- feature_ids %in% mbv_ids[rdata$MBv.filtered_genes]
if (!any(keep.genes)) stop("No bipolar genes pass MBv.filtered_genes.")
cat("Keeping",sum(keep.genes),"of",length(keep.genes),"bipolar genes using MBv.filtered_genes.\n")

seu_bd <- subset(seu_bd,features=rownames(rna_features)[keep.genes])
print(dim(seu_bd))

# SCT AND SEURAT PROCESSING #

seu_bd <- SCTransform(seu_bd, ncells=5000)
seu_bd <- RunPCA(seu_bd)
seu_bd <- FindNeighbors(seu_bd, dims = 1:20, k.param=50)


save(seu_bd, file="seurat_SZBDMultiseq_qc-filtered-SCT-processed_bipolar.Rdata")

cat("\nReproducibility information:\n\n")
print(sessioninfo::session_info(info = c("platform", "packages", "external")))
