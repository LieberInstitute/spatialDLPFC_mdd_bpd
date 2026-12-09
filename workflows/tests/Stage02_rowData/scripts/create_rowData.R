args <- commandArgs(trailingOnly=TRUE)
if (length(args) != 5L) {
    stop("Usage: Rscript create_rowData.R <qc_assay_h5> <qc_csv> <svg_gene_list> <normalized_assay_h5> <n_samples>")
}
suppressPackageStartupMessages({
    library(SpatialExperiment)
    library(HDF5Array)
    library(DelayedArray)
})
set.seed(123)
setAutoBlockSize(1e9)

# REPRODUCE THE PRE-FILTER ROWDATA EXPORT FROM NORMALIZATION #

qc.df <- read.csv(args[[2L]],row.names=1)
h5_prefix <- sub("assays\\.h5$","",basename(args[[1L]]))
spe <- loadHDF5SummarizedExperiment(dir=".",prefix=h5_prefix)
stopifnot(identical(rownames(qc.df),colnames(spe)),
          "remove_spots" %in% colnames(qc.df),
          is.logical(qc.df$remove_spots),!anyNA(qc.df$remove_spots),
          length(unique(spe$sample_id)) == as.integer(args[[5L]]))
spe$remove_spots <- qc.df$remove_spots
spe <- spe[,!spe$remove_spots]
spots_more0 <- rowSums(counts(spe)>0)
rowData(spe)$n_spots <- spots_more0
assembl <- metadata(spe)$rowData_genome_assembly
if (is.null(assembl) || !length(assembl)) assembl <- "unknown assembly"
assembl <- unique(trimws(as.character(assembl)))
if (length(assembl) != 1L) stop("Expected one rowData genome assembly for the rowData CSV.")
if (is.na(assembl) || !nzchar(assembl) || tolower(assembl) == "unknown assembly") {
    assembl <- "unknown-assembly"
}
assembl <- gsub("[^A-Za-z0-9._-]","_",assembl)
rdata <- as.data.frame(rowData(spe))

# CHECK THAT THE CACHED NORMALIZED SPE USES THE SAME FILTERED GENES AND SPOTS #

normalized_prefix <- sub("assays\\.h5$","",basename(args[[4L]]))
normalized <- loadHDF5SummarizedExperiment(dir=".",prefix=normalized_prefix)
stopifnot(identical(colnames(normalized),colnames(spe)),
          identical(rownames(normalized),rownames(spe)[spots_more0>5]))
if ("n_spots" %in% colnames(rowData(normalized))) {
    stopifnot(identical(as.numeric(rowData(normalized)$n_spots),as.numeric(spots_more0[spots_more0>5])))
}
## These checks establish filter/order consistency, not full count-matrix identity.

# REPRODUCE THE SVG FLAG FROM THE EXISTING COMPILED GENE LIST #

geneList <- readRDS(args[[3L]])
stopifnot(is.character(geneList$qual_genes),!anyNA(geneList$qual_genes))
if (length(geneList$qual_genes) &&
    (is.null(names(geneList$qual_genes)) || anyNA(names(geneList$qual_genes)) ||
     any(!nzchar(names(geneList$qual_genes))))) {
    stop("qual_genes must be named with gene IDs, as in the production compiled list.")
}
normalize_id <- function(x) sub("\\.[0-9]+$","",as.character(x))
svg_ids <- normalize_id(names(geneList$qual_genes))
if (!all(svg_ids %in% normalize_id(rownames(rdata)))) stop("SVG gene IDs are missing from the QC SPE.")
rdata$SVG <- normalize_id(rownames(rdata)) %in% svg_ids
output_file <- paste0("rowData_",assembl,".csv")
write.csv(rdata,output_file,row.names=TRUE)
cat("Saved",nrow(rdata),"genes, including genes excluded from normalization, to",output_file,"\n")
print(sessionInfo())
