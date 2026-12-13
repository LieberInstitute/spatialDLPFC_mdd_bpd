args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 2L) {
    stop("Usage: Rscript 01_prep_PRECAST.R <svg_gene_list> <sample_spe_dir>")
}
gene_list_file <- args[[1L]]
sample_spe_dir <- args[[2L]]

suppressPackageStartupMessages({
    library(SpatialExperiment)
    library(Matrix)
    library(Seurat)
})
set.seed(123)


# LOAD SVG GENE LIST AND IDENTIFY PER-SAMPLE SPE OBJECTS #

geneList <- readRDS(gene_list_file)
stopifnot(is.character(geneList$qual_genes), !anyNA(geneList$qual_genes))
gene_ids <- names(geneList$qual_genes)

sampleList <- list.files(sample_spe_dir, pattern="\\.Rdata$", recursive=FALSE, full.names=TRUE)
if (length(sampleList) == 0L) {
    stop("No per-sample SPE files found in ", sample_spe_dir)
}
names(sampleList) <- sub("\\.Rdata$", "", basename(sampleList))

## Empty list
srt.sets <- vector("list", length(sampleList))
names(srt.sets) <- names(sampleList)


# CREATE A SPARSE SEURAT OBJECT FOR EACH SAMPLE #

for (sample_id in names(sampleList)) {
    cat(format(Sys.time()), "Preparing PRECAST sample:", sample_id, "\n")
    load(sampleList[[sample_id]], verbose=TRUE)

    ## Subset to SVGs
    tmp <- tmp[gene_ids,]

    ## Prep colData/metadata
    cdata <- as.data.frame(colData(tmp))
    #### Required naming by PRECAST
    cdata$col <- cdata$array_col
    cdata$row <- cdata$array_row

    ## Set as part of Seurat object list 
    srt.sets[[sample_id]] <- CreateSeuratObject(counts=counts(tmp), assay="RNA",
                                              meta.data=cdata, min.features=0, min.cells=0)
}


# SAVE PRECAST INPUT OBJECT #

output_file <- paste0("srt-list_spe_n", length(geneList$qual_genes), "_counts.Rdata")
save(srt.sets, file=output_file)
cat("Saved", length(srt.sets), "sample objects to", output_file, "\n")

cat("\nReproducibility information:\n\n")
print(sessioninfo::session_info(info = c("platform", "packages", "external")))
