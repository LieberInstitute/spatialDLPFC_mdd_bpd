args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 4L) {
    stop("Usage: Rscript 02_run_PRECAST.R <seurat_list> <svg_gene_list> <k_clusters> <n_threads>")
}
seurat_list_file <- args[[1L]]
gene_list_file <- args[[2L]]
k_clusters <- suppressWarnings(as.numeric(args[[3L]]))
n_threads <- suppressWarnings(as.numeric(args[[4L]]))
if (is.na(k_clusters) || !is.finite(k_clusters) || k_clusters < 2 || k_clusters != floor(k_clusters)) {
    stop("k_clusters must be an integer of at least 2.")
}
if (is.na(n_threads) || !is.finite(n_threads) || n_threads < 1 || n_threads != floor(n_threads)) {
    stop("n_threads must be a positive integer.")
}

suppressPackageStartupMessages({
    library(Seurat)
    library(PRECAST)
    library(dplyr)
})
set.seed(123)

# LOAD PREPARED SEURAT OBJECTS AND SVG GENE LIST #

load(seurat_list_file)
geneList <- readRDS(gene_list_file)
gene_ids <- names(geneList$qual_genes)

## Prep precast object
preobj <- CreatePRECASTObject(seuList = srt.sets, customGenelist=gene_ids,
    #### Manually set the PRECAST filters to zero to bypass
    premin.spots=0, premin.features=0, postmin.spots=0, postmin.features=0)
PRECASTObj <- AddAdjList(preobj, platform = "Visium")


# RUN PRECAST #

PRECASTObj <- AddParSetting(PRECASTObj, maxIter = 20, verbose = TRUE, Sigma_equal=FALSE, coreNum=n_threads)
cat("\n\nStart model:",format(Sys.time(), tz="UTC"),"\n")
PRECASTObj <- PRECAST(PRECASTObj, K=k_clusters)

## Pick model (necessary but only changes things if more than 1 K) and integrate
PRECASTObj <- SelectModel(PRECASTObj, criteria="MBIC")
seuInt <- IntegrateSpaData(PRECASTObj, species = "Human")

save(seuInt, file=paste0("srt_precast_k-", k_clusters, "_n", length(gene_ids), ".Rdata"))

cat("\nReproducibility information:\n\n")
print(sessioninfo::session_info(info = c("platform", "packages", "external")))
