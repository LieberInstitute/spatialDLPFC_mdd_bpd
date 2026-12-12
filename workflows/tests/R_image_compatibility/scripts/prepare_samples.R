args <- commandArgs(trailingOnly=TRUE)
stopifnot(length(args)==3L)
suppressPackageStartupMessages({library(SpatialExperiment);library(HDF5Array)})
manifest <- read.csv(args[[1L]],stringsAsFactors=FALSE)
stopifnot(nrow(manifest)==7L,!anyDuplicated(manifest$sample_id),
          identical(as.integer(manifest$nnSVG_seed),ifelse(manifest$sample_id %in%
              c("V13B23-302_B1","V13B23-333_C1"),456L,123L)))
geneList <- readRDS(args[[2L]])
stopifnot(is.character(geneList$qual_genes),length(geneList$qual_genes)==1663L,
          !anyNA(geneList$qual_genes),!is.null(names(geneList$qual_genes)),
          !anyNA(names(geneList$qual_genes)),all(nzchar(names(geneList$qual_genes))),
          !anyDuplicated(names(geneList$qual_genes)))
gene_order <- NULL
for (id in manifest$sample_id) {
    env <- new.env()
    load(file.path(args[[3L]],paste0(id,".Rdata")),envir=env)
    tmp <- env$tmp
    stopifnot(inherits(tmp,"SpatialExperiment"),nrow(tmp)==6111L,
              identical(unique(as.character(tmp$sample_id)),id))
    stopifnot(!anyNA(names(geneList$qual_genes)),all(nzchar(names(geneList$qual_genes))),
              !anyDuplicated(names(geneList$qual_genes)),
              all(names(geneList$qual_genes) %in% rownames(tmp)))
    if (is.null(gene_order)) gene_order <- rownames(tmp)
    stopifnot(identical(rownames(tmp),gene_order))
    # Retain the lexical coordinate ordering used by the rebuild workflow.
    tmp <- tmp[,order(paste(tmp$array_col,tmp$array_row))]
    assay(tmp,"counts") <- as.matrix(counts(tmp))
    assay(tmp,"logcounts") <- as.matrix(logcounts(tmp))
    save(tmp,file=paste0(id,".Rdata"))
    rm(env,tmp);gc()
}
saveRDS(geneList,"validated_gene_list.rds")
write.csv(manifest,"sample_manifest.csv",row.names=FALSE)
writeLines(gene_order,"nnSVG_6111_gene_ids.txt")
print(sessionInfo())
