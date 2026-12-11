args <- commandArgs(trailingOnly=TRUE)
if (length(args) != 5L) {
    stop("Usage: Rscript 04_annot_PRECAST.R <assay_h5> <cluster_coldata> <color_palettes> <cluster_column> <palette_script>")
}
h5_prefix <- sub("assays\\.h5$", "", basename(args[[1L]]))
cluster_column <- args[[4L]]
stopifnot(grepl("^precast_k[0-9]+_n[0-9]+$", cluster_column))

## Cache downloaded reference data within nextflow task.
cache_dir <- file.path(getwd(), "ExperimentHub_cache")
dir.create(cache_dir, recursive=TRUE, showWarnings=FALSE)
Sys.setenv(EXPERIMENT_HUB_CACHE=cache_dir, ANNOTATION_HUB_CACHE=cache_dir, BFC_CACHE=cache_dir)

suppressPackageStartupMessages({
    library(SpatialExperiment)
    library(HDF5Array)
    library(scuttle)
    library(scater)
    library(dplyr)
})
set.seed(123)
setAutoBlockSize(1e9)

# LOAD ONE PRECAST RESULT, NORMALIZED SPE, AND COLOR PALETTE SCRIPT #
spe <- loadHDF5SummarizedExperiment(dir=".", prefix=h5_prefix)
clus.df <- read.csv(args[[2L]], row.names=1, check.names=FALSE)
cpList <- readRDS(args[[3L]])
source(args[[5L]]) # Flexible script to create color palette for a variety of annot outcomes

stopifnot(all(c("key", cluster_column) %in% colnames(clus.df)),
          !anyNA(clus.df$key), !anyDuplicated(clus.df$key),
          !anyNA(spe$key), !anyDuplicated(spe$key))
spot_index <- match(spe$key, clus.df$key)
if (anyNA(spot_index) || anyNA(clus.df[[cluster_column]][spot_index])) {
    stop("Every normalized SPE spot must have an assignment for ", cluster_column)
}

## Add "prc" to clusters to ensure chr/factor and not double/numeric
cluster_levels <- paste0("prc", sort(unique(as.integer(sub("^prc", "", clus.df[[cluster_column]][spot_index])))))
colData(spe)[[cluster_column]] <- factor(clus.df[[cluster_column]][spot_index], levels=cluster_levels)
stopifnot(!anyNA(colData(spe)[[cluster_column]]))



# LOAD SPATIALDLPFC ENRICHMENT RESULTS FOR DLPFC REFERENCE MARKER GENE SET #

layer_modeling_results <- spatialLIBD::fetch_data(type = "spatialDLPFC_Visium_modeling_results")
t1 = layer_modeling_results$enrichment[,c(grep("t_stat",colnames(layer_modeling_results$enrichment), value=T),"ensembl")]
fix.names = c("Sp09D01"="Mng","Sp09D02"="L1","Sp09D03"="L2","Sp09D04"="L5","Sp09D05"="L3","Sp09D06"="WM.1","Sp09D07"="L6","Sp09D08"="L4","Sp09D09"="WM.2")
m1 = as.matrix(t1[,1:9])
reference_groups <- sub(".*(Sp09D[0-9]+).*", "\\1", colnames(m1))
colnames(m1) <- unname(fix.names[reference_groups])
rownames(m1) = t1$ensembl

## Collect top 100 enriched genes for each domain
getTopGenes <- function(enrich_stats, top_n=100, return_matrix=FALSE) {
  rank.mtx = apply(enrich_stats, 2, rank)
  rank.mtx = (nrow(rank.mtx)+1)-rank.mtx
  top.ranks = rank.mtx<=top_n
  #warn if top genes include down-regulated genes
  if(sum(enrich_stats[top.ranks]<0)>0) warning(paste("top_n =", top_n, "produces a gene set where some top genes have negative test statistics."))
  #return rownames or matrix if requested (matrix allows to easily map top genes to cluster)
  if(return_matrix) {
    return(top.ranks)
  } else {
    top.genes = rownames(top.ranks)[rowSums(top.ranks)>0]
    return(unique(top.genes))
  }
}

top.genes = getTopGenes(m1, top_n=100)
length(top.genes) # 752

top.mtx = getTopGenes(m1, top_n=100, return_matrix=T)
top.mtx = top.mtx[top.genes,,drop=FALSE]

## Supplement with GABA, including inhibitory genes already in the reference set.
inhb.genes <- c("SLC6A1","GAD1","GAD2","SST","CCK","CNR1","TAC1","PVALB","RELN","SLC32A1")
inhb.ids <- rownames(spe)[rowData(spe)$gene_name %in% inhb.genes]
top.mtx <- cbind(top.mtx, GABA=FALSE)
extra.ids <- setdiff(inhb.ids, rownames(top.mtx))
if (length(extra.ids) > 0L) {
    top.mtx <- rbind(top.mtx, matrix(FALSE, nrow=length(extra.ids), ncol=ncol(top.mtx),
                                   dimnames=list(extra.ids, colnames(top.mtx))))
}
top.mtx[intersect(inhb.ids, rownames(top.mtx)), "GABA"] <- TRUE
top.mtx <- top.mtx[rownames(top.mtx) %in% rownames(spe),,drop=FALSE]
if (nrow(top.mtx) == 0L) stop("No reference marker genes are present in the SPE.")

## Create marker gene set identity matrix for row annotation for heatmap
row_annot = as.data.frame(apply(top.mtx, 2, as.character))
rownames(row_annot) = rownames(top.mtx)

if (!all(colnames(row_annot) %in% names(cpList$dlpfc.bright)) ||
    anyNA(cpList$dlpfc.bright[colnames(row_annot)])) {
    stop("dlpfc.bright must contain a color for every spatialDLPFC marker group.")
}

annot_colors = lapply(colnames(row_annot), function(x) {
  c("FALSE"="white","TRUE"=cpList$dlpfc.bright[[as.character(x)]])
  })
names(annot_colors) = colnames(row_annot)



# AGGREGATE MEAN NORMALIZED EXPRESSION BY PRECAST CLUSTER ONLY #

marker_ids <- rownames(top.mtx)
sce <- SingleCellExperiment(assays=list(logcounts=logcounts(spe)[marker_ids,,drop=FALSE]),
    colData=colData(spe),rowData=rowData(spe)[marker_ids,,drop=FALSE])
cat(format(Sys.time()), "Aggregating mean logcounts by ",cluster_column,"\n")
spe_summ <- aggregateAcrossCells(sce,ids=colData(sce)[,cluster_column,drop=FALSE],
    statistics="mean",use.assay.type="logcounts")
colData(spe_summ) <- colData(spe_summ)[,!duplicated(colnames(colData(spe_summ)),fromLast=TRUE),drop=FALSE]
cat(format(Sys.time()), "Cluster mean aggregation complete:",dim(spe_summ),"\n")

## Center and scale each marker gene across whole-cluster means.
scaled <- scale(t(logcounts(spe_summ)))
rownames(scaled) <- as.character(colData(spe_summ)[[cluster_column]])
scores <- sapply(colnames(row_annot), function(x) {
    c1 = rownames(row_annot)[as.logical(row_annot[,x])]
    rowMeans(scaled[,c1,drop=FALSE])
})
#### rows = PRECAST clusters, columns = marker gene sets



# ANNOTATE PRECAST CLUSTERS BASED ON MARKER SCORES #

prc_annot = apply(scores, MARGIN=1, function(x) {
    if(!any(x>0)) return("low UMI")
    ordered_prc = x[order(-x)]
    top_vs_rest = ordered_prc/ordered_prc[1]
    annot_label = names(top_vs_rest)[top_vs_rest>0.8]
    ## Merge WM.1 & WM.2 as WM
    if (all(c("WM.1","WM.2") %in% annot_label)) {
        annot_label <- c(setdiff(annot_label,c("WM.1","WM.2")),"WM")
    }
    ## Merge cortical layers as L2.3.4; separate other label types with /.
    layers <- grepl("^L[0-9]+$", annot_label)
    if (sum(layers) > 1L) {
        layer_label <- paste0("L", paste(sub("^L", "", annot_label[layers]), collapse="."))
        first_layer <- which(layers)[[1L]]
        annot_label[first_layer] <- layer_label
        annot_label <- annot_label[!layers | seq_along(annot_label) == first_layer]
    }
    paste(annot_label,collapse="/")
})
## If multiple clusters were bad match to marker genes, throw alert
if(length(grep("low UMI", prc_annot))>1) {
    warning("Multiple PRECAST clusters have low UMI and/or no marker gene enrichment. Explore these clusters or the markers used more closely to get better fitting annotations.")
}
## Now reorder to be closest to bio order
annot_order <- c("Mng","L1","L2","L3","L4","GABA","L5","L6","WM","WM.1","WM.2")
dist_mat <- adist(prc_annot, annot_order)
best_match_idx <- max.col(-dist_mat, ties.method = "first")
best_match_idx[prc_annot == "low UMI"] <- Inf
prc_sorted <- prc_annot[order(best_match_idx)]

cluster_colors <- make_PRECAST_palette(prc_sorted,cpList)
write.csv(data.frame(PRECAST_clus=names(prc_sorted),annotation=unname(prc_sorted),
                     color=unname(cluster_colors[names(prc_sorted)]),check.names=FALSE),
          paste0(cluster_column, "_cluster-annotations.csv"),row.names=FALSE)



# KEEP PLOT INPUTS IN THE TASK CACHE; PLOTTING DOES NOT UPDATE ANNOTATIONS #

spot_annotations <- data.frame(key=spe$key,
    cluster=as.character(colData(spe)[[cluster_column]]))
save(spe_summ,row_annot,scores,prc_annot,prc_sorted,cluster_colors,
     cluster_column,marker_ids,spot_annotations,
     file=paste0(cluster_column,"_annotation-plot-data.Rdata"))

cat("\nReproducibility information:\n\n")
print(sessioninfo::session_info(info = c("platform", "packages", "external")))
