args <- commandArgs(trailingOnly=TRUE)
if (length(args) != 4L) {
    stop("Usage: Rscript 04_annot_PRECAST.R <assay_h5> <cluster_coldata> <color_palettes> <cluster_column>")
}
h5_prefix <- sub("assays\\.h5$", "", basename(args[[1L]]))
cluster_column <- args[[4L]]
stopifnot(grepl("^precast_k[0-9]+_n[0-9]+$", cluster_column))

# CACHE DOWNLOADED REFERENCE DATA WITHIN THE NEXTFLOW TASK #
cache_dir <- file.path(getwd(), "ExperimentHub_cache")
dir.create(cache_dir, recursive=TRUE, showWarnings=FALSE)
Sys.setenv(EXPERIMENT_HUB_CACHE=cache_dir, ANNOTATION_HUB_CACHE=cache_dir, BFC_CACHE=cache_dir)
suppressPackageStartupMessages({
    library(SpatialExperiment)
    library(HDF5Array)
    library(scuttle)
    library(scater)
    library(dplyr)
    library(ggplot2)
})
set.seed(123)
setAutoBlockSize(1e9)

# LOAD ONE PRECAST RESULT, NORMALIZED SPE, AND COLOR PALETTES #
spe <- loadHDF5SummarizedExperiment(dir=".", prefix=h5_prefix)
clus.df <- read.csv(args[[2L]], row.names=1, check.names=FALSE)
cpList <- readRDS(args[[3L]])
stopifnot(all(c("key", cluster_column) %in% colnames(clus.df)),
          !anyNA(clus.df$key), !anyDuplicated(clus.df$key),
          !anyNA(spe$key), !anyDuplicated(spe$key))
spot_index <- match(spe$key, clus.df$key)
if (anyNA(spot_index) || anyNA(clus.df[[cluster_column]][spot_index])) {
    stop("Every normalized SPE spot must have an assignment for ", cluster_column)
}
cluster_levels <- paste0("prc", sort(unique(as.integer(sub("^prc", "", clus.df[[cluster_column]][spot_index])))))
colData(spe)[[cluster_column]] <- factor(clus.df[[cluster_column]][spot_index], levels=cluster_levels)
stopifnot(!anyNA(colData(spe)[[cluster_column]]))



# LOAD SPATIALDLPFC ENRICHMENT RESULTS FOR DLPFC REFERENCE MARKER GENE SET #

layer_modeling_results <- spatialLIBD::fetch_data(type = "spatialDLPFC_Visium_modeling_results")
t1 = layer_modeling_results$enrichment[,c(grep("t_stat",colnames(layer_modeling_results$enrichment), value=T),"ensembl")]
fix.names = c("Sp09D01"="Mng","Sp09D02"="L1","Sp09D03"="L2","Sp09D04"="L5","Sp09D05"="L3","Sp09D06"="WM.1","Sp09D07"="L6","Sp09D08"="L4","Sp09D09"="WM.2")
m1 = as.matrix(t1[,1:9])
reference_groups <- sub(".*(Sp09D[0-9]+).*", "\\1", colnames(m1))
if (!setequal(reference_groups, names(fix.names))) stop("Unexpected spatialDLPFC marker group names.")
colnames(m1) <- unname(fix.names[reference_groups])
rownames(m1) = t1$ensembl

## Collect top 100 from each domain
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
# formatting for heatmap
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


#write.csv(score_df, paste0(cluster_column, "_marker-scores.csv"), row.names=FALSE)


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

write.csv(data.frame(PRECAST_clus=names(prc_sorted),annotation=prc_sorted,check.names=FALSE),
          paste0(cluster_column, "_cluster-annotations.csv"),row.names=FALSE)



# VISUAL AID OF MARKER SCORE-BASED ANNOTATION  #

## Barplot
score_df <- data.frame(PRECAST_clus=as.character(colData(spe_summ)[[cluster_column]]),
                       scores, check.names=FALSE)
score_df$annotation = prc_annot[as.character(score_df$PRECAST_clus)]

marker_order <- colnames(row_annot)
if (!all(marker_order %in% names(cpList$dlpfc.bright))) stop("Missing dlpfc.bright marker colors.")
plot_df <- tidyr::pivot_longer(score_df, all_of(marker_order), names_to="marker_group",values_to="scaled_avg")
plot_df$marker_group <- factor(plot_df$marker_group, levels=marker_order)
plot_df$annot_cluster <- factor(plot_df$PRECAST_clus, levels=names(prc_sorted), labels=prc_sorted)

p1 <- ggplot(plot_df, aes(x=marker_group, y=scaled_avg, fill=marker_group)) +
    geom_col(na.rm=TRUE)+geom_label(aes(label=annot_cluster, y=2, x=1), fill="white")+
    facet_wrap(vars(PRECAST_clus)) + scale_fill_manual(values=cpList$dlpfc.bright, guide="none") +
    geom_hline(yintercept=0,linetype=2) + theme_bw() +
    labs(x="spatialDLPFC-derived marker set",y="Mean scaled marker expression across the whole cluster") +
    theme(axis.text.x=element_text(angle=90,hjust=1))

## Heatmap
#### Open the file before heatmap construction to avoid an implicit Rplots.pdf.
pdf(file=paste0(cluster_column,"_spatialDLPFC-markers_initial-annotation.pdf"))
## Keep distinct PRECAST clusters separate even when descriptive names coincide.
heatmap_labels <- paste0(prc_sorted, " (", names(prc_sorted), ")")

spe_summ$heatmap_cluster <- factor(as.character(colData(spe_summ)[[cluster_column]]),
    levels=names(prc_sorted),labels=heatmap_labels)
phm <- plotGroupedHeatmap(spe_summ,features=marker_ids,group="heatmap_cluster",
    exprs_values="logcounts",color=colorRampPalette(c("white","grey90","grey70","black"))(100),
    scale=TRUE,center=TRUE,show_rownames=FALSE,cluster_col=FALSE,angle_col=90,silent=TRUE,
    annotation_row=row_annot[,rev(c("Mng","L1","L2","L3","L4","GABA","L5","L6","WM.1","WM.2"))],
    annotation_colors=annot_colors)
grid::grid.newpage()
grid::grid.draw(phm[[4]])
print(p1)
dev.off()
cat("Saved annotation scores, labels, and two-page PDF for ",cluster_column,"\n")
