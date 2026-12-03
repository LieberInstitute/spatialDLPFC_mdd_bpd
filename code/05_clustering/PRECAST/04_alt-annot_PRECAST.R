args <- commandArgs(trailingOnly=TRUE)
if (length(args) != 4L) {
    stop("Usage: Rscript 04_alt-annot_PRECAST.R <assay_h5> <cluster_coldata> <color_palettes> <cluster_column>")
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
    library(edgeR)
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



# PSEUDOBULK COUNTS BY SAMPLE AND INITIAL (UNANNOTATED) CLUSTER #

## A SingleCellExperiment avoids carrying spatial coordinates/images into pseudobulk.
sce <- SingleCellExperiment(assays=list(counts=counts(spe)), colData=colData(spe), rowData=rowData(spe))
spe_pseudo <- aggregateAcrossCells(sce,
    ids=colData(sce)[,c("sample_id", cluster_column),drop=FALSE],
    statistics="sum", store.number="nspots", use.assay.type="counts")
## This scuttle version appends grouping columns and names the count ncells.
colData(spe_pseudo) <- colData(spe_pseudo)[,!duplicated(colnames(colData(spe_pseudo)), fromLast=TRUE),drop=FALSE]
if (!"nspots" %in% colnames(colData(spe_pseudo)) && "ncells" %in% colnames(colData(spe_pseudo))) {
    colnames(colData(spe_pseudo))[colnames(colData(spe_pseudo)) == "ncells"] <- "nspots"
}
metadata_columns <- c("sample_id", "brnum", "MBv_sample", "dx", "sex", "age", "RIN", "batch", "slide", cluster_column, "nspots")
stopifnot(all(c("sample_id",cluster_column,"nspots") %in% colnames(colData(spe_pseudo))))
metadata_columns <- intersect(metadata_columns,colnames(colData(spe_pseudo)))
colData(spe_pseudo) <- colData(spe_pseudo)[,metadata_columns,drop=FALSE]
if ("dx" %in% colnames(colData(spe_pseudo))) {
    spe_pseudo$dx <- factor(spe_pseudo$dx, levels=c("NTC", "MDD", "BD"))
}
spe_pseudo$unfiltered_library_size <- colSums(counts(spe_pseudo))
cat("Pseudobulk dimensions:", dim(spe_pseudo), "\n")


# IDENTIFY THE MBV EXPRESSION FILTER SET BEFORE MITOCHONDRIAL REMOVAL #
rowData(spe_pseudo)$high_expr_group_sample_id <- filterByExpr(spe_pseudo, group=spe_pseudo$sample_id)
rowData(spe_pseudo)$high_expr_group_cluster <- filterByExpr(spe_pseudo, group=colData(spe_pseudo)[[cluster_column]])
keep.genes <- rowData(spe_pseudo)$high_expr_group_sample_id & rowData(spe_pseudo)$high_expr_group_cluster
print(with(as.data.frame(rowData(spe_pseudo)), table(high_expr_group_sample_id, high_expr_group_cluster)))
cat("Genes passing both edgeR filters:", sum(keep.genes), "\n")
if (!any(keep.genes)) stop("No genes pass the pseudobulk expression filters.")
spe_pseudo <- spe_pseudo[keep.genes,]


# CALCULATE QC, REMOVE MITOCHONDRIAL GENES, AND NORMALIZE #
mito <- grepl("MT-", rowData(spe_pseudo)$gene_name)
ribo <- grepl("RPS|RPL", rowData(spe_pseudo)$gene_name)
spe_pseudo <- addPerCellQC(spe_pseudo, subsets=list(mito=which(mito), ribo=which(ribo)))
spe_pseudo <- spe_pseudo[!mito,]
if (nrow(spe_pseudo) < 2L || any(colSums(counts(spe_pseudo)) <= 0)) {
    stop("Insufficient genes or empty pseudobulk libraries after mitochondrial removal.")
}
dge <- calcNormFactors(DGEList(counts=counts(spe_pseudo)))
normalized_counts <- cpm(dge, log=TRUE, prior.count=2)
dimnames(normalized_counts) <- dimnames(spe_pseudo)
logcounts(spe_pseudo) <- normalized_counts
## Log-CPM can legitimately be negative; require finite values, not positivity.
stopifnot(all(is.finite(logcounts(spe_pseudo))))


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


# SAVE MARKER MEMBERSHIP AND SCORE EACH PSEUDOBULK LIBRARY #
## Keep marker membership with the filtered genes, including overlapping sets.
rowData(spe_pseudo)$spatialDLPFC_markers <- vapply(rownames(spe_pseudo),function(id) {
    if (!id %in% rownames(top.mtx)) return(NA_character_)
    groups <- colnames(top.mtx)[top.mtx[id,]]
    if (!length(groups)) NA_character_ else paste(groups,collapse=";")
},character(1))

## Center/scale each gene across sample-by-cluster pseudobulk libraries.
variable <- apply(logcounts(spe_pseudo), 1, sd) > 0
marker_ids <- intersect(rownames(top.mtx), rownames(spe_pseudo)[variable])
if (length(marker_ids) == 0L) stop("No variable reference markers survive gene filtering.")
scaled <- scale(t(logcounts(spe_pseudo)[marker_ids,,drop=FALSE]))
scores <- vapply(colnames(top.mtx), function(group) {
    ids <- intersect(rownames(top.mtx)[top.mtx[,group]], marker_ids)
    if (length(ids) == 0L) {
        warning("No variable filtered genes remain for marker set ", group)
        return(rep(NA_real_, ncol(spe_pseudo)))
    }
    rowMeans(scaled[,ids,drop=FALSE])
}, numeric(ncol(spe_pseudo)))
score_df <- data.frame(sample_id=spe_pseudo$sample_id,
                       PRECAST_clus=as.character(colData(spe_pseudo)[[cluster_column]]),
                       scores, check.names=FALSE)
write.csv(score_df, paste0(cluster_column, "_marker-scores.csv"), row.names=FALSE)
## Score the settled anatomical groups using unions, rather than double-weighting
## genes that occur in both L3/L4 or both WM marker sets.
annotation_sets <- list(Mng="Mng", L1="L1", L2="L2", L3.4=c("L3","L4"),
                        GABA="GABA", L5="L5", L6="L6", WM=c("WM.1","WM.2"))
annotation_scores <- vapply(annotation_sets,function(groups) {
    ids <- intersect(rownames(top.mtx)[rowSums(top.mtx[,groups,drop=FALSE]) > 0],marker_ids)
    if (!length(ids)) return(rep(NA_real_,ncol(spe_pseudo)))
    rowMeans(scaled[,ids,drop=FALSE])
},numeric(ncol(spe_pseudo)))
cluster_scores <- aggregate(as.data.frame(annotation_scores),
    by=list(PRECAST_clus=as.character(colData(spe_pseudo)[[cluster_column]])),
    FUN=function(x) if (all(is.na(x))) NA_real_ else mean(x,na.rm=TRUE))


# DERIVE DESCRIPTIVE LABELS AND AUDIT THE SETTLED PUBLISHED MAPPING #
marker_order <- c("Mng","L1","L2","L3","L4","GABA","L5","L6","WM.1","WM.2")
cluster_labels <- vapply(seq_len(nrow(cluster_scores)),function(i) {
    values <- unlist(cluster_scores[i,names(annotation_sets)],use.names=TRUE)
    if (!any(is.finite(values))) stop("No finite marker scores for ",cluster_scores$PRECAST_clus[[i]])
    values[!is.finite(values)] <- -Inf
    if (max(values) <= 0) return("low UMI")
    ## Preserve tied top groups rather than silently choosing a name by position.
    paste(names(values)[values == max(values)],collapse="+")
},character(1))
names(cluster_labels) <- cluster_scores$PRECAST_clus
cluster_scores$suggested_annotation <- unname(cluster_labels)
## Settled K9 labels remain the reproducibility contract for smoothing/Domain-SP.
## Marker scores are evidence to review, not a reason to silently relabel them.
if (cluster_column == "precast_k9_n1663") {
    published_mapping <- c(prc5="Mng",prc3="L1",prc2="L2",prc7="L3.4",prc8="GABA",
                           prc1="L5",prc6="L6",prc9="WM",prc4="low UMI")
    if (!setequal(names(cluster_labels),names(published_mapping))) {
        stop("K9/n1663 clusters do not match the settled mapping.")
    }
    cluster_labels <- published_mapping[names(cluster_labels)]
}
cluster_scores$annotation <- unname(cluster_labels)
cluster_scores$marker_rule_agrees <- cluster_scores$suggested_annotation == cluster_scores$annotation
if (any(!cluster_scores$marker_rule_agrees)) {
    warning("Marker-score suggestions differ from settled labels; review the score CSV and PDF for: ",
        paste(cluster_scores$PRECAST_clus[!cluster_scores$marker_rule_agrees],collapse=", "))
}
write.csv(cluster_scores, paste0(cluster_column, "_cluster-annotations.csv"),row.names=FALSE)
annotation_column <- paste0(cluster_column,"_f")
canonical_order <- c("Mng","L1","L2","L3.4","GABA","L5","L6","WM","low UMI")
annotation_levels <- unique(c(canonical_order[canonical_order %in% cluster_labels], sort(setdiff(cluster_labels,canonical_order))))
clus.df[[annotation_column]] <- factor(unname(cluster_labels[as.character(clus.df[[cluster_column]])]), levels=annotation_levels)
colData(spe_pseudo)[[annotation_column]] <- factor(unname(cluster_labels[as.character(colData(spe_pseudo)[[cluster_column]])]), levels=annotation_levels)
## Each parallel task emits only its own new column; merge by key downstream.
write.csv(clus.df[,c("key",annotation_column),drop=FALSE],
          paste0(cluster_column,"_annotations.csv"),row.names=FALSE)
save(spe_pseudo, file=paste0("spe_pseudo_",cluster_column,".Rdata"))


# PLOT MARKER SCORES, LIBRARY SIZES, AND GROUPED HEATMAP #
if (!all(marker_order %in% names(cpList$dlpfc.bright))) stop("Missing dlpfc.bright marker colors.")
plot_df <- tidyr::pivot_longer(score_df, all_of(marker_order), names_to="marker_group",values_to="scaled_avg")
plot_df$marker_group <- factor(plot_df$marker_group,levels=marker_order)
plot_df$PRECAST_clus <- factor(plot_df$PRECAST_clus,levels=cluster_levels)
p1 <- ggplot(plot_df,aes(x=marker_group,y=scaled_avg,fill=marker_group)) +
    geom_violin(na.rm=TRUE,scale="width") + ggbeeswarm::geom_quasirandom(size=.5,na.rm=TRUE) +
    facet_wrap(vars(PRECAST_clus)) + scale_fill_manual(values=cpList$dlpfc.bright,guide="none") +
    geom_hline(yintercept=0,linetype=2) + theme_bw() +
    labs(x="spatialDLPFC-derived marker set",y="Scaled marker expression per pseudobulk library") +
    theme(axis.text.x=element_text(angle=90,hjust=1))
lib_df <- as.data.frame(colData(spe_pseudo))
lib_df$PRECAST_clus <- factor(lib_df[[cluster_column]],levels=cluster_levels)
lib_df$annotation <- as.character(lib_df[[annotation_column]])
p2 <- ggplot(lib_df,aes(x=PRECAST_clus,y=unfiltered_library_size/nspots,color=annotation)) +
    geom_boxplot(outlier.shape=NA) + ggbeeswarm::geom_quasirandom(size=.7) +
    scale_y_log10() + theme_bw() + labs(x="PRECAST cluster",y="Raw UMI per spot (log10 scale)",
    title="Library size supports interpretation of clusters without positive marker scores")
row_annot <- as.data.frame(lapply(as.data.frame(top.mtx[marker_ids,,drop=FALSE]),as.character))
annot_colors <- setNames(lapply(marker_order,function(group) c("FALSE"="white","TRUE"=cpList$dlpfc.bright[[group]])),marker_order)
## Open the file before heatmap construction to avoid an implicit Rplots.pdf.
pdf(file=paste0(cluster_column,"_spatialDLPFC-markers_initial-annotation.pdf"),width=12,height=9)
print(p1)
print(p2)
## Keep distinct PRECAST clusters separate even when descriptive names coincide.
heatmap_levels <- cluster_scores$PRECAST_clus[order(match(cluster_scores$annotation,annotation_levels),
    as.integer(sub("^prc","",cluster_scores$PRECAST_clus)))]
heatmap_labels <- paste0(heatmap_levels," (",cluster_labels[heatmap_levels],")")
spe_pseudo$heatmap_cluster <- factor(as.character(colData(spe_pseudo)[[cluster_column]]),
    levels=heatmap_levels,labels=heatmap_labels)
phm <- plotGroupedHeatmap(spe_pseudo,features=marker_ids,group="heatmap_cluster",
    exprs_values="logcounts",color=colorRampPalette(c("white","grey90","grey70","black"))(100),
    scale=TRUE,center=TRUE,show_rownames=FALSE,cluster_col=FALSE,angle_col=90,silent=TRUE,
    annotation_row=row_annot[,rev(marker_order),drop=FALSE],annotation_colors=annot_colors)
grid::grid.newpage()
grid::grid.draw(phm[[4]])
dev.off()
cat("Saved pseudobulk, gene filters, annotations, and three-page PDF for ",cluster_column,"\n")
