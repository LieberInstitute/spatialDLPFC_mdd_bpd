args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 3L) {
    stop("Usage: Rscript OLD-04_annot_PRECAST.R <assay_h5> <cluster_coldata> <color_palettes>")
}
h5_prefix <- sub("assays\\.h5$", "", basename(args[[1L]]))

# CACHE DOWNLOADED REFERENCE DATA WITHIN THE NEXTFLOW TASK (REMAINS IN NXF WD) #

cache_dir <- file.path(getwd(), "ExperimentHub_cache")
dir.create(cache_dir, recursive=TRUE, showWarnings=FALSE)
Sys.setenv(
    EXPERIMENT_HUB_CACHE=cache_dir,
    ANNOTATION_HUB_CACHE=cache_dir,
    BFC_CACHE=cache_dir
)

suppressPackageStartupMessages({
    library(SpatialExperiment)
    library(HDF5Array)
    library(scater)
    library(dplyr)
    library(tidyr)
    library(ggplot2)
})


# LOAD NORMALIZED SPE, CLUSTER METADATA, AND COLOR PALETTES #

spe <- loadHDF5SummarizedExperiment(dir=".", prefix=h5_prefix)
clus.df <- read.csv(args[[2L]], row.names=1, check.names=FALSE)
cpList <- readRDS(args[[3L]])
cluster_columns <- grep("^precast_k[0-9]+_n[0-9]+$", colnames(clus.df), value=TRUE)
if (length(cluster_columns) == 0L) stop("No PRECAST cluster columns found.")
stopifnot("key" %in% colnames(clus.df), !anyNA(clus.df$key), !anyDuplicated(clus.df$key),
          !anyNA(spe$key), !anyDuplicated(spe$key))
spot_index <- match(spe$key, clus.df$key)
if (anyNA(spot_index) || anyNA(clus.df[spot_index, cluster_columns, drop=FALSE])) {
    stop("Every normalized SPE spot must have an assignment for every PRECAST result.")
}


# LOAD SPATIALDLPFC REFERENCE MARKERS #

# load in spatialDLPFC enrichment results
layer_modeling_results <- spatialLIBD::fetch_data(type = "spatialDLPFC_Visium_modeling_results")
t1 = layer_modeling_results$enrichment[,c(grep("t_stat",colnames(layer_modeling_results$enrichment), value=T),"ensembl")]
fix.names = c("Sp09D01"="Mng","Sp09D02"="L1","Sp09D03"="L2","Sp09D04"="L5","Sp09D05"="L3","Sp09D06"="WM.1","Sp09D07"="L6","Sp09D08"="L4","Sp09D09"="WM.2")
m1 = as.matrix(t1[,1:9])
colnames(m1) <- fix.names
rownames(m1) = t1$ensembl
#dim(m1)

# collect top 100 from each domain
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

# Supplement with GABA, including inhibitory genes already in the reference set.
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

## Subset to top dlpfc marker genes
tmp <- spe[rownames(top.mtx),]
## Convert to SCE for error free aggregation
sce <- SingleCellExperiment(assays = list(logcounts = logcounts(tmp)), colData=colData(tmp))


# PLOT MARKER EXPRESSION FOR EACH PRECAST RESULT #

pdf(NULL) # Avoid creating an implicit Rplots.pdf during plot construction.
for (cluster_column in cluster_columns) {
    colData(sce)[[cluster_column]] <- factor(clus.df[[cluster_column]][spot_index])
    sce_summ = aggregateAcrossCells(sce, ids=colData(sce)[,cluster_column,drop=FALSE],
      statistics=c("mean"),
      use.assay.type="logcounts")

    phm = plotGroupedHeatmap(sce_summ, features=rownames(row_annot), group=cluster_column,
      exprs_values="logcounts",
      color=colorRampPalette(c("white","grey90","grey70","black"))(100),
      scale=T, center=T, show_rownames=F, cluster_col=F, angle_col=90,
      annotation_row=row_annot[,rev(c("Mng","L1","L2","L3","L4","GABA","L5","L6","WM.1","WM.2"))],
      annotation_colors=annot_colors)


    m1 = scale(t(assay(sce_summ, "logcounts"))) # 9 rows, 757 columns
    rownames(m1) <- as.character(colData(sce_summ)[[cluster_column]])
    m2 <- sapply(colnames(row_annot), function(x) {
      c1 = rownames(row_annot)[as.logical(row_annot[,x])]
      rowMeans(m1[,c1,drop=FALSE])
    })

    df1 = as.data.frame(m2) %>% tibble::rownames_to_column(var="PRECAST_clus") %>%
      tidyr::pivot_longer(all_of(colnames(row_annot)), names_to="spatialDLPFC_clus", values_to="scaled_avg")
    df1$spatialDLPFC_clus = factor(df1$spatialDLPFC_clus, levels=c("Mng","L1","L2","L3","L4","GABA","L5","L6","WM.1","WM.2"))
    p2 <- ggplot(df1, aes(x=spatialDLPFC_clus, y=scaled_avg, fill=spatialDLPFC_clus))+
      geom_bar(stat="identity")+facet_wrap(vars(PRECAST_clus))+
      scale_fill_manual(values=cpList$dlpfc.bright, guide="none")+
      labs(x="spatialDLPFC-derived marker set", y="marker expr. (scaled avg.)")+
      theme(axis.text.x=element_text(angle=90, hjust=1, vjust=.5), panel.grid.minor = element_blank())

    pdf(file=paste0(cluster_column, "_spatialDLPFC-markers_initial-annotation.pdf"))
    grid::grid.draw(phm[[4]])
    print(p2)
    dev.off()

}
dev.off()


# ADD FACTORIZED PRECAST RESULTS #

## This published mapping is specific to the original K=9, n1663 result.
if ("precast_k9_n1663" %in% cluster_columns) {
    clus.df$precast_k9_n1663_f <- factor(clus.df$precast_k9_n1663,
        levels=c("prc5","prc3","prc2","prc7","prc8","prc1","prc6","prc9","prc4"),
        labels=c("Mng","L1","L2","L3.4","GABA","L5","L6","WM","low UMI"))
}
other_columns <- setdiff(cluster_columns, "precast_k9_n1663")
if (length(other_columns) > 0L) {
    warning("Keeping prc labels without fixed annotations for: ", paste(other_columns, collapse=", "),
            ". The published mapping only applies to K=9, n1663; review marker plots for other results.")
}
write.csv(clus.df, "colData_clusters.csv", row.names=TRUE)
