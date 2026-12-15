args <- commandArgs(trailingOnly=TRUE)
if (length(args)!=2L) {
    stop("Usage: Rscript plot_enrichment_compare-sn-srt.R <SZBD_t_statistics> <SZBD_top_markers>")
}
options(device=function(...) grDevices::pdf(file=NULL,...))

## Cache downloaded reference data within nextflow task.
cache_dir <- file.path(getwd(), "ExperimentHub_cache")
dir.create(cache_dir, recursive=TRUE, showWarnings=FALSE)
Sys.setenv(
    EXPERIMENT_HUB_CACHE=cache_dir,
    ANNOTATION_HUB_CACHE=cache_dir,
    BFC_CACHE=cache_dir
)

suppressPackageStartupMessages({
  library(spatialLIBD)
  library(dplyr)
  library(ggplot2)
})
set.seed(123)

# LOAD SZBD CONTROL ENRICHMENT AND SPATIALDLPFC REFERENCE RESULTS #
sn.mtx = as.matrix(read.csv(args[[1L]], row.names=1, check.names=FALSE))
load(args[[2L]])
top.sn.genes = top.genes

#### https://www.bioconductor.org/packages/release/data/experiment/vignettes/spatialLIBD/inst/doc/spatialLIBD.html#spatiallibd-functions
#### We already covered fetch_data() which allows you to download the Human DLPFC Visium data from LIBD researchers and colleagues (Maynard, Collado-Torres, Weber et al., 2021).
### in the user guide/ function list I found the key for the 2024 dlPFC results
layer_modeling_results <- fetch_data(type = "spatialDLPFC_Visium_modeling_results")
t1 = layer_modeling_results$enrichment[,c(grep("t_stat",colnames(layer_modeling_results$enrichment), value=T),"ensembl")]
fix.names = c("Sp09D01"="Mng","Sp09D02"="L1","Sp09D03"="L2","Sp09D04"="L5","Sp09D05"="L3","Sp09D06"="WM.1","Sp09D07"="L6","Sp09D08"="L4","Sp09D09"="WM.2")
m1 = as.matrix(t1[,1:9])
colnames(m1) <- unname(fix.names)
rownames(m1) = t1$ensembl
dim(m1) #12225 9

# ref.mtx = literature reference mtx
# marker.genes = query top genes set
# query.mtx = query mtx
correlateEnrichment <- function(ref.mtx, marker.genes, query.mtx) {
    ## Restrict to overlapping genes
    gene.set = Reduce(intersect,list(rownames(ref.mtx),marker.genes,rownames(query.mtx)))
    if (length(gene.set)<2L) stop("Fewer than two overlapping marker genes for spatial registration.")
    ## Subset t-stat matricex to overlapping genes
    ref.mtx <- ref.mtx[gene.set,,drop=FALSE]
    query.mtx <- query.mtx[gene.set,,drop=FALSE]
    ## Correlate and format as data.frame
    cor.res = cor(ref.mtx, query.mtx)
    cor.df = tibble::rownames_to_column(as.data.frame(cor.res), var="ref_annotation") %>%
        tidyr::pivot_longer(all_of(colnames(cor.res)), names_to="query_annotation", values_to="pearson_r")
    return(cor.df)
}


# COMPARE REFERENCES USING EACH REFERENCE MARKER SET #

getTopGenes <- function(enrich_stats, top_n=100, return_matrix=FALSE) {
    rank.mtx = apply(enrich_stats, 2, function(x) rank(-x, ties.method="first")) # new tie behavior to be consistent with dplyr filters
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
top.spd.genes = getTopGenes(m1, top_n=100)
spd.df <- correlateEnrichment(sn.mtx, top.spd.genes, m1) %>%
    mutate(ref_annotation=factor(ref_annotation, levels=c("Micro.Vasc","Astro","L2","L3","L4","Inhb","L5","L6","Oligo")),
        reference="spatialDLPFC genes", query_source="spatialDLPFC")
sn.df <- correlateEnrichment(sn.mtx, top.sn.genes, m1) %>%
    mutate(ref_annotation=factor(ref_annotation, levels=c("Micro.Vasc","Astro","L2","L3","L4","Inhb","L5","L6","Oligo")),
        reference="SZBDMulti-seq genes", query_source="spatialDLPFC")
cor.df = bind_rows(spd.df, sn.df) %>%
    mutate(query_annotation= factor(query_annotation, levels=rev(c("Mng","L1","L2","L3","L4","L5","L6","WM.1","WM.2"))),
        reference= factor(reference, levels=c("spatialDLPFC genes","SZBDMulti-seq genes"),
            labels=c("spatialDLPFC\nmarker genes","SZBDMulti-seq\nmarker genes")))

p1 <- ggplot(cor.df, aes(x=ref_annotation, y=query_annotation, fill=pearson_r))+
    geom_tile(color="grey50", linewidth=.1)+
    scale_fill_gradientn("Pearson\nrho", 
        colors=colorRampPalette(RColorBrewer::brewer.pal(n=7, "RdBu")[7:1])(20),
        limits=c(-1, 1))+
    facet_grid(cols=vars(reference), scales="free_x")+
    labs(title="All genes present in both enrichment models")+
    theme_minimal()+theme(panel.grid= element_blank(), aspect.ratio=1,
                    legend.key.width=unit(8,"pt"), legend.key.height=unit(10,"pt"),
                    legend.title = element_text(size=7), legend.text = element_text(size=6),
                    text=element_text(size=10),
                    axis.title.x=element_blank(), axis.title.y=element_blank(),
                    axis.ticks = element_line(color="grey50", linewidth=.3), axis.text.y=element_text(color="black"),
                    axis.text.x= element_text(angle=90, hjust=1, vjust=.5, size=6, color="black"))

# COMPARE REFERENCES USING ALL SHARED GENES #

shared.genes = intersect(rownames(sn.mtx),rownames(m1))
cat("\nNumber of shared reference genes:",length(shared.genes),"\n")
full.df <- correlateEnrichment(sn.mtx, shared.genes, m1) %>%
    mutate(ref_annotation=factor(ref_annotation, levels=c("Micro.Vasc","Astro","L2","L3","L4","Inhb","L5","L6","Oligo")),
        query_annotation=factor(query_annotation, levels=rev(c("Mng","L1","L2","L3","L4","L5","L6","WM.1","WM.2"))))

p2 <- p1+facet_null()+theme(aspect.ratio=1)
p2$data <- full.df

pdf("spatial-registration_sn-vs-SRT_ref-genes-only.pdf",width=3,height=2)
print(p1)
print(p2)
dev.off()


cat("\nReproducibility information:\n\n")
print(sessioninfo::session_info(info = c("platform", "packages", "external")))
