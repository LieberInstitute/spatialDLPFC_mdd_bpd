args <- commandArgs(trailingOnly=TRUE)
if (!length(args) %in% c(3L,4L)) {
    stop("Usage: Rscript plot_enrichment_spatial-registration.R <t_statistics> <top_markers> <annotation> [SZBD_t_statistics]")
}
annotation <- args[[3L]]
output_prefix <- sub("^marker-enrichment_","",sub("_t-stat\\.csv$","",basename(args[[1L]])))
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

# LOAD IN DE NOVO ENRICHMENT RESULTS #
t.mtx = as.matrix(read.csv(args[[1L]], row.names=1, check.names=FALSE))

## If rebuild and exists, load SZBD too
sn.mtx = if (length(args)==4L) as.matrix(read.csv(args[[4L]], row.names=1, check.names=FALSE)) else NULL

# LOAD IN MBV ENRICHED FEATURE LISTS #
load(args[[2L]])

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
# marker.genes = MBv top genes set
# mbv.mtx = MBv query mtx
correlateEnrichment <- function(ref.mtx, marker.genes, mbv.mtx) {
    ## Restrict to overlapping genes
    gene.set = Reduce(intersect,list(rownames(ref.mtx),marker.genes,rownames(mbv.mtx)))
    if (length(gene.set)<2L) stop("Fewer than two overlapping marker genes for spatial registration.")
    ## Subset t-stat matricex to overlapping genes
    ref.mtx <- ref.mtx[gene.set,,drop=FALSE]
    mbv.mtx <- mbv.mtx[gene.set,,drop=FALSE]
    ## Correlate and format as data.frame
    cor.res = cor(ref.mtx, mbv.mtx)
    cor.df = tibble::rownames_to_column(as.data.frame(cor.res), var="ref_annotation") %>%
        tidyr::pivot_longer(all_of(colnames(cor.res)), names_to="MBv_annotation", values_to="pearson_r")
    return(cor.df)
}


spd.df <- correlateEnrichment(m1, top.genes, t.mtx) %>%
    mutate(ref_annotation=factor(ref_annotation, levels=c("Mng","L1","L2","L3","L4","L5","L6","WM.1","WM.2")),
        #MBv_annotation=factor(MBv_annotation, levels=colnames(t.mtx)),
        reference="spatialDLPFC", MBv_source=annotation)

sn.df <- NULL
if (!is.null(sn.mtx)) sn.df <- correlateEnrichment(sn.mtx, top.genes, t.mtx) %>%
    mutate(ref_annotation=factor(ref_annotation, levels=c("Micro.Vasc","Astro","L2","L3","L4","Inhb","L5","L6","Oligo")),
        #MBv_annotation=factor(MBv_annotation, levels=colnames(t.mtx)),
        reference="SZBDMulti-seq", MBv_source=annotation)

cor.df = bind_rows(spd.df, sn.df) %>%
  mutate(ref_annotation= factor(ref_annotation, levels=c("Mng","Micro.Vasc","L1","Astro","L2","L3","L4","Inhb","L5","L6","Oligo","WM.1","WM.2")),
         MBv_annotation= factor(MBv_annotation, levels=rev(colnames(t.mtx))),
         reference= factor(reference, levels=c("spatialDLPFC","SZBDMulti-seq")))

p1 <- ggplot(cor.df, aes(x=ref_annotation, y=MBv_annotation, fill=pearson_r))+
  geom_tile(color="grey50", linewidth=.1)+
  scale_fill_gradientn("Pearson\nrho", 
                       colors=colorRampPalette(RColorBrewer::brewer.pal(n=7, "RdBu")[7:1])(20),
                       limits=c(-1, 1))+
  facet_grid(cols=vars(reference), scales="free_x")+
  theme_minimal()+theme(panel.grid= element_blank(), aspect.ratio=1,
                        legend.key.width=unit(8,"pt"), legend.key.height=unit(10,"pt"),
                        legend.title = element_text(size=7), legend.text = element_text(size=6),
                        text=element_text(size=10),
                        axis.title.x=element_blank(), axis.title.y=element_blank(),
                        axis.ticks = element_line(color="grey50", linewidth=.3), axis.text.y=element_text(color="black"),
                        axis.text.x= element_text(angle=90, hjust=1, vjust=.5, size=6, color="black"))

pdf(paste0("spatial-registration_",gsub("[._]","-",annotation),"_MBv-markers-only.pdf"),width=3,height=2)
print(p1)
dev.off()

# BOTH REFERENCES TO ONE ANOTHER #

if (!is.null(sn.mtx)) {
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
            #MBv_annotation=factor(MBv_annotation, levels=c("Mng","L1","L2","L3","L4","L5","L6","WM.1","WM.2")),
            reference="spatialDLPFC genes", MBv_source="spatialDLPFC")
    top.sn.genes = getTopGenes(sn.mtx, top_n=100)
    sn.df <- correlateEnrichment(sn.mtx, top.sn.genes, m1) %>%
        mutate(ref_annotation=factor(ref_annotation, levels=c("Micro.Vasc","Astro","L2","L3","L4","Inhb","L5","L6","Oligo")),
            #MBv_annotation=factor(MBv_annotation, levels=colnames(t.mtx)),
            reference="SZBDMulti-seq genes", MBv_source="spatialDLPFC")
    cor.df = bind_rows(spd.df, sn.df) %>%
        mutate(MBv_annotation= factor(MBv_annotation, levels=rev(c("Mng","L1","L2","L3","L4","L5","L6","WM.1","WM.2"))),
            reference= factor(reference, levels=c("spatialDLPFC genes","SZBDMulti-seq genes")))
    
    p2 <- ggplot(cor.df, aes(x=ref_annotation, y=MBv_annotation, fill=pearson_r))+
        geom_tile(color="grey50", linewidth=.1)+
        scale_fill_gradientn("Pearson\nrho", 
            colors=colorRampPalette(RColorBrewer::brewer.pal(n=7, "RdBu")[7:1])(20),
            limits=c(-1, 1))+
        facet_grid(cols=vars(reference), scales="free_x")+
        theme_minimal()+theme(panel.grid= element_blank(), aspect.ratio=1,
                        legend.key.width=unit(8,"pt"), legend.key.height=unit(10,"pt"),
                        legend.title = element_text(size=7), legend.text = element_text(size=6),
                        text=element_text(size=10),
                        axis.title.x=element_blank(), axis.title.y=element_blank(),
                        axis.ticks = element_line(color="grey50", linewidth=.3), axis.text.y=element_text(color="black"),
                        axis.text.x= element_text(angle=90, hjust=1, vjust=.5, size=6, color="black"))
} else {
    p2 <- NULL
}

pdf("spatial-registration_sn-vs-SRT_ref-markers-only.pdf",width=3,height=2)
print(p2)
dev.off()

cat("\nReproducibility information:\n\n")
print(sessioninfo::session_info(info = c("platform", "packages", "external")))
