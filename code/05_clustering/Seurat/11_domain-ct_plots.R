args <- commandArgs(trailingOnly=TRUE)
if (length(args) != 4L) {
    stop("Usage: Rscript 11_domain-ct_plots.R <cluster_coldata> <transfer_results> <color_palettes> <assay_h5>")
}
h5_prefix <- sub("assays\\.h5$", "", basename(args[[4L]]))

suppressPackageStartupMessages({
    library(SpatialExperiment)
    library(HDF5Array)
    library(dplyr)
    library(ggplot2)
    library(escheR)
    library(ggspavis)
    library(gridExtra)
    library(ggrastr)
})
set.seed(123)


# LOAD UPDATED CLUSTER ANNOTATIONS, PREDICTION SCORES, AND PALETTES #

clus.df <- read.csv(args[[1L]],row.names=1,check.names=FALSE)
mbv.results <- read.csv(args[[2L]],row.names=1,check.names=FALSE)
cpList <- readRDS(args[[3L]])
stopifnot(all(c("key","domain_sp","domain_ct","seurat_low.res","precast_k9_n1663_f") %in% colnames(clus.df)),
          setequal(rownames(mbv.results),clus.df$key[!clus.df$remove_spots]),
          is.numeric(mbv.results$prediction.score.max))
## CSV loading drops factor levels; restore the biological plotting order.
clus.df$domain_ct <- factor(clus.df$domain_ct,
    levels=c("M.V","Ast","L2.3","L4","Inb","L5","L6","Olg"))


# PREPARE QC-RETAINED SPOTS FOR PLOTTING #

plot.df <- clus.df[!clus.df$remove_spots,,drop=FALSE]
plot.df$prediction.score.max <- mbv.results$prediction.score.max[
    match(plot.df$key,rownames(mbv.results))]
if (anyNA(plot.df$domain_ct)) stop("Unexpected transferred label in QC-retained spots.")

spe <- loadHDF5SummarizedExperiment(dir=dirname(args[[4L]]), prefix=h5_prefix)
stopifnot(!anyNA(spe$key), !anyDuplicated(spe$key), setequal(spe$key,plot.df$key))
spot_index <- match(spe$key,plot.df$key)
spe$seurat_low.res <- factor(plot.df$seurat_low.res[spot_index],
    levels=c("Micro.Vasc","Astro","L2","L3","L4","Inhb","L5","L6","Oligo"))
spe$domain_ct <- plot.df$domain_ct[spot_index]


# EXAMPLE OF ORIGINAL AND MERGED DOMAIN-CT LABELS #

spe_sub <- spe[,spe$sample_id=="V13B23-308_D1"]
if (ncol(spe_sub) == 0L) {
    warning("Skipping original/merged example: V13B23-308_D1 is not in this subset.")
} else {
    pdf(file="MBv-label-transfer_original-merged-domain-ct_spot-plot.pdf", width=6, height=2.5)
    p1 <- make_escheR(spe_sub) %>% add_fill(var="seurat_low.res", point_size=.8)
    p1 <- p1 + scale_fill_manual(values=cpList$low.res.bright, guide="none") +
        labs(title="MBv label transfer\n(original)") + theme(plot.title=element_text(size=14, hjust=.5))
    p <- make_escheR(spe_sub) %>% add_fill(var="domain_ct", point_size=.8)
    p2 <- p + scale_fill_manual(values=cpList$transfer.bright, guide="none") +
        labs(title="MBv label transfer\n(L2/3 merged)") + theme(plot.title=element_text(size=14, hjust=.5))
    p3 <- p + scale_fill_manual(values=cpList$transfer.bright, guide="none") +
        labs(title="Domain-CT") + theme(plot.title=element_text(size=14, hjust=.5))

    ## Preserve the reference page dimensions and spot size.
    grid.arrange(rasterize(p1, dpi=300), rasterize(p2, dpi=300), rasterize(p3, dpi=300), ncol=3)
    dev.off()
}


# TRANSFERRED LABELS WITHIN THE ORIGINAL LOW-UMI CLUSTER #

plot.df$dx_sex <- factor(paste(plot.df$dx,plot.df$sex),
    levels=c("NTC F","NTC M","MDD F","MDD M","BD F","BD M"))
pdf(file="MBv-label-transfer_low-UMI-proportion.pdf", height=4, width=3)
p <- ggplot(filter(plot.df,precast_k9_n1663_f=="low UMI"),
            aes(x=sample_id,fill=domain_ct)) +
    geom_bar(stat="count", position="stack", color="black", linewidth=.1) +
    facet_wrap(vars(dx_sex), scales="free_x", ncol=2, drop=FALSE) +
    scale_y_continuous(expand=expansion(0)) +
    scale_fill_manual(values=cpList$transfer.bright, guide="none") +
    labs(fill="Domain-CT", y="# spots") +
    theme_minimal() + theme(axis.text.x=element_blank(),text=element_text(size=8),
        panel.grid.minor=element_blank(),panel.grid.major.x=element_blank(),
        axis.ticks=element_line(color="black",linewidth=.3))
print(p)
dev.off()


# DOMAIN-SP AND DOMAIN-CT AGREEMENT AND PREDICTION SCORES #

## Combine the dropped PRECAST categories, matching the Figure 1H reference.
plot.df$domain_sp_plot <- factor(as.character(plot.df$domain_sp),
    levels=c("L1","L2","L3.4","L5","L6","WM",
             "dropped.Mng","dropped.GABA","dropped.lowUMI"),
    labels=c("L1","L2","L3.4","L5","L6","WM","dropped","dropped","dropped"))
if (anyNA(plot.df$domain_sp_plot)) stop("Unexpected Domain-SP label in QC-retained spots.")
spots.df <- group_by(plot.df,domain_sp_plot,domain_ct) %>%
    summarise(n=n(),avg.score=mean(prediction.score.max),.groups="drop") %>%
    mutate(domain_sp_plot=factor(domain_sp_plot,levels=rev(levels(plot.df$domain_sp_plot))))
pdf(file="domain-SP-CT_compare_count-prediction-score_dotplot.pdf",
    width=3.4, height=3)
p <- ggplot(spots.df,aes(x=domain_ct,y=domain_sp_plot,size=n,color=avg.score)) +
    geom_point() +
    scale_color_gradientn("Avg. Seurat\nprediction\nscore",
        colors=c("white",RColorBrewer::brewer.pal(n=5,"Greys")), limits=c(0,1)) +
    scale_size("# spots",range=c(0,6),breaks=c(10,30,50)*1000,
        labels=function(x) paste0(x/1000,"k")) +
    scale_y_discrete("Domain-SP") +
    labs(title="Spot-level annotation",x="Domain-CT") +
    theme_minimal() + theme(panel.grid=element_blank(),aspect.ratio=1,
        legend.key.size=grid::unit(10,"pt"),legend.title=element_text(size=8),
        legend.text=element_text(size=7),plot.title=element_text(size=10),
        plot.subtitle=element_text(size=8),
        axis.text.x=element_text(angle=90,hjust=1,vjust=.5))
print(p)
dev.off()

cat("\nReproducibility information:\n\n")
print(sessioninfo::session_info(info = c("platform", "packages", "external")))