# These plots belong inside the Seurat/Synapse conditional workflow.
# The spot plots require unmerged MBv label-transfer results.
# These inputs are not available from the public GSE333974 supplementary observations.

args <- commandArgs(trailingOnly=TRUE)
if (length(args) != 4L) {
    stop("Usage: Rscript plot_domain-ct_spot-plots.R <cluster_coldata> <transfer_results> <color_palettes> <assay_h5>")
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


# LOAD UPDATED CLUSTER ANNOTATIONS, UNMERGED TRANSFER RESULTS, AND PALETTES #

clus.df <- read.csv(args[[1L]],row.names=1,check.names=FALSE)
mbv.results <- read.csv(args[[2L]],row.names=1,check.names=FALSE)
cpList <- readRDS(args[[3L]])
stopifnot(all(c("key","domain_sp","domain_ct","seurat_low.res","precast_k9_n1663_f") %in% colnames(clus.df)),
          setequal(rownames(mbv.results),clus.df$key[!clus.df$remove_spots]))
## CSV loading drops factor levels; restore the biological plotting order.
clus.df$domain_ct <- factor(clus.df$domain_ct,
    levels=c("M.V","Ast","L2.3","L4","Inb","L5","L6","Olg"))


# PREPARE QC-RETAINED SPOTS FOR PLOTTING #

plot.df <- clus.df[!clus.df$remove_spots,,drop=FALSE]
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


cat("\nReproducibility information:\n\n")
print(sessioninfo::session_info(info = c("platform", "packages", "external")))
