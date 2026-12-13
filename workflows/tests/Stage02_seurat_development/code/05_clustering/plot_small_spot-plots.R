args <- commandArgs(trailingOnly=TRUE)
if (length(args) != 2L) {
    stop("Usage: Rscript plot_small_spot-plots.R <assay_h5> <color_palettes>")
}
h5_prefix <- sub("assays\\.h5$", "", basename(args[[1L]]))

suppressPackageStartupMessages({
    library(SpatialExperiment)
    library(HDF5Array)
    library(dplyr)
    library(ggplot2)
    library(escheR)
    library(gridExtra)
    library(ggrastr)
})
set.seed(123)

spe <- loadHDF5SummarizedExperiment(dir=".", prefix=h5_prefix)
cpList <- readRDS(args[[2L]])


# SMALL DOMAIN-SP AND DOMAIN-CT EXAMPLE SPOT PLOTS #

spe_sub <- spe[,spe$sample_id=="V13B23-308_D1"]
if (ncol(spe_sub) == 0L) {
    warning("Skipping example spot plots: V13B23-308_D1 is not in this subset.")
} else {
    pdf(file="domain-SP-CT_small_spot-plots.pdf", width=4, height=2.5)
    spe_sp <- spe_sub[,!is.na(spe_sub$domain_sp)]
    if (ncol(spe_sp)) {
        p <- make_escheR(spe_sp) %>% add_fill(var="domain_sp", point_size=.9)
        p1 <- p + scale_fill_manual(values=cpList$smoothed.bright, guide="none") +
            theme(plot.title=element_text(size=14,hjust=.5))
    } else {
        p1 <- ggplot() + theme_void() + labs(title="No Domain-SP spots")
    }
    p <- make_escheR(spe_sub) %>% add_fill(var="domain_ct", point_size=.9)
    p2 <- p + scale_fill_manual(values=cpList$transfer.bright, guide="none") +
        theme(plot.title=element_text(size=14,hjust=.5))
    grid.arrange(rasterize(p1,dpi=300),rasterize(p2,dpi=300),ncol=2)
    dev.off()
}

cat("\nReproducibility information:\n\n")
print(sessioninfo::session_info(info = c("platform", "packages", "external")))
