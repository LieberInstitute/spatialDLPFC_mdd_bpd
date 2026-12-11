args <- commandArgs(trailingOnly=TRUE)
if (length(args) != 2L) {
    stop("Usage: Rscript plot_domain-comparison_outline-fill_spot-plots.R <assay_h5> <color_palettes>")
}
h5_prefix <- sub("assays\\.h5$", "", basename(args[[1L]]))

suppressPackageStartupMessages({
    library(SpatialExperiment)
    library(HDF5Array)
    library(dplyr)
    library(ggplot2)
    library(escheR)
    library(ggrastr)
    library(gridExtra)
})
set.seed(123)

spe <- loadHDF5SummarizedExperiment(dir=".", prefix=h5_prefix)
cpList <- readRDS(args[[2L]])


# DOMAIN-SP OUTLINE WITH EACH DOMAIN-CT LABEL FILLED #

spe_sub <- spe[,spe$sample_id=="V13B23-308_D1"]
if (ncol(spe_sub) == 0L) {
    warning("Skipping outline/fill plot: V13B23-308_D1 is not in this subset.")
} else {
    pdf(file="domain-SP-CT_sp-outline_ct-fill_spot-plot.pdf", width=8, height=4)
    plist <- lapply(levels(spe$domain_ct),function(x) {
        spe_sub$plot.me <- spe_sub$domain_ct==x
        p <- make_escheR(spe_sub) %>%
            add_ground(var="domain_sp", point_size=.5) %>%
            add_fill(var="plot.me", point_size=.5)
        p2 <- p + scale_color_manual("",values=cpList$smoothed.bright,na.value="grey") +
            scale_fill_manual("",values=c("white","black")) +
            labs(title=x) + theme(text=element_text(size=10),legend.position="none")
        rasterize(p2,layers="Point",dpi=300)
    })
    do.call(grid.arrange,c(plist,ncol=4))
    dev.off()
}

cat("\nReproducibility information:\n\n")
print(sessioninfo::session_info(info = c("platform", "packages", "external")))
