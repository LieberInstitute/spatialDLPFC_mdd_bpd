args <- commandArgs(trailingOnly=TRUE)
if (length(args)!=4L) {
    stop("Usage: Rscript plot_DE-results_p-val-histogram.R <load_DEGs_functions> <output_prefix> <annotation> <results_dir>")
}
## Prevent an implicit graphics device from creating an empty Rplots.pdf.
options(device=function(...) grDevices::pdf(file=NULL,...))

suppressPackageStartupMessages({
    library(dplyr)
    library(ggplot2)
    library(gridExtra)
})
source(args[[1L]],local=TRUE)
output_prefix <- args[[2L]]
annotation <- args[[3L]]
results_dir <- args[[4L]]


# LOAD THE MATCHED MODEL RESULTS #

t_files <- list.files(results_dir,pattern="_moderated-t-test\\.csv$",full.names=TRUE)
deg_files <- list.files(results_dir,pattern="_degs-F-test-t-test\\.csv$",full.names=TRUE)
if (!length(t_files) || !length(deg_files)) stop("No matched DE tables found in ",results_dir)
deList <- load_DEG_tables(t_files,deg_files,source=annotation)
de.df = bind_rows(deList)

## Preserve domain order from the formatter and place whole-tissue results first.
domain_levels = unique(as.character(de.df$annotation[de.df$model_type=="domain-restricted"]))
de.df$annotation = factor(de.df$annotation,levels=c("all",domain_levels))
if (any(!is.finite(de.df$P.Value)) || any(de.df$P.Value<0 | de.df$P.Value>1)) {
    stop("P-value histograms require non-missing raw P values between 0 and 1.")
}

# PLOT RAW MODERATED T-TEST P VALUES #

pvalHistogram <- function(plot.df) {
    ggplot(plot.df,aes(x=P.Value))+
        geom_histogram(breaks=seq(0,1,length.out=31))+
        facet_grid(cols=vars(sex.group),rows=vars(annotation),drop=FALSE)+
        scale_x_continuous(breaks=c(0,.5,1))+
        coord_cartesian(xlim=c(0,1))+
        labs(x="t test p value")+
        theme_minimal()+theme(panel.grid.minor=element_blank(),panel.grid.major=element_line(linewidth=.3),
            text=element_text(size=6),strip.text.y.right=element_text(angle=0),
            panel.border=element_rect(fill=NA,color="grey"),axis.ticks=element_line(color="grey",linewidth=.3),
            legend.position="none",plot.margin=margin(0,5.5,0,5.5,"pt"))
}

## One inch per annotation row and six one-inch comparison columns, as in the template.
plotList <- list()
plot_heights <- numeric()
if (any(de.df$model_type=="whole-tissue")) {
    plot.df = filter(de.df,model_type=="whole-tissue")
    plot.df$annotation = droplevels(plot.df$annotation)
    plotList[[length(plotList)+1L]] <- pvalHistogram(plot.df)+theme(axis.title.x=element_blank())
    plot_heights <- c(plot_heights,1)
}
if (length(domain_levels)) {
    plot.df = filter(de.df,model_type=="domain-restricted")
    plot.df$annotation = droplevels(plot.df$annotation)
    plotList[[length(plotList)+1L]] <- pvalHistogram(plot.df)
    plot_heights <- c(plot_heights,length(domain_levels))
}
plot_grob <- arrangeGrob(grobs=plotList,ncol=1,heights=plot_heights)
pdf(file=paste0(output_prefix,"_p-val-histogram.pdf"),width=6,height=sum(plot_heights))
grid::grid.draw(plot_grob)
dev.off()

cat("\nReproducibility information:\n\n")
print(sessioninfo::session_info(info=c("platform","packages","external")))
