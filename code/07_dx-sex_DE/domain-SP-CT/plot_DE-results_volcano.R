args <- commandArgs(trailingOnly=TRUE)
if (length(args)!=4L) {
    stop("Usage: Rscript plot_DE-results_volcano.R <load_DEGs_functions> <output_prefix> <Ast|Inb> <de_output_dir>")
}
## Prevent an implicit graphics device from creating an empty Rplots.pdf.
options(device=function(...) grDevices::pdf(file=NULL,...))

suppressPackageStartupMessages({
    library(dplyr)
    library(ggplot2)
    library(gridExtra)
    library(ggrastr)
})
source(args[[1L]],local=TRUE)
output_prefix <- args[[2L]]
ct <- args[[3L]]
if (!ct %in% c("Ast","Inb")) stop("Select Ast or Inb.")
annotation <- paste0(ct,"-CT")
results_dir <- args[[4L]]


# LOAD THE MATCHED MODEL RESULTS #

## Match the completed whole-tissue and domain-restricted models for one CT.
model_prefixes <- paste0(c("whole-tissue","domain-restricted"),"-model_",ct,"-CT-by-domain-SP")
t_files <- file.path(results_dir,"DE-results",paste0(model_prefixes,"_moderated-t-test.csv"))
deg_files <- file.path(results_dir,"DEG-summary",paste0(model_prefixes,"_degs-F-test-t-test.csv"))
if (!all(file.exists(c(t_files,deg_files)))) stop("Missing matched DE tables for ",ct," in ",results_dir)
deList <- load_DEG_tables(t_files,deg_files,source=annotation)
de.df = bind_rows(deList)

## Preserve domain order from the formatter and place whole-tissue results first.
domain_levels = unique(as.character(de.df$annotation[de.df$model_type=="domain-restricted"]))
de.df$annotation = factor(de.df$annotation,levels=c("all",domain_levels))
## Zero adjusted P values are displayed at the floating-point floor.
de.df$neg_log10_p = -log10(pmax(de.df$adj.P.Val,.Machine$double.xmin))
if (any(!is.finite(de.df$logFC)) || any(!is.finite(de.df$neg_log10_p))) {
    stop("Volcano plots require finite logFC and non-missing adjusted P values.")
}


# CREATE VOLCANO PLOTS WITH DATA-DRIVEN LIMITS #

volcanoPlot <- function(plot.df) {
    x_limit = max(abs(plot.df$logFC))
    if (x_limit==0) x_limit = 1
    y_limit = max(plot.df$neg_log10_p)
    if (y_limit==0) y_limit = 1
    ggplot(plot.df,aes(x=logFC,y=neg_log10_p))+
        rasterize(geom_point(size=.1,color="grey"),dpi=300)+
        rasterize(geom_point(data=filter(plot.df,adj.P.Val2<.05),size=.1,color="black"),dpi=300)+
        facet_grid(cols=vars(sex.group),rows=vars(annotation),drop=FALSE)+
        coord_cartesian(xlim=c(-x_limit,x_limit)*1.05,ylim=c(0,y_limit*1.05))+
        labs(y="-log10(adj. P)")+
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
    plotList[[length(plotList)+1L]] <- volcanoPlot(plot.df)+theme(axis.title.x=element_blank())
    plot_heights <- c(plot_heights,1)
}
if (length(domain_levels)) {
    plot.df = filter(de.df,model_type=="domain-restricted")
    plot.df$annotation = droplevels(plot.df$annotation)
    plotList[[length(plotList)+1L]] <- volcanoPlot(plot.df)
    plot_heights <- c(plot_heights,length(domain_levels))
}
plot_grob <- arrangeGrob(grobs=plotList,ncol=1,heights=plot_heights)
pdf(file=paste0(output_prefix,"_all-volcanoes.pdf"),width=6,height=sum(plot_heights))
grid::grid.draw(plot_grob)
dev.off()

cat("\nReproducibility information:\n\n")
print(sessioninfo::session_info(info=c("platform","packages","external")))
