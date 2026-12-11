args <- commandArgs(trailingOnly=TRUE)
if (length(args) != 1L) {
    stop("Usage: Rscript plot_nnSVG_selection.R <plot_data_rds>")
}

suppressPackageStartupMessages({
    library(ggplot2)
    library(gridExtra)
})

plot_data <- readRDS(args[[1L]])


# PLOT THE SVG SELECTION STEPS #

pdf(NULL)

## Genes detected in >10% of spots.
p0 <- ggplot(data.frame(prop_spots_nonzero=plot_data$p0), aes(x=prop_spots_nonzero))+
    geom_histogram(bins=50)+geom_vline(xintercept=.1, color="red", lty=2)+
    labs(title="nnSVG min. expr.: >10% of spots")+
    theme_minimal()+theme(text=element_text(size=10), plot.title.position="plot")

## Genes significant in at least 10 samples.
p1 <- ggplot(data.frame(n_sig=plot_data$p1), aes(x=n_sig))+
    geom_histogram(bins=50)+geom_vline(xintercept=10, color="red", lty=2)+
    labs(title="SVGs sig. in at least 10 samples")+
    theme_minimal()+theme(text=element_text(size=10), plot.title.position="plot")

## Genes significant in at least 33% of models.
p2 <- ggplot(data.frame(prop_sig=plot_data$p2), aes(x=prop_sig))+
    geom_histogram(bins=50)+geom_vline(xintercept=.33, color="red", lty=2)+
    labs(title="SVGs sig. in >=33% of models", x="n_sig/n_run")+
    theme_minimal()+theme(text=element_text(size=10), plot.title.position="plot")

## Genes ranked in the top 500 in at least one significant sample.
p3 <- ggplot(data.frame(min_rank=plot_data$p3), aes(x=min_rank))+
    geom_histogram(aes(fill=min_rank<=500), bins=50)+
    scale_fill_manual(values=c("TRUE"="red", "FALSE"="grey35"), guide="none")+
    geom_vline(xintercept=500, color="red", lty=2)+
    labs(title="SVGs sig. & ranked in top 500")+
    theme_minimal()+theme(text=element_text(size=10), plot.title.position="plot")+
    geom_text(
        data=data.frame(label=paste(plot_data$n_svg, "SVGs")),
        aes(x=Inf, y=Inf, label=label), inherit.aes=FALSE,
        hjust=1.1, vjust=1.3, size=3
    )


# SAVE FILTERING PLOTS #

svg_plots <- arrangeGrob(p0, p1, p2, p3, ncol=2)
dev.off()
ggsave("nnSVG_plots.png", plot=svg_plots, height=6, width=6, bg="white")

cat("\nReproducibility information:\n\n")
print(sessioninfo::session_info(info = c("platform", "packages", "external")))
