args <- commandArgs(trailingOnly=TRUE)
if (length(args)!=5L) {
    stop("Usage: Rscript plot_DE-results_p-val-histogram.R <formatting_functions> <output_prefix> <annotation> <results_dir> <fits_dir>")
}
options(device=function(...) grDevices::pdf(file=NULL,...))
suppressPackageStartupMessages({
    library(limma)
    library(dplyr)
    library(ggplot2)
    library(gridExtra)
})
source(args[[1L]],local=TRUE)
output_prefix <- args[[2L]]
annotation <- args[[3L]]
results_dir <- args[[4L]]
fits_dir <- args[[5L]]


# LOAD THE OVERALL F TESTS AND CALCULATE THE PER-DOMAIN F TESTS #

f_files <- list.files(results_dir,pattern="_F-test\\.csv$",full.names=TRUE)
if (!length(f_files)) stop("No F-test tables found in ",results_dir)
fList <- lapply(f_files,function(file) read.csv(file,check.names=FALSE))
names(fList) <- sub("^(whole-tissue|domain-restricted)-model_.*$","\\1",basename(f_files))
stopifnot(!anyDuplicated(names(fList)),all(names(fList) %in% c("whole-tissue","domain-restricted")))

if ("domain-restricted" %in% names(fList)) {
    ## Domain names are recorded in the contrast columns of the overall F-test CSV.
    domain_names <- sub("_F_NTC\\.MDD$","",grep("_F_NTC\\.MDD$",colnames(fList[['domain-restricted']]),value=TRUE))
    if (!length(domain_names)) stop("No domain contrast columns found in the F-test table.")
    fit_file <- file.path(fits_dir,paste0("lmFit-voom_domain-restricted-model_",output_prefix,".rda"))
    results <- readRDS(fit_file)
    comparisons <- data.frame(
        sex=rep(c("F","M"),each=3),
        group=rep(c("NTC.MDD","NTC.BD","MDD.BD"),2),
        dx_reference=rep(c("NTC","NTC","MDD"),2),
        dx_comparison=rep(c("MDD","BD","BD"),2)
    )
    comparisons <- do.call(rbind,lapply(domain_names,function(x) {
        tmp <- comparisons
        tmp$annotation <- x
        tmp$coef <- paste(x,tmp$sex,tmp$group,sep="_")
        tmp$reference <- paste0("group",tmp$dx_reference,".",x,".",tmp$sex)
        tmp$comparison <- paste0("group",tmp$dx_comparison,".",x,".",tmp$sex)
        tmp
    }))
    eb <- eBayes(groupContrasts(results,comparisons),trend=TRUE,robust=TRUE)
    ## Test the six diagnosis contrasts jointly within each domain, as historically.
    domain.f <- bind_rows(lapply(domain_names,function(x) {
        tmp <- topTable(eb,coef=comparisons$coef[comparisons$annotation==x],n=Inf,sort.by="none")
        tmp$annotation <- x
        tmp
    }))
    domain.f$annotation <- factor(domain.f$annotation,levels=domain_names)
}


# PLOT RAW F-TEST P VALUES #

pvalHistogram <- function(plot.df) {
    ggplot(plot.df,aes(x=P.Value))+
        geom_histogram(bins=30)+scale_x_continuous(breaks=c(0,.5,1))+
        coord_cartesian(xlim=c(0,1))+
        labs(x="F test p value")+
        theme_minimal()+theme(panel.grid.minor=element_blank())
}

plotList <- list()
if ("whole-tissue" %in% names(fList)) {
    plotList[[length(plotList)+1L]] <- pvalHistogram(fList[['whole-tissue']])+
        labs(subtitle=paste0("Whole-tissue (",annotation,")"),title="~ 0 + dx*sex")
}
if ("domain-restricted" %in% names(fList)) {
    plotList[[length(plotList)+1L]] <- pvalHistogram(fList[['domain-restricted']])+
        labs(subtitle=paste0("Domain-restricted (",annotation,")"),title="~ 0 + dx*sex*annotation")
}

## Overall tests share the top row; domain-specific tests occupy two columns below.
top_row <- arrangeGrob(grobs=plotList,ncol=length(plotList))
if ("domain-restricted" %in% names(fList)) {
    ph3 <- pvalHistogram(domain.f)+
        facet_wrap(vars(annotation),ncol=2,scales="free_y")+
        labs(subtitle=paste0("Domain-restricted (",annotation,")"),title="Within domain: ~ 0 + dx*sex")
    domain_rows <- ceiling(length(domain_names)/2)
    plot_grob <- arrangeGrob(top_row,ph3,ncol=1,heights=c(1,domain_rows))
    pdf_height <- 2.75*(1+domain_rows)
} else {
    plot_grob <- top_row
    pdf_height <- 2.75
}
pdf(file=paste0(output_prefix,"_p-val-histogram.pdf"),width=6,height=pdf_height)
grid::grid.draw(plot_grob)
dev.off()

cat("\nReproducibility information:\n\n")
print(sessioninfo::session_info(info=c("platform","packages","external")))
