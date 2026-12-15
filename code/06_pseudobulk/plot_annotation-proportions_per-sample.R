args <- commandArgs(trailingOnly=TRUE)
if (length(args)!=3L) {
    stop("Usage: Rscript plot_annotation-proportions_per-sample.R <pseudobulk_file> <annotation> <color_palettes>")
}
pseudobulk_file <- args[[1L]]
annotation <- args[[2L]]
if (!annotation %in% c("domain_sp","domain_ct")) stop("This plot supports domain_sp and domain_ct only.")
output_prefix <- paste(strsplit(basename(pseudobulk_file),"_",fixed=TRUE)[[1L]][2L],
                       gsub("[_.]","-",annotation),sep="_")
options(device=function(...) grDevices::pdf(file=NULL,...))

suppressPackageStartupMessages({
    library(SingleCellExperiment)
    library(dplyr)
    library(ggplot2)
    library(ggrastr)
})
set.seed(123)


# LOAD PSEUDOBULK OBSERVATION COUNTS AND THE ANNOTATION PALETTE #

load(pseudobulk_file)
stopifnot(all(c("sample_id","dx","sex",annotation,"nobs") %in% colnames(colData(se_pseudo))))
se_pseudo$annotation <- colData(se_pseudo)[[annotation]]
cdata <- as.data.frame(colData(se_pseudo))
cpList <- readRDS(args[[3L]])
fill.palette <- if (annotation=="domain_sp") cpList$smoothed.bright else cpList$transfer.bright


# CALCULATE ANNOTATION PROPORTIONS FROM NOBS, NOT PSEUDOBULK ROW COUNTS #

cdata <- cdata %>%
    group_by(sample_id,dx,sex,annotation) %>%
    summarise(nobs=sum(nobs),.groups="drop") %>%
    group_by(sample_id) %>%
    mutate(n_total=sum(nobs),prop_spots=nobs/n_total) %>%
    ungroup() %>%
    mutate(dx=factor(dx,levels=c("NTC","MDD","BD")),
           dx_sex=factor(paste(dx,sex),levels=c("NTC F","NTC M","MDD F","MDD M","BD F","BD M")))
stopifnot(all(cdata$n_total>0))


# ORDER CAPTURE AREAS BY WM/OLG AND THEN L6 PROPORTION RANK #

tmp1 <- group_by(cdata,annotation) %>%
    mutate(r1=rank(prop_spots)) %>%
    select(annotation,sample_id,r1)
tmp2 <- tidyr::pivot_wider(tmp1,names_from="annotation",values_from="r1",values_fill=0)
order_annotation <- if (annotation=="domain_sp") "WM" else "Olg"
## An annotation may be entirely absent in a small test subset.
for (label in c(order_annotation,"L6")) {
    if (!label %in% colnames(tmp2)) tmp2[[label]] <- 0
}
order1 <- arrange(tmp2,.data[[order_annotation]],L6)
cdata <- mutate(cdata,x_lab=factor(sample_id,levels=order1$sample_id))


# ONE PAGE PER DIAGNOSIS, WITH FEMALE AND MALE CAPTURE AREAS #

dx_levels <- intersect(c("NTC","MDD","BD"),as.character(unique(cdata$dx)))
blist <- lapply(dx_levels,function(x) {
    tmp <- filter(cdata,dx==x)
    ggplot(tmp,aes(x=x_lab,y=prop_spots,fill=annotation))+
        rasterize(geom_bar(stat="identity",position="fill",color="black",linewidth=.1),dpi=300)+
        scale_y_continuous(expand=expansion(0),breaks=c(0,.5,1),labels=c("0",".5","1"))+
        scale_x_discrete("capture area",expand=expansion(0))+
        facet_wrap(vars(dx_sex),ncol=2,scales="free_x")+
        scale_fill_manual(values=fill.palette,guide="none")+
        theme_bw()+theme(axis.text.x=element_blank(),axis.title.y=element_blank(),
                         strip.background=element_rect(fill="white",color=NA),
                         panel.grid=element_blank(),
                         axis.ticks=element_line(color="black",linewidth=.3))
})

## Preserve the 3-inch barplot width; use the lower half of the original 4-inch layout.
pdf(paste0(output_prefix,"_domain-distribution_per-sample.pdf"),width=3,height=2)
for (p in blist) print(p)
dev.off()

cat("\nReproducibility information:\n\n")
print(sessioninfo::session_info(info = c("platform", "packages", "external")))
