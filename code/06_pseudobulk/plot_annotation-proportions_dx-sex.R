args <- commandArgs(trailingOnly=TRUE)
if (length(args)!=3L) {
    stop("Usage: Rscript plot_annotation-proportions_dx-sex.R <domain_sp_pseudobulk> <domain_ct_pseudobulk> <color_palettes>")
}
output_prefix <- strsplit(basename(args[[1L]]),"_",fixed=TRUE)[[1L]][2L]
stopifnot(identical(output_prefix,strsplit(basename(args[[2L]]),"_",fixed=TRUE)[[1L]][2L]))
options(device=function(...) grDevices::pdf(file=NULL,...))

suppressPackageStartupMessages({
    library(SingleCellExperiment)
    library(dplyr)
    library(ggplot2)
})


# LOAD EACH ANNOTATION WITHOUT OVERWRITING THE OTHER PSEUDOBULK OBJECT #

read_annotation <- function(pseudobulk_file,annotation) {
    load(pseudobulk_file)
    stopifnot(all(c("dx","sex",annotation,"nobs") %in% colnames(colData(se_pseudo))))
    cdata <- as.data.frame(colData(se_pseudo))
    cdata$domain <- cdata[[annotation]]
    cdata$annotation <- if (annotation=="domain_sp") "domain-SP" else "domain-CT"
    cdata[,c("dx","sex","annotation","domain","nobs")]
}
cdata <- bind_rows(read_annotation(args[[1L]],"domain_sp"),
                   read_annotation(args[[2L]],"domain_ct"))

cpList <- readRDS(args[[3L]])
col.pal <- c(cpList$transfer.bright,cpList$smoothed.bright)
## L5 and L6 occur in both palettes with the same colors.
col.pal <- col.pal[!duplicated(names(col.pal))]


# TOTAL RETAINED OBSERVATIONS BY DIAGNOSIS, SEX AND DOMAIN #

cdata <- cdata %>%
    group_by(dx,sex,annotation,domain) %>%
    summarise(nobs=sum(nobs),.groups="drop") %>%
    mutate(domain=factor(domain,levels=rev(c("M.V","Ast","L1","L2","L2.3","L3.4",
                                            "L4","Inb","L5","L6","WM","Olg"))),
           annotation=factor(annotation,levels=c("domain-SP","domain-CT")),
           dx_sex=factor(paste(dx,sex),levels=rev(c("NTC F","NTC M","MDD F","MDD M","BD F","BD M"))))


# STACKED COUNTS USING THE ORIGINAL FIGURE 1 DIMENSIONS #

p1 <- ggplot(cdata,aes(x=nobs,y=dx_sex,fill=domain))+
    geom_bar(stat="identity",position="stack")+
    scale_fill_manual(values=col.pal)+
    facet_grid(rows=vars(annotation))+
    scale_x_continuous(breaks=c(0,25000,50000,75000),labels=c("0","25k","50k","75k"))+
    labs(x="spots",y=NULL)+
    theme_bw()+theme(panel.grid.minor=element_blank(),panel.grid.major.y=element_blank(),
                     text=element_text(size=6),legend.position="none")

pdf(paste0(output_prefix,"_domain-sp-ct_dx-sex_domain-distribution.pdf"),width=1.5,height=2)
print(p1)
dev.off()

cat("\nReproducibility information:\n\n")
print(sessioninfo::session_info(info = c("platform", "packages", "external")))
