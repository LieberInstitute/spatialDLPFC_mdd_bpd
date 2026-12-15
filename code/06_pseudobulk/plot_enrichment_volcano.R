args <- commandArgs(trailingOnly=TRUE)
if (length(args)!=4L) {
    stop("Usage: Rscript plot_enrichment_volcano.R <enrichment_csv> <top_markers> <annotation> <color_palettes>")
}
annotation <- args[[3L]]
output_prefix <- sub("_all-results\\.csv$","",basename(args[[1L]]))
options(device=function(...) grDevices::pdf(file=NULL,...))

suppressPackageStartupMessages({
	library(dplyr)
	library(ggplot2)
	library(ggh4x)
    library(ggrastr)
})
set.seed(123)

# READ IN RESULTS AND COLOR PALETTE #
enrich.df <- read.csv(args[[1L]])
load(args[[2L]])

cpList <- readRDS(args[[4L]])
## Use the bright palette corresponding to the requested annotation.
palette_name <- switch(annotation,
    "seurat_low.res"="low.res.bright",
    "domain_sp"="smoothed.bright",
    "smoothed_k9_n1663_f"="smoothed.bright",
    "domain_ct"="transfer.bright",
    stop("No cluster palette specified for annotation: ",annotation)
)

clus.pal <- c(cpList[[gsub("bright", "light", palette_name)]])
if(annotation=="smoothed_k9_1663_f") clus.pal["low UMI"] <- "grey50"
cat("\nCluster palette:", palette_name,"\n")

## Preserve the annotation order from the enrichment results.
enrich.df$annotation <- factor(enrich.df$annotation, levels=levels(top.df$annotation))
stopifnot(!anyNA(enrich.df$annotation))
clus.pal <- clus.pal[levels(enrich.df$annotation)]
stopifnot(!anyNA(clus.pal))



# PLOT VOLCANO STRATIFIED BY PROTEIN CODING #

## Color facet_row strip by domain with ggh4x
strip <- strip_themed(background_x = elem_list_rect(fill=c("white","white")),
                      background_y = elem_list_rect(fill = clus.pal, alpha=.5))

xmax1 = ceiling(max(abs(enrich.df$logFC)))

p1 <- ggplot(enrich.df, aes(x=logFC, y=-log10(adj.P.Val)))+
  geom_point(size=.1)+
  geom_point(data=top.df, size=.3, color="red3")+
  facet_grid2(rows=vars(annotation), scales="free_y",
             # factorize protein coding instead of using labeller
             cols=vars(factor(gene_type_ptn, levels=c("FALSE","TRUE"), labels=c("Not protein coding","Protein coding"))),
             strip=strip)+
  xlim(-xmax1,xmax1)+
  labs(title=paste(annotation, "top enriched markers"), subtitle="Y-axis limits unequal across panels")+
  theme_bw()+theme(panel.grid.minor=element_blank(), 
                   strip.text.y=element_text(angle=0))

ggsave(file=paste0(output_prefix,"_volcano.pdf"), width=7, height=nlevels(enrich.df$annotation))
print(rasterize(p1, layers="Point", dpi=300))
dev.off()

cat("\nReproducibility information:\n\n")
print(sessioninfo::session_info(info = c("platform", "packages", "external")))
