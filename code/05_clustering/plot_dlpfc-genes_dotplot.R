args <- commandArgs(trailingOnly=TRUE)
if (length(args) != 2L) {
    stop("Usage: Rscript plot_dlpfc-genes_dotplot.R <assay_h5> <color_palettes>")
}
h5_prefix <- sub("assays\\.h5$", "", basename(args[[1L]]))

suppressPackageStartupMessages({
    library(SpatialExperiment)
    library(HDF5Array)
    library(SingleCellExperiment)
    library(DelayedArray)
    library(scuttle)
    library(dplyr)
    library(ggplot2)
})
set.seed(123)
setAutoBlockSize(1e9)


spe <- loadHDF5SummarizedExperiment(dir=".", prefix=h5_prefix)
cpList <- readRDS(args[[2L]])

# CURATED, CANONICAL DLPFC MARKER GENES #

dlpfc.genes <- list("Vasc"=c("COL1A2","CLDN5"),
    "Micro"=c("GPR34","CX3CR1"), "Astro"=c("GJA1","AQP4"),
    "L2"=c("HPCAL1","PCDH8"), "L3"=c("COL5A2","NTNG1"),
    "L4"=c("TNNT2","RORB"), "Inhb"=c("SLC32A1","GAD1"),
    "L5"=c("PCP4","TRABD2A"), "L6"=c("SMIM32","NR4A2"),
    "Oligo"=c("MOBP","GJB1"))
col.pal <- c("Vasc"=unname(cpList$low.res.light["Micro.Vasc"]),"Micro"="#C28658",
    cpList$low.res.light[c("Astro","L2","L3","L4","Inhb","L5","L6","Oligo")])



# LOOP AGGREGATION AND PLOTTING DFRAME AROUND TWO DOMAIN ANNOTATIONS #

## Only the marker rows are needed; avoid reading the full expression matrix.
spe <- spe[rowData(spe)$gene_name %in% unlist(dlpfc.genes),]
if (!nrow(spe)) stop("No curated DLPFC marker genes are present in rowData(spe)$gene_name.")
sce <- SingleCellExperiment(assays=list(logcounts=logcounts(spe)),
    rowData=rowData(spe),colData=colData(spe))
plot_list <- list()

for (annotation in c("domain_sp","domain_ct")) {

    # AGGREGATE LOGCOUNTS BY DIAGNOSIS, SEX, AND DOMAIN #

    keep <- !is.na(colData(sce)[[annotation]])
    if (!any(keep)) next
    ids <- colData(sce)[keep,c("dx","sex",annotation),drop=FALSE]
    spe_summ <- aggregateAcrossCells(sce[,keep],ids=ids,
        statistics=c("mean","prop.detected"),use.assay.type="logcounts")
    ## Store small, self-contained SummarizedExperiments in this task's cache only.
    spe_summ <- SummarizedExperiment(assays=assays(spe_summ),
        rowData=rowData(sce),colData=colData(spe_summ))
    save(spe_summ,file=paste0(annotation,"_dx-sex_marker-summary.Rdata"))

    # FORMAT DFRAME FOR PLOTTING #
    group.df <- as.data.frame(colData(spe_summ))
    domain_levels <- levels(colData(sce)[[annotation]])
    group_levels <- as.character(outer(c("NTC F","NTC M","MDD F","MDD M","BD F","BD M"),
                                       domain_levels,paste))
    group.df$clusters <- factor(paste(group.df$dx,group.df$sex,group.df[[annotation]]),
                                levels=group_levels)
    avg <- assay(spe_summ,"logcounts.mean")
    scaled <- t(scale(t(avg)))
    scaled[!is.finite(scaled)] <- 0
    prop <- assay(spe_summ,"logcounts.prop.detected")
    gene_index <- rep(seq_len(nrow(spe_summ)),times=ncol(spe_summ))
    group_index <- rep(seq_len(ncol(spe_summ)),each=nrow(spe_summ))
    tmp <- data.frame(group.df[group_index,,drop=FALSE],
        gene_name=rowData(spe_summ)$gene_name[gene_index],
        mean_expr_scaled=as.vector(scaled),prop_spots=as.vector(prop))
    tmp$domain <- tmp[[annotation]]
    tmp$annotation <- if (annotation=="domain_sp") "domain-SP" else "domain-CT"

    plot_list[[annotation]] <- tmp
}

tmp <- bind_rows(plot_list) %>%
    mutate(annotation=factor(annotation,levels=c("domain-SP","domain-CT")),
        domain=factor(domain,levels=c("M.V","Ast","L1","L2","L2.3","L3.4","L4","Inb","L5","L6","WM","Olg")),
        gene_name_f=factor(gene_name,levels=rev(unlist(dlpfc.genes))),
        sex=factor(sex,levels=c("F","M")))
marker_groups <- rep(names(dlpfc.genes),lengths(dlpfc.genes))
tmp$fill_color <- factor(tmp$gene_name,levels=unlist(dlpfc.genes),labels=marker_groups)


# PLOT BOTH ANNOTATIONS, WITH LEGENDS ON THE SECOND PAGE #

pdf(file="domain-SP-CT_dlpfc-genes_dx-sex-dotplot.pdf",height=4,width=6.5)
p1 <- ggplot(tmp,aes(x=clusters,y=gene_name_f)) +
    geom_tile(aes(fill=fill_color),alpha=.5) +
    scale_fill_manual(values=col.pal,guide="none") +
    geom_point(aes(shape=sex,color=mean_expr_scaled,size=prop_spots)) +
    scale_shape_manual(values=c(20,18)) +
    scale_color_gradient(low="white",high="black") +
    scale_x_discrete(labels=function(x) gsub(" ","\n",x)) +
    facet_grid(cols=vars(annotation,domain),scales="free_x",space="free_x") +
    scale_size(range=c(.5,3),limits=c(0,1),breaks=c(0,.5,1)) +
    guides(size=guide_legend(override.aes=list(shape=20)),
           shape=guide_legend(override.aes=list(size=5))) +
    labs(color="Avg. expr.\n(scaled)",size="Prop. of\nspots") +
    theme_minimal() + theme(axis.title=element_blank(),panel.grid.major=element_blank(),
        axis.text.y=element_text(face="italic"),legend.key.size=grid::unit(6,"pt"),
        text=element_text(size=6))
print(p1 + theme(legend.position="none"))
print(p1)
dev.off()

cat("\nReproducibility information:\n\n")
print(sessioninfo::session_info(info = c("platform", "packages", "external")))
