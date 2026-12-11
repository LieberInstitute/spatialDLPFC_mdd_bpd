args <- commandArgs(trailingOnly=TRUE)
if (length(args) != 3L) {
    stop("Usage: Rscript plot_PRECAST_annotation.R <assay_h5> <color_palettes> <annotation_plot_data>")
}
h5_prefix <- sub("assays\\.h5$", "", basename(args[[1L]]))

suppressPackageStartupMessages({
    library(SpatialExperiment)
    library(HDF5Array)
    library(dplyr)
    library(ggplot2)
    library(scater)
    library(ggspavis)
})
set.seed(123)


# LOAD NORMALIZED SPE AND CACHED ANNOTATION PLOT DATA #

spe <- loadHDF5SummarizedExperiment(dir=".", prefix=h5_prefix)
cpList <- readRDS(args[[2L]])
load(args[[3L]])

spot_index <- match(spe$key, spot_annotations$key)
stopifnot(!anyNA(spot_index))
colData(spe)[[cluster_column]] <- factor(spot_annotations$cluster[spot_index],
                                       levels=names(prc_sorted))

annot_colors <- lapply(colnames(row_annot), function(x) {
    c("FALSE"="white", "TRUE"=cpList$dlpfc.bright[[x]])
})
names(annot_colors) <- colnames(row_annot)


# VISUAL AID OF MARKER SCORE-BASED ANNOTATION  #

## Barplot
score_df <- data.frame(PRECAST_clus=as.character(colData(spe_summ)[[cluster_column]]),
                       scores, check.names=FALSE)
score_df$annotation = prc_annot[as.character(score_df$PRECAST_clus)]

marker_order <- c("Mng","L1","L2","L3","L4","GABA","L5","L6","WM.1","WM.2")
if (!all(marker_order %in% names(cpList$dlpfc.bright))) stop("Missing dlpfc.bright marker colors.")
plot_df <- tidyr::pivot_longer(score_df, all_of(marker_order), names_to="marker_group",values_to="scaled_avg")
plot_df$marker_group <- factor(plot_df$marker_group, levels=marker_order)
plot_df$annot_cluster <- factor(plot_df$PRECAST_clus, levels=names(prc_sorted), labels=prc_sorted)

p1 <- ggplot(plot_df, aes(x=marker_group, y=scaled_avg, fill=marker_group)) +
    geom_col(na.rm=TRUE)+geom_label(aes(label=annot_cluster, y=2, x=1), fill="white", hjust=0)+
    facet_wrap(vars(PRECAST_clus)) + scale_fill_manual(values=cpList$dlpfc.bright, guide="none") +
    geom_hline(yintercept=0,linetype=2) + theme_bw() +
    labs(x="spatialDLPFC-derived marker set",y="Mean scaled marker expression across the whole cluster") +
    theme(axis.text.x=element_text(angle=90,hjust=1))

## Heatmap
#### Open the file before heatmap construction to avoid an implicit Rplots.pdf.
pdf(file=paste0(cluster_column,"_spatialDLPFC-markers_initial-annotation.pdf"), width=8, height=10)
## Keep distinct PRECAST clusters separate even when descriptive names coincide.
heatmap_labels <- paste0(prc_sorted, " (", names(prc_sorted), ")")

spe_summ$heatmap_cluster <- factor(as.character(colData(spe_summ)[[cluster_column]]),
    levels=names(prc_sorted),labels=heatmap_labels)
phm <- plotGroupedHeatmap(spe_summ,features=marker_ids,group="heatmap_cluster",
    exprs_values="logcounts",color=colorRampPalette(c("white","grey90","grey70","black"))(100),
    scale=TRUE,center=TRUE,show_rownames=FALSE,cluster_col=FALSE,angle_col=90,silent=TRUE,
    annotation_row=row_annot[,rev(c("Mng","L1","L2","L3","L4","GABA","L5","L6","WM.1","WM.2"))],
    annotation_colors=annot_colors)

print(p1)                 # Page 1: barplot
grid::grid.newpage()
grid::grid.draw(phm[[4]]) # Page 2: heatmap



# EXAMPLE SPOT PLOTS #

## Keep raw IDs as the color key so repeated biological labels stay distinct.
## These labels were already matched to spe$key above; do not assign the full CSV.
spe$PRECAST_plot_cluster <- factor(as.character(colData(spe)[[cluster_column]]),
                                  levels=names(prc_sorted))

samui.samples = c("308-D1", "329-A1", "342-B1", "332-B1", #NTC M
                     "342-A1", "332-A1", "327-C1", "329-B1",#NTC F
                     "382-C1", "309-D1","352-A1", "329-C1",  #MDD M
                     "382-D1", "352-B1", "309-C1", "380-B1", #MDD F
                     "382-A1", "352-C1", "342-D1", "327-B1", #BPD M
                     "382-B1", "308-A1", "309-A1", "327-A1") #BPD F

samui.samples = paste0("V13B23-", gsub("-","_", samui.samples))

spe_sub = spe[,spe$sample_id %in% samui.samples]

if (ncol(spe_sub) == 0L) {
    warning("No predefined example samples are present; adding an explanatory third page.")
    grid::grid.newpage()
    grid::grid.text("No predefined example samples are present in this dataset.")
} else {

spe_sub$dx_sex = factor(paste(spe_sub$dx, spe_sub$sex), levels=c("NTC M","NTC F","MDD M","MDD F","BD M","BD F"))
spe_sub$facet_col = factor(spe_sub$sample_id, levels=samui.samples, labels=paste0("C",rep(c(1:4), 6)))

mod_spatialCoords1 = spatialCoords(spe_sub)
for (i in unique(spe_sub$sample_id)) {
  tmp = mod_spatialCoords1[colData(spe_sub)$sample_id==i,]
  mod_spatialCoords1[colData(spe_sub)$sample_id==i,1] = tmp[,1]-min(tmp[,1])
  mod_spatialCoords1[colData(spe_sub)$sample_id==i,2] = tmp[,2]-min(tmp[,2])
}

p2 <- plotSpots(spe_sub, x_coord=mod_spatialCoords1[,1], y_coord=mod_spatialCoords1[,2],
	sample_id="sample_id", annotate="PRECAST_plot_cluster", point_size=.1)+
	scale_color_manual(paste0("PRECAST\n", sub("^precast_", "", cluster_column)), values=cluster_colors,
        breaks=names(prc_sorted), labels=paste0(prc_sorted," (",names(prc_sorted),")"), drop=FALSE)+
	facet_grid(rows=vars(dx_sex), cols=vars(facet_col), switch="y")+
	geom_text(aes(x=0, y= -60,
		label= ifelse(.data[["array_row"]]==5 & .data[["array_col"]]==13,
		.data[["sample_id"]], "")), hjust=0, vjust=0,
		color="black", size=2)+
	theme(text=element_text(size=10), strip.background = element_rect(fill=NA, color=NA), panel.border=element_rect(fill=NA, color=NA),
		strip.text.x = element_blank(),
		strip.text.y.left = element_text(angle=0),
		legend.title=element_text(margin=margin(0,0,4,0,"pt")),
		legend.box.spacing = unit(2,"pt"),
		legend.margin=margin(0,0,0,0,"pt"),
		legend.box.margin = margin(0,2,0,2,"pt"))

print(p2)
}
dev.off()
cat("Saved heatmap, marker-score barplot, and example spots in one three-page PDF for ",cluster_column,"\n")

cat("\nReproducibility information:\n\n")
print(sessioninfo::session_info(info = c("platform", "packages", "external")))
