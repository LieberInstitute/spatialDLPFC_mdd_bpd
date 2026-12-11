args <- commandArgs(trailingOnly=TRUE)
if (length(args) != 2L) {
    stop("Usage: Rscript plot_samui_spot-plots.R <assay_h5> <color_palettes>")
}
h5_prefix <- sub("assays\\.h5$", "", basename(args[[1L]]))

suppressPackageStartupMessages({
    library(SpatialExperiment)
    library(HDF5Array)
    library(dplyr)
    library(ggplot2)
    library(ggspavis)
})
set.seed(123)

spe <- loadHDF5SummarizedExperiment(dir=".", prefix=h5_prefix)
cpList <- readRDS(args[[2L]])


# ORIGINAL LABELS FOR THE 24 SAMUI EXAMPLE SAMPLES #

samui.samples = c("308-D1", "329-A1", "342-B1", "332-B1", #NTC M
                 "342-A1", "332-A1", "327-C1", "329-B1", #NTC F
                 "382-C1", "309-D1", "352-A1", "329-C1", #MDD M
                 "382-D1", "352-B1", "309-C1", "380-B1", #MDD F
                 "382-A1", "352-C1", "342-D1", "327-B1", #BD M
                 "382-B1", "308-A1", "309-A1", "327-A1") #BD F
samui.samples = paste0("V13B23-", gsub("-","_",samui.samples))
spe_sub = spe[,spe$sample_id %in% samui.samples]
if (ncol(spe_sub) == 0L) {
    warning("Skipping Samui spot plots: no predefined example samples are present.")
} else {
    spe_sub$dx_sex = factor(paste(spe_sub$dx,spe_sub$sex),
        levels=c("NTC M","NTC F","MDD M","MDD F","BD M","BD F"))
    spe_sub$facet_col = factor(spe_sub$sample_id, levels=samui.samples,
        labels=paste0("C",rep(1:4,6)))
    mod_spatialCoords1 = spatialCoords(spe_sub)
    for (i in unique(spe_sub$sample_id)) {
        tmp = mod_spatialCoords1[spe_sub$sample_id==i,,drop=FALSE]
        mod_spatialCoords1[spe_sub$sample_id==i,1] = tmp[,1]-min(tmp[,1])
        mod_spatialCoords1[spe_sub$sample_id==i,2] = tmp[,2]-min(tmp[,2])
    }
    for (annotation in c("domain_sp","domain_ct")) {
        plot_spe <- spe_sub[,!is.na(colData(spe_sub)[[annotation]])]
        plot_coords <- mod_spatialCoords1[!is.na(colData(spe_sub)[[annotation]]),,drop=FALSE]
        if (ncol(plot_spe) == 0L) next
        palette <- if (annotation=="domain_sp") cpList$smoothed.bright else cpList$transfer.bright
        label <- if (annotation=="domain_sp") "domain-SP" else "domain-CT"
        pdf(file=paste0(label,"_samui_spot-plots.pdf"), width=8, height=10)
        p <- plotSpots(plot_spe, x_coord=plot_coords[,1], y_coord=plot_coords[,2],
            sample_id="sample_id", annotate=annotation, point_size=.1) +
            scale_color_manual(label, values=palette, drop=FALSE) +
            facet_grid(rows=vars(dx_sex), cols=vars(facet_col), switch="y") +
            geom_text(aes(x=0, y=-60,
                label=ifelse(.data[["array_row"]]==5 & .data[["array_col"]]==13,
                             .data[["sample_id"]],"")),
                hjust=0, vjust=0, color="black", size=2) +
            theme(text=element_text(size=10),
                strip.background=element_rect(fill=NA,color=NA),
                panel.border=element_rect(fill=NA,color=NA), strip.text.x=element_blank(),
                strip.text.y.left=element_text(angle=0),
                legend.title=element_text(margin=margin(0,0,4,0,"pt")),
                legend.box.spacing=grid::unit(2,"pt"), legend.margin=margin(0,0,0,0,"pt"),
                legend.box.margin=margin(0,2,0,2,"pt"))
        print(p)
        dev.off()
    }
}

cat("\nReproducibility information:\n\n")
print(sessioninfo::session_info(info = c("platform", "packages", "external")))
