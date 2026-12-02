args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 3L) {
    stop("Usage: Rscript 06_domain-sp_spot-plots.R <assay_h5> <cluster_coldata> <color_palettes>")
}
h5_prefix <- sub("assays\\.h5$", "", basename(args[[1L]]))
suppressPackageStartupMessages({
    library(SpatialExperiment)
    library(HDF5Array)
    library(dplyr)
    library(ggplot2)
    library(escheR)
    library(gridExtra)
    library(ggrastr)
})
set.seed(123)


# LOAD CLUSTER ANNOTATIONS AND SAVE DOMAIN-SP #

cpList <- readRDS(args[[3L]])
clus.df <- read.csv(args[[2L]], row.names=1, check.names=FALSE)
cluster_columns <- c("precast_k9_n1663_f", "smoothed_k9_n1663_f")
if (!all(cluster_columns %in% colnames(clus.df))) {
    warning("Skipping PRECAST example plot: original and smoothed K=9, n1663 annotations are required.")
    quit(save="no", status=0)
}
clus.df$domain_sp = ifelse(clus.df[["smoothed_k9_n1663_f"]] %in% c("GABA", "low UMI", "Mng"), 
    paste0("dropped.", gsub(" ", "",clus.df[["smoothed_k9_n1663_f"]])), 
    clus.df[["smoothed_k9_n1663_f"]])
print(table(clus.df[["domain_sp"]], useNA="ifany"))
write.csv(clus.df, "colData_clusters.csv", row.names=TRUE)
cat("Saved updated colData to: colData_clusters.csv\n")

# LOAD EXAMPLE SAMPLE AND ADD ANNOTATIONS #

spe <- loadHDF5SummarizedExperiment(dir=".", prefix=h5_prefix)
example_sample <- "V13B23-308_D1"
spe_sub <- spe[,spe$sample_id == example_sample]
spot_index <- match(spe_sub$key, clus.df$key)
if (anyNA(spot_index) || anyNA(clus.df[spot_index, cluster_columns, drop=FALSE])) {
    stop("Every example-sample spot requires original and smoothed PRECAST annotations.")
}

## Replace chr with factor (plotting legend order)
annotation_levels <- c("L1","L2","L3.4","L5","L6","WM","Mng","GABA","low UMI")
spe_sub$precast <- factor(clus.df[[cluster_columns[[1L]]]][spot_index], levels=annotation_levels)
spe_sub$smoothed <- factor(clus.df[[cluster_columns[[2L]]]][spot_index], levels=annotation_levels)

## Merge spatialDLPFC L3/L4 and WM subdivisions into the PRECAST labels.
palette_keys <- c("L1","L2","L3","L5","L6","WM.1","Mng","GABA")
fill_palette <- setNames(cpList$dlpfc.bright[palette_keys],
                         c("L1","L2","L3.4","L5","L6","WM","Mng","GABA"))
fill_palette <- c(fill_palette, "low UMI"="grey")



# COMPARE ORIGINAL, SMOOTHED, AND DOMAIN-SP LABELS #

## Fileless device prevents plot construction from creating Rplots.pdf.
pdf(NULL)
p1 <- make_escheR(spe_sub) %>% add_fill(var="precast", point_size=.8)
p1 <- p1 + scale_fill_manual(values=fill_palette, guide="none") +
    labs(title="PRECAST k=9 n1663\n(original)") +
    theme(plot.title=element_text(size=9, hjust=.5))

p2 <- make_escheR(spe_sub) %>% add_fill(var="smoothed", point_size=.8)
p2 <- p2 + scale_fill_manual(values=fill_palette, guide="none") +
    labs(title="PRECAST k=9 n1663\n(smoothed)") +
    theme(plot.title=element_text(size=9, hjust=.5))

spe_domain <- spe_sub[,!spe_sub$smoothed %in% c("Mng","GABA","low UMI")]
if (ncol(spe_domain) == 0L) stop("No Domain-SP spots remain in the example sample.")
p3 <- make_escheR(spe_domain) %>% add_fill(var="smoothed", point_size=.8)
p3 <- p3 + scale_fill_manual(values=fill_palette, guide="none") +
    labs(title="Domain-SP") + theme(plot.title=element_text(size=9, hjust=.5))

## Preserve the original page dimensions, point size, rasterization, and layout.
pdf(file="precast_k9_n1663_original-smoothed-domain-sp_spot-plot.pdf", width=6, height=2.5)
grid.arrange(rasterize(p1, dpi=300), rasterize(p2, dpi=300), rasterize(p3, dpi=300), ncol=3)
dev.off()
dev.off()
