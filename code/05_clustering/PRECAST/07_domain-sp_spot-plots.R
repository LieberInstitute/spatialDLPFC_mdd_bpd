args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 3L) {
    stop("Usage: Rscript 07_domain-sp_spot-plots.R <assay_h5> <cluster_coldata> <color_palettes>")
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
clus.df$domain_sp <- ifelse(clus.df[["smoothed_k9_n1663_f"]] %in% c("GABA", "low UMI", "Mng"),
    paste0("dropped.", gsub(" ", "", clus.df[["smoothed_k9_n1663_f"]])),
    clus.df[["smoothed_k9_n1663_f"]])


# COMPARE GENERATED AND PUBLISHED DOMAIN-SP LABELS BEFORE SAVING #

stopifnot(all(c("key", "sample_id") %in% colnames(clus.df)),
          !anyNA(clus.df$key), !anyDuplicated(clus.df$key))
tmp_dir <- tempfile("geodom", tmpdir=tempdir())
dir.create(tmp_dir, showWarnings=FALSE)
obs_path <- file.path(tmp_dir, "GSE333974_MBv_n119_observations.csv.gz")
geo_url <- paste0("https://ftp.ncbi.nlm.nih.gov/geo/series/GSE333nnn/GSE333974/suppl/",
                  "GSE333974_MBv_n119_observations.csv.gz")
if (download.file(geo_url, obs_path, mode="wb") != 0L) {
    stop("GEO download failed: ", geo_url)
}
pub.domain <- read.csv(obs_path, row.names=1, check.names=FALSE)
stopifnot(all(c("key", "sample_id", "domain_sp") %in% colnames(pub.domain)))

## Match the QC comparison's sample subsetting and spot-key alignment.
pub.domain <- pub.domain[pub.domain$sample_id %in% unique(clus.df$sample_id), , drop=FALSE]
if (anyNA(pub.domain$key) || anyDuplicated(pub.domain$key)) {
    stop("Published Domain-SP metadata contains missing or duplicate spot keys.")
}
published_index <- match(clus.df$key, pub.domain$key)
if (anyNA(published_index)) {
    stop(sum(is.na(published_index)),
         " generated spots are absent from the published Domain-SP metadata; colData_clusters.csv was not updated.")
}
pub.domain <- pub.domain[published_index, , drop=FALSE]
if (!identical(as.character(clus.df$sample_id), as.character(pub.domain$sample_id))) {
    stop("Generated and published sample IDs differ after spot-key alignment; colData_clusters.csv was not updated.")
}

generated_labels <- as.character(clus.df$domain_sp)
published_labels <- as.character(pub.domain$domain_sp)
#### Translate legacy published names to current annotation names.
published_labels[published_labels %in% "dropped.Vasc"] <- "dropped.Mng"
published_labels[published_labels %in% "L3/4"] <- "L3.4"
same <- (is.na(generated_labels) & is.na(published_labels)) |
    (!is.na(generated_labels) & !is.na(published_labels) & generated_labels == published_labels)
different <- !same
print(table(generated_domain_sp=generated_labels, published_domain_sp=published_labels,
            useNA="ifany"))
message(sum(different), " spots differ between generated and published Domain-SP labels.")
if (any(different)) {
    stop("Domain-SP labels do not match the published dataset for ", sum(different),
         " spots across ", length(unique(clus.df$sample_id[different])),
         " samples. Example spot keys: ",
         paste(head(clus.df$key[different], 5L), collapse=", "),
         ". colData_clusters.csv was not updated.")
}
message("All ", nrow(clus.df), " Domain-SP labels match the published dataset (including missing values).")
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

cat("\nReproducibility information:\n\n")
print(sessioninfo::session_info(info = c("platform", "packages", "external")))