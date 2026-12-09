args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 3L) {
    stop("Usage: Rscript 05_compile_SVGs.R <run_specifics_csv> <nnsvg_results_dir> <rowdata_csv>")
}
run_specifics_file <- args[[1L]]
results_dir <- args[[2L]]

suppressPackageStartupMessages({
    library(dplyr)
    library(ggplot2)
    library(gridExtra)
})
set.seed(123)


# LOAD COMPLETED RUN REPORT #

# This is the immutable assembly-process output, not the live monitoring CSV.
metrics <- read.csv(run_specifics_file)
stopifnot(all(c("sample_id", "n_cols", "exit_status") %in% colnames(metrics)),
          nrow(metrics) > 0L, !anyNA(metrics$sample_id), !anyDuplicated(metrics$sample_id))
if (anyNA(metrics$exit_status) || any(metrics$exit_status != 0) ||
    any(!is.finite(metrics$n_cols)) || any(metrics$n_cols <= 0) ||
    any(metrics$n_cols != floor(metrics$n_cols))) {
    stop("Every sample must have successful nnSVG metrics with a positive integer n_cols.")
}


# LOAD nnSVG RESULTS FOR ALL SAMPLES #

sample_ids <- as.character(metrics$sample_id)
fileList <- list.files(results_dir, pattern="_nnSVG-results[.]csv$", full.names=TRUE)
result_samples <- sub("_nnSVG-results[.]csv$", "", basename(fileList))
fileList <- fileList[match(sample_ids, result_samples)]

resList <- lapply(fileList, function(x) {
    sample_id <- sub("_nnSVG-results[.]csv$", "", basename(x))
    df <- read.csv(x, row.names=1)

    df$gene_id <- rownames(df)
    #### Extract the total number of spots from the run specifics CSV
    df$n_spots_total <- metrics$n_cols[match(sample_id, metrics$sample_id)]
    df$prop_spots_nonzero <- df$n_spots_nonzero / df$n_spots_total

    df$sample_id <- sample_id
    rownames(df) <- NULL
    df
})
results.df <- bind_rows(resList)

## Use this full set as all genes
include.genes <- unique(results.df$gene_name)
cat("Compiled nnSVG results for", length(sample_ids), "samples and",
    length(include.genes), "gene names.\n")



# FILTER SVG CANDIDATES #

## Filter to genes in >10% of spots, then recalculate FDR within each sample.
p0 <- ggplot(results.df, aes(x=prop_spots_nonzero))+
    geom_histogram(bins=50)+geom_vline(xintercept=.1, color="red", lty=2)+
    labs(title="nnSVG min. expr.: >10% of spots")+
    theme_minimal()+theme(text=element_text(size=10), plot.title.position="plot")
results.df <- filter(results.df, prop_spots_nonzero>.1) %>% group_by(sample_id) %>%
    mutate(padj=p.adjust(pval, method="fdr")) %>% ungroup()

geneList <- list()
geneList$less10perc_all <- setdiff(include.genes, unique(results.df$gene_name))

## Genes significant in at least 10 samples.
tmp <- group_by(results.df, gene_name) %>%
    summarise(n_sig=sum(padj<.05), .groups="drop")
p1 <- ggplot(tmp, aes(x=n_sig))+geom_histogram(bins=50)+
    geom_vline(xintercept=10, color="red", lty=2)+
    labs(title="SVGs sig. in at least 10 samples")+
    theme_minimal()+theme(text=element_text(size=10), plot.title.position="plot")
geneList$nsig_less10 <- filter(tmp, n_sig<10) %>% pull(gene_name)
include.genes <- setdiff(include.genes, unlist(geneList))

## Genes significant in at least 33% of the samples where they were tested.
tmp <- filter(results.df, gene_name %in% include.genes) %>%
    group_by(gene_name) %>% summarise(n_run=n(), n_sig=sum(padj<.05), .groups="drop")
p2 <- ggplot(tmp, aes(x=n_sig/n_run))+geom_histogram(bins=50)+
    geom_vline(xintercept=.33, color="red", lty=2)+
    labs(title="SVGs sig. in >=33% of models")+
    theme_minimal()+theme(text=element_text(size=10), plot.title.position="plot")
geneList$prop.sig_less33perc <- filter(tmp, n_sig/n_run<.33) %>% pull(gene_name)
include.genes <- setdiff(include.genes, unlist(geneList))

## Genes ranked in the top 500 in at least one significant sample.
tmp <- filter(results.df, gene_name %in% include.genes, padj<.05) %>%
    group_by(gene_name) %>% summarise(min_rank=min(rank), .groups="drop")
p3 <- ggplot(tmp, aes(x=min_rank))+
    geom_histogram(aes(fill=min_rank<=500), bins=50)+
    scale_fill_manual(values=c("TRUE"="red", "FALSE"="grey35"), guide="none")+
    geom_vline(xintercept=500, color="red", lty=2)+
    labs(title="SVGs sig. & ranked in top 500")+
    theme_minimal()+theme(text=element_text(size=10), plot.title.position="plot")
geneList$best.rank_more500 <- filter(tmp, min_rank>500) %>% pull(gene_name)
include.genes <- setdiff(include.genes, unlist(geneList))
geneList$qual_genes <- include.genes
## Add a text label to the plot with the number of SVGs that passed all filters.
p3 <- p3 + geom_text(
    data=data.frame(label=paste(length(geneList$qual_genes), "SVGs")),
    aes(x=Inf, y=Inf, label=label), inherit.aes=FALSE,
    hjust=1.1, vjust=1.3, size=3
)
cat("Selected", length(include.genes), "SVG gene names.\n")

## Keep this warning for the test profile.
if (length(sample_ids) < 10L) {
    warning("Fewer than 10 samples were tested; the original 10-sample significance threshold selects no SVGs.", call.=FALSE)
}


# SAVE GENE LIST, COMPILED RESULTS, AND FILTERING PLOTS #

## Add gene_id to the geneList for downstream use.
gene_map <- distinct(results.df, gene_id, gene_name)
geneList <- lapply(geneList, function(symbols) {
    selected <- gene_map[gene_map$gene_name %in% symbols,,drop=FALSE]
    setNames(as.character(selected$gene_name), selected$gene_id)
})
saveRDS(geneList, "nnSVG-eval_geneList.rds")

## Annotate the comprehensive gene table without removing or reordering genes.
rdata <- read.csv(args[[3L]], row.names=1, check.names=FALSE)
normalize_id <- function(x) sub("\\.[0-9]+$","",as.character(x))
rdata$SVG <- normalize_id(rownames(rdata)) %in% normalize_id(names(geneList$qual_genes))
write.csv(rdata, basename(args[[3L]]), row.names=TRUE)

## Build the plot on a fileless device to avoid an empty Rplots.pdf.
pdf(NULL)
svg_plots <- arrangeGrob(p0, p1, p2, p3, ncol=2)
dev.off()
ggsave("nnSVG_plots.png", plot=svg_plots, height=6, width=6, bg="white")

cat("\nReproducibility information:\n\n")
print(sessioninfo::session_info(info = c("platform", "packages", "external")))