args <- commandArgs(trailingOnly=TRUE)
if (length(args)!=2L) {
    stop("Usage: Rscript 06_normalize-QC_pseudobulk.R <pseudobulk_file> <annotation>")
}
pseudobulk_file <- args[[1L]]
annotation <- args[[2L]]

suppressPackageStartupMessages({
	library(SingleCellExperiment)
	library(edgeR)
	library(scater)
	library(scuttle)
})
set.seed(123)

load(pseudobulk_file)
stopifnot(all(c("sample_id",annotation) %in% colnames(colData(se_pseudo))),
          is.logical(rowData(se_pseudo)$SVG),!anyNA(rowData(se_pseudo)$SVG))
dim(se_pseudo)


# FILTER PSEUDOBULK GENES BY DE INPUT BEFORE NORMALIZATION #
rdata = read.csv("/dcs04/lieber/marmaypag/spatialDLPFC_mdd_bpd_LIBD4100/spatialDLPFC_mdd_bpd/processed-data/93_globus/MBv_n119_features.csv.gz", row.names=1)
keep.genes = rownames(rdata)[rdata$DE_domain.sp | rdata$DE_domain.ct | rdata$grnboost2]
stopifnot(length(setdiff(keep.genes, rownames(se_pseudo)))==0)
## Add back in gene sets for QC
mt.genes = rownames(se_pseudo)[grep("MT-",rowData(se_pseudo)$gene_name)]
ribo.genes = rownames(se_pseudo)[grep("RPS|RPL",rowData(se_pseudo)$gene_name)]
keep.genes <- union(c(mt.genes, ribo.genes), keep.genes)
cat("\nNumber of genes to keep (union of DE input and GRNBOOST2):", length(keep.genes), "\n")
se_pseudo <- se_pseudo[keep.genes, ]

## Calculate QC metrics, then remove MT genes prior to normalizing
cat("\nNumber of mito genes:", length(mt.genes), "\n")

cat("\nNumber of ribo genes:",length(ribo.genes), "\n")

se_pseudo <- addPerCellQC(se_pseudo, subsets = list(mito = mt.genes, ribo=ribo.genes))

#remove MT- genes prior to calculating norm factors (this improves histogram of norm factors)
se_pseudo = se_pseudo[!rownames(se_pseudo) %in% mt.genes,]
tmp = calcNormFactors(se_pseudo)
x = cpm(tmp, log=T, prior.count=1)
cat("\nMin. normalized logcounts:", min(x), "\n")
dimnames(x) <- dimnames(se_pseudo)
logcounts(se_pseudo) <- x

#PCA before filtering reveals one component dominated by low detected genes samples
n1663.ids <- rownames(se_pseudo)[rowData(se_pseudo)$SVG]
length(n1663.ids)

se_pseudo <- runPCA(se_pseudo, subset_row=n1663.ids, exprs_values="logcounts", name="PCA_1663")
RNG.seed <- .Random.seed # Freeze post-PCA seed state, retained with the normalized object.

output_file <- sub("\\.Rdata$","_norm.Rdata",pseudobulk_file)
save(se_pseudo, RNG.seed, file=output_file)
cat("\nSaved to:", output_file,"\n")

cat("\nReproducibility information:\n\n")
print(sessioninfo::session_info(info = c("platform", "packages", "external")))
