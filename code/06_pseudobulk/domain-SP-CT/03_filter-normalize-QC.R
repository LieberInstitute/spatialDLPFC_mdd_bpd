args <- commandArgs(trailingOnly=TRUE)
if (length(args)!=1L) {
    stop("Usage: Rscript 03_filter-normalize-QC.R <normalized_file>")
}
normalized_file <- args[[1L]]

suppressPackageStartupMessages({
	library(SingleCellExperiment)
	library(edgeR)
	library(scater)
	library(scuttle)
})

load(normalized_file)
stopifnot(is.logical(rowData(se_pseudo)$SVG),!anyNA(rowData(se_pseudo)$SVG))
assign(".Random.seed",RNG.seed,envir=.GlobalEnv)


# FILTER PSEUDOBULK SAMPLES #

se_pseudo$domain_sp = droplevels(se_pseudo$domain_sp)
se_pseudo$domain_ct = droplevels(se_pseudo$domain_ct)
se_pseudo$annot = paste(se_pseudo$domain_ct, se_pseudo$domain_sp, sep="_")

se_pseudo = se_pseudo[,se_pseudo$annot != "Inb_WM"]
se_pseudo = se_pseudo[,se_pseudo$detected >= 5000]
# extra exploring found that stricter min is necessary for Inb
remove.spots <- (se_pseudo$detected < 7500 & se_pseudo$domain_ct=="Inb")
se_pseudo = se_pseudo[,!remove.spots]

# RE-NORMALIZE #
tmp = calcNormFactors(se_pseudo)
x = cpm(tmp, log=T, prior.count=1)
cat("\nMin. normalized logcounts:", min(x), "\n")
dimnames(x) <- dimnames(se_pseudo)
logcounts(se_pseudo) <- x

# NEW PCA #
n1663.ids <- rownames(se_pseudo)[rowData(se_pseudo)$SVG]
length(n1663.ids)

## It works better to subset each and calculate independently
se_ast = se_pseudo[,se_pseudo$domain_ct=="Ast"]
se_inb = se_pseudo[,se_pseudo$domain_ct=="Inb"]
se_inb$domain_sp <- droplevels(se_inb$domain_sp)


se_ast <- runPCA(se_ast, subset_row=n1663.ids, exprs_values="logcounts", name="PCA_1663")
#### Reset seed for consistency
assign(".Random.seed",RNG.seed,envir=.GlobalEnv)
se_inb <- runPCA(se_inb, subset_row=n1663.ids, exprs_values="logcounts", name="PCA_1663")

output_file <- sub("_norm.Rdata$","_norm-filt.Rdata",normalized_file)
save(se_pseudo, se_ast, se_inb, file=output_file)
cat("\nSaved to:", output_file,"\n")


cat("\nReproducibility information:\n\n")
print(sessioninfo::session_info(info = c("platform", "packages", "external")))
