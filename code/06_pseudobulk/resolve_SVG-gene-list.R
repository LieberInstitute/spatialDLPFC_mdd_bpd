args <- commandArgs(trailingOnly=TRUE)
if (length(args)!=1L) {
    stop("Usage: Rscript resolve_SVG-gene-list.R <rowdata_csv>")
}


# RECOVER SVG MEMBERSHIP WHEN STAGE02 IMPORTED PUBLISHED ANNOTATIONS #

rdata <- read.csv(args[[1L]],row.names=1,check.names=FALSE)
stopifnot(all(c("SVG","gene_name") %in% colnames(rdata)),
          is.logical(rdata$SVG),!anyNA(rdata$SVG),any(rdata$SVG))
geneList <- list(qual_genes=setNames(as.character(rdata$gene_name[rdata$SVG]),rownames(rdata)[rdata$SVG]))
saveRDS(geneList,file="nnSVG-eval_geneList.rds")
cat("\nSVG gene IDs recovered from the Stage02 rowData CSV:",length(geneList$qual_genes),"\n")
