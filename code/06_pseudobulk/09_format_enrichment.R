args <- commandArgs(trailingOnly=TRUE)
if (length(args)!=3L) {
    stop("Usage: Rscript 09_format_enrichment.R <fit_list> <filtered_pseudobulk> <annotation>")
}
annotation <- args[[3L]]

suppressPackageStartupMessages({
    library(SingleCellExperiment)
    library(limma)
    library(dplyr)
})


# LOAD THE MATCHING PSEUDOBULK AND GENE ANNOTATIONS #

load(args[[2L]])
rdata <- as.data.frame(rowData(se_pseudo))
rdata$gene_id <- rownames(se_pseudo)
stopifnot(all(c("gene_name","gene_type") %in% colnames(rdata)),
          annotation %in% colnames(colData(se_pseudo)))
if (anyNA(rdata$gene_type)) {
    warning(sum(is.na(rdata$gene_type))," genes lack gene_type annotation; protein-coding status will be NA.")
}
annotation_levels <- levels(droplevels(factor(colData(se_pseudo)[[annotation]])))


# eBAYES MODERATED T-TEST FOR EACH ENRICHMENT MODEL #

resList <- readRDS(args[[1L]])
stopifnot(length(resList)>0L,setequal(names(resList),annotation_levels))
resList <- resList[annotation_levels]
enrichList <- lapply(names(resList),function(x) {
    tmp <- eBayes(resList[[x]])
    tmp <- topTable(tmp,coef="res",number=Inf,sort.by="none")
    stopifnot(identical(rownames(tmp),rownames(se_pseudo)))
    tmp$gene_id <- rownames(tmp)
    tmp$gene_name <- rdata$gene_name[match(tmp$gene_id,rdata$gene_id)]
    tmp$annotation <- factor(x,levels=annotation_levels)
    tmp
})
names(enrichList) <- names(resList)


# WIDE T-STATISTIC AND LOG-FOLD-CHANGE TABLES TO MATCH WITH SPATIALDLPFC #

t.df <- do.call(cbind,lapply(enrichList,function(x) x[,"t",drop=FALSE]))
colnames(t.df) <- names(enrichList)
lf.df <- do.call(cbind,lapply(enrichList,function(x) x[,"logFC",drop=FALSE]))
colnames(lf.df) <- names(enrichList)


# LONG RESULTS WITH GLOBAL BH CORRECTION WITHIN THIS ENRICHMENT SET #

enrich.df <- bind_rows(enrichList)
rownames(enrich.df) <- NULL
enrich.df$adj.P.Val <- p.adjust(enrich.df$P.Value,method="BH")
enrich.df$annotation_column <- annotation
enrich.df <- left_join(enrich.df,rdata[,c("gene_id","gene_type")],by="gene_id") %>%
    mutate(gene_type_ptn=gene_type=="protein_coding")


# SAVE RESULTS #

output_prefix <- paste(strsplit(basename(args[[1L]]),"_",fixed=TRUE)[[1L]][3L], gsub("[_.]","-",annotation),sep="_")
write.csv(t.df,paste0("marker-enrichment_",output_prefix,"_t-stat.csv"),row.names=TRUE)
write.csv(lf.df,paste0("marker-enrichment_",output_prefix,"_logFC.csv"),row.names=TRUE)
write.csv(enrich.df,paste0("marker-enrichment_",output_prefix,"_all-results.csv"),row.names=FALSE)

cat("\nReproducibility information:\n\n")
print(sessioninfo::session_info(info = c("platform", "packages", "external")))
