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


# IDENTIFY TOP MARKERS #

## Process and save wide formatting that is compatible with spatialDLPFC for downstream.
getTopGenes <- function(enrich_stats, top_n=100, return_matrix=FALSE) {
  rank.mtx = apply(enrich_stats, 2, function(x) rank(-x, ties.method="first")) # new tie behavior to be consistent with dplyr filters
  top.ranks = rank.mtx<=top_n
  #warn if top genes include down-regulated genes
  if(sum(enrich_stats[top.ranks]<0)>0) warning(paste("top_n =", top_n, "produces a gene set where some top genes have negative test statistics."))
  #return rownames or matrix if requested (matrix allows to easily map top genes to cluster)
  if(return_matrix) {
    return(top.ranks)
  } else {
    top.genes = rownames(top.ranks)[rowSums(top.ranks)>0]
    return(unique(top.genes))
  }
}

t1 = as.matrix(t.df)
top.t.mtx = getTopGenes(t1, top_n=75, return_matrix=T)
top.t.genes = getTopGenes(t1, top_n=75)

lf1 = as.matrix(lf.df)
top.lf.mtx = getTopGenes(lf1, top_n=75, return_matrix=T)
top.lf.genes = getTopGenes(lf1, top_n=75)

top.mtx = top.t.mtx | top.lf.mtx
top.genes = union(top.t.genes, top.lf.genes)
cat("\nNumber of top marker genes:", length(top.genes), "\n")
top.mtx = top.mtx[top.genes,,drop=FALSE]
print(colSums(top.mtx))


## Process full df with dplyr for plotting.
#### Make sure that enrich.df row order matches gene_id/row order of t-stat and logFC matrices for identical treatment of ties.
enrich.df = mutate(enrich.df, ordered.ids = factor(gene_id, levels=rownames(t1))) %>% arrange(ordered.ids)

top.df = dplyr::union(group_by(enrich.df, annotation) %>% slice_max(n=75, t, with_ties = FALSE),
    group_by(enrich.df, annotation) %>% slice_max(n=75, logFC, with_ties = FALSE))

## Check that all top markers are significantly enriched at global adj. p<.05
if(sum(top.df$adj.P.Val>=.05)>0) {
    warning("Some genes identified as marker with top t-statistic or logFC are not statistically significant. Removing from top markers.")
    remove.genes = top.df[top.df$adj.P.Val>=.05,]
    top.df = top.df[top.df$adj.P.Val<.05,]
    #### Check that gene to be removed isn't also top and sig for another label
    if(nrow(filter(top.df, gene_id %in% remove.genes$gene_id, adj.P.Val<.05))>0) {
        for(i in seq_len(nrow(remove.genes))) top.mtx[remove.genes$gene_id[[i]], as.character(remove.genes$annotation[[i]])] = FALSE
        top.mtx = top.mtx[rowSums(top.mtx)>0,,drop=FALSE]
        top.genes = rownames(top.mtx)
    } else {
        top.genes = setdiff(top.genes, remove.genes$gene_id)
        top.mtx = top.mtx[top.genes,,drop=FALSE]
    }
    cat("\nRevised number of top marker genes:", length(top.genes), "\n")
    print(colSums(top.mtx))
}

save(top.genes, top.mtx, top.df, file=paste0("marker-enrichment_",output_prefix,"_top-marker-genes.Rdata"))

cat("\nReproducibility information:\n\n")
print(sessioninfo::session_info(info = c("platform", "packages", "external")))
