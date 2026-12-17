args <- commandArgs(trailingOnly=TRUE)
if (length(args)!=5L) {
    stop("Usage: Rscript plot_DE-results_model-correlations.R <comparison_json> <reference_F> <query_F> <reference_t> <query_t>")
}
options(device=function(...) grDevices::pdf(file=NULL,...))
suppressPackageStartupMessages({
    library(dplyr)
    library(ggplot2)
    library(gridExtra)
    library(ggrastr)
    library(jsonlite)
})
run <- fromJSON(args[[1L]],simplifyVector=FALSE)
comparisons = c("F_NTC.MDD","F_NTC.BD","F_MDD.BD","M_NTC.MDD","M_NTC.BD","M_MDD.BD")
reference_label <- run$reference$label
query_label <- run$query$label
matched_domains <- run$reference$annotation==run$query$annotation
output_prefix <- paste(run$id,run$model_type,sep="_")


# ALIGN THE GENES TESTED IN BOTH RESULTS #

reference.f <- read.csv(args[[2L]],check.names=FALSE)
query.f <- read.csv(args[[3L]],check.names=FALSE)
reference.t <- read.csv(args[[4L]],check.names=FALSE)
query.t <- read.csv(args[[5L]],check.names=FALSE)
stopifnot(all(c("gene_id","gene_name","F","adj.P.Val") %in% colnames(reference.f)),
          all(c("gene_id","gene_name","F","adj.P.Val") %in% colnames(query.f)),
          !anyDuplicated(reference.f$gene_id),!anyDuplicated(query.f$gene_id))
both.genes = intersect(reference.f$gene_id,query.f$gene_id)
if (length(both.genes)<2L) stop("At least two shared genes are required for correlation plots.")

reportOverlap <- function(reference,query,description) {
    ref.sig = filter(reference,adj.P.Val<.05)$gene_id
    query.sig = filter(query,adj.P.Val<.05)$gene_id
    cat("\n",description,"\n",sep="")
    cat(reference_label,":",length(ref.sig),"significant genes\n")
    cat(query_label,":",length(query.sig),"significant genes\n")
    cat("Significant in both:",length(intersect(ref.sig,query.sig)),"\n")
    cat("Significant only in reference:",length(setdiff(ref.sig,query.sig)),"\n")
    cat("Significant only in query:",length(setdiff(query.sig,ref.sig)),"\n")
}
provenance_file <- paste0(output_prefix,"_overlap-summary.txt")
capture.output({
    cat("Comparison:",run$id,"\nModel:",run$model_type,"\n")
    reportOverlap(reference.f,query.f,"Based on all genes tested in each result")
    cat("\nGenes tested in both:",length(both.genes),"\n")
    reportOverlap(filter(reference.f,gene_id %in% both.genes),filter(query.f,gene_id %in% both.genes),
                  "Based on genes tested in both results")
},file=provenance_file)
cat(readLines(provenance_file),sep="\n")
reference.f <- reference.f[match(both.genes,reference.f$gene_id),,drop=FALSE]
query.f <- query.f[match(both.genes,query.f$gene_id),,drop=FALSE]

pearsonCor <- function(x,y) {
    if (any(!is.finite(x)) || any(!is.finite(y))) stop("Correlations require finite statistics.")
    if (sd(x)==0 || sd(y)==0) return(NA_real_)
    cor(x,y,method="pearson")
}

f.df = data.frame(gene_id=both.genes,F_reference=reference.f$F,F_query=query.f$F,
                  adj.P.Val_reference=reference.f$adj.P.Val,adj.P.Val_query=query.f$adj.P.Val)
f.corr = round(pearsonCor(f.df$F_reference,f.df$F_query),4)
p1 <- ggplot(f.df,aes(x=F_reference,y=F_query))+
    rasterize(geom_point(size=.1),dpi=300)+
    labs(title=paste0("rho= ",f.corr),
         x=paste(strwrap(reference_label,width=12),collapse="\n"),
         y=paste(strwrap(query_label,width=12),collapse="\n"))+
    scale_x_continuous(n.breaks=3)+scale_y_continuous(n.breaks=3)+
    theme_bw()+theme(panel.grid.minor=element_blank(),aspect.ratio=1,text=element_text(size=8))
if (any(f.df$adj.P.Val_reference<.05)) {
    p1 <- p1+geom_vline(xintercept=min(f.df$F_reference[f.df$adj.P.Val_reference<.05]),lty=2,color="red")
}
if (any(f.df$adj.P.Val_query<.05)) {
    p1 <- p1+geom_hline(yintercept=min(f.df$F_query[f.df$adj.P.Val_query<.05]),lty=2,color="red")
}
## Keep the historical view for cross-annotation comparisons; show the full range for sensitivity comparisons.
f_limit = if (matched_domains) max(c(f.df$F_reference,f.df$F_query))*1.05 else if (run$model_type=="whole-tissue") 25 else 5.5
if (f_limit==0) f_limit = 1
p1 <- p1+coord_cartesian(xlim=c(0,f_limit),ylim=c(0,f_limit))


# MATCH LOGFCS BY GENE ID, SEX/DIAGNOSIS CONTRAST AND DOMAIN LABEL #

getLogFC <- function(table,comparison) {
    stopifnot(all(c("gene_id","sex","group","logFC") %in% colnames(table)))
    if (run$model_type=="whole-tissue") table$annotation = "all"
    stopifnot("annotation" %in% colnames(table))
    table <- table[paste(table$sex,table$group,sep="_")==comparison,,drop=FALSE]
    domains <- unique(table$annotation)
    if (!length(domains)) stop("Missing comparison: ",comparison)
    values <- vapply(domains,function(domain) {
        tmp <- table[table$annotation==domain,,drop=FALSE]
        if (anyDuplicated(tmp$gene_id) || !all(both.genes %in% tmp$gene_id)) stop("Missing or duplicated gene/contrast/domain keys.")
        tmp$logFC[match(both.genes,tmp$gene_id)]
    },numeric(length(both.genes)))
    colnames(values) <- domains
    values
}

if (run$model_type=="whole-tissue" || matched_domains) {
    df1 <- bind_rows(lapply(comparisons,function(comparison) {
        ref <- getLogFC(reference.t,comparison)
        query <- getLogFC(query.t,comparison)
        if (!setequal(colnames(ref),colnames(query))) stop("Matched-annotation comparisons require the same domain labels.")
        bind_rows(lapply(colnames(ref),function(domain) {
            data.frame(gene_id=both.genes,sex.group=comparison,annotation=domain,
                       logFC_reference=ref[,domain],logFC_query=query[,domain],
                       rho=round(pearsonCor(ref[,domain],query[,domain]),4))
        }))
    }))
    df1$sex.group <- factor(df1$sex.group,levels=comparisons)
    df1$annotation <- factor(df1$annotation,levels=unique(df1$annotation))
    p2 <- ggplot(df1,aes(x=logFC_reference,y=logFC_query))+
        rasterize(geom_point(size=.1),dpi=300)+
        labs(x=paste("logFC",reference_label),y=paste("logFC",query_label))+
        theme_bw()+theme(panel.grid.minor=element_blank(),text=element_text(size=8),aspect.ratio=1,
                        strip.background=element_rect(fill="transparent",color=NA))
    if (run$model_type=="whole-tissue") {
        facet_labels <- distinct(df1,sex.group,rho)
        labels <- paste(facet_labels$sex.group,"\nrho=",round(facet_labels$rho,2))
        names(labels) <- as.character(facet_labels$sex.group)
        p2 <- p2+facet_wrap(vars(sex.group),ncol=6,labeller=as_labeller(labels))
    } else {
        p2 <- p2+facet_grid(rows=vars(annotation),cols=vars(sex.group))+
            geom_text(data=distinct(df1,annotation,sex.group,rho),
                      aes(x=-Inf,y=Inf,label=paste0("rho= ",round(rho,2))),inherit.aes=FALSE,hjust=-.05,vjust=1.2,size=2)
    }
    fc_limit = if (matched_domains) max(abs(c(df1$logFC_reference,df1$logFC_query)))*1.05 else 3
    if (fc_limit==0) fc_limit = 1
    p2 <- p2+coord_cartesian(xlim=c(-fc_limit,fc_limit),ylim=c(-fc_limit,fc_limit))
    pdf_height <- if (run$model_type=="whole-tissue") 2.5 else max(2.5,nlevels(df1$annotation)+1)
    pdf(file=paste0(output_prefix,"_F-stat-logFC_correlation.pdf"),width=6.5,height=pdf_height)
    grid.arrange(p1,p2,ncol=2,widths=c(1.6,6))
    dev.off()
} else {
    ## Historical domain-SP versus domain-CT: all pairs of domain-specific logFC vectors.
    df2 <- bind_rows(lapply(comparisons,function(comparison) {
        ref <- getLogFC(reference.t,comparison)
        query <- getLogFC(query.t,comparison)
        corr.m <- outer(seq_len(ncol(ref)),seq_len(ncol(query)),Vectorize(function(i,j) pearsonCor(ref[,i],query[,j])))
        cor.df <- expand.grid(reference_domain=colnames(ref),query_domain=colnames(query),stringsAsFactors=FALSE)
        cor.df$pearson_r <- as.vector(corr.m)
        cor.df$reference_domain <- factor(cor.df$reference_domain,levels=colnames(ref))
        cor.df$query_domain <- factor(cor.df$query_domain,levels=rev(colnames(query)))
        cor.df$sex.group <- comparison
        cor.df
    }))
    df2$sex.group <- factor(df2$sex.group,levels=comparisons)
    p4 <- ggplot(df2,aes(x=reference_domain,y=query_domain,fill=pearson_r))+
        geom_tile(color="grey50",linewidth=.1)+
        scale_fill_gradientn("Pearson\nrho",colors=colorRampPalette(RColorBrewer::brewer.pal(n=7,"RdBu")[7:1])(20),limits=c(0,1))+
        facet_wrap(vars(sex.group),ncol=6)+
        labs(x=paste("logFC",reference_label),y=paste("logFC",query_label),title="Domain-restricted logFC correlations")+
        theme_minimal()+theme(aspect.ratio=1,panel.grid=element_blank(),text=element_text(size=8),
            plot.title=element_text(hjust=.5),axis.ticks=element_line(color="grey50",linewidth=.3),axis.text.y=element_text(color="black"))
    pdf(file=paste0(output_prefix,"_F-stat-logFC_correlation.pdf"),width=6.5,height=2.5)
    grid.arrange(p1,p4+theme(legend.position="none"),ncol=2,widths=c(1.6,6))
    grid.arrange(p1,p4,ncol=2,widths=c(1.6,6))
    dev.off()
}

cat("\nReproducibility information:\n\n")
print(sessioninfo::session_info(info=c("platform","packages","external")))
