args <- commandArgs(trailingOnly=TRUE)
if (length(args)!=5L) {
    stop("Usage: Rscript plot_DE-results_model-overlap.R <whole_summary> <domain_summary> <annotation> <output_prefix> <color_palettes>")
}
options(device=function(...) grDevices::pdf(file=NULL,...))
suppressPackageStartupMessages({
    library(dplyr)
    library(ggplot2)
    library(gridExtra)
})
annotation <- args[[3L]]
output_prefix <- args[[4L]]
cpList <- readRDS(args[[5L]])
comparisons = c("F_NTC.MDD","F_NTC.BD","F_MDD.BD","M_NTC.MDD","M_NTC.BD","M_MDD.BD")


# LOAD ONLY THE F-SIGNIFICANT DEG SUMMARIES #

loadSummary <- function(file,model_type) {
    deg.df <- read.csv(file,check.names=FALSE)
    stopifnot(all(c("gene_id","gene_name") %in% colnames(deg.df)),!anyDuplicated(deg.df$gene_id))
    if (model_type=="whole-tissue") {
        domains <- "all"
    } else {
        domains <- sub("_F_NTC\\.MDD_coef$","",grep("_F_NTC\\.MDD_coef$",colnames(deg.df),value=TRUE))
        ## With no F-significant genes, the empty summary has unsuffixed coefficient columns.
        if (!length(domains)) domains <- sub("_F_NTC\\.MDD$","",grep("_F_NTC\\.MDD$",colnames(deg.df),value=TRUE))
        if (!length(domains)) stop("No domain coefficient columns in ",file)
    }
    empty <- data.frame(gene_id=character(),gene_name=character(),comparison=character(),domain=character(),direction=numeric())
    if (!nrow(deg.df)) return(list(results=empty,domains=domains))
    sig.df <- bind_rows(lapply(comparisons,function(comparison) {
        bind_rows(lapply(domains,function(domain) {
            prefix <- if (model_type=="whole-tissue") comparison else paste(domain,comparison,sep="_")
            coef_column <- paste0(prefix,"_coef")
            sig_column <- paste0(prefix,"_ttest")
            stopifnot(all(c(coef_column,sig_column) %in% colnames(deg.df)))
            keep <- !is.na(deg.df[[sig_column]]) & deg.df[[sig_column]]!="NS"
            data.frame(gene_id=deg.df$gene_id[keep],gene_name=deg.df$gene_name[keep],
                       comparison=rep(comparison,sum(keep)),domain=rep(domain,sum(keep)),direction=sign(deg.df[[coef_column]][keep]))
        }))
    }))
    list(results=sig.df,domains=domains)
}
whole <- loadSummary(args[[1L]],"whole-tissue")
domain <- loadSummary(args[[2L]],"domain-restricted")
domain_names <- domain$domains
if (!annotation %in% c("domain_sp","domain_ct")) stop("Select domain_sp or domain_ct for this plot.")
clus.pal <- if (annotation=="domain_sp") cpList$smoothed.bright else cpList$transfer.bright
if (!all(domain_names %in% names(clus.pal))) stop("Missing domain colors in colorPalettes.rds.")


# WHOLE-TISSUE / DOMAIN-RESTRICTED OVERLAP BY COMPARISON AND DIRECTION #

whole.sig <- whole$results %>% select(gene_id,comparison,dir_whole=direction)
domain.sig <- domain$results %>% rename(dir_domain=direction)
combined <- left_join(domain.sig,whole.sig,by=c("gene_id","comparison")) %>%
    mutate(dir_whole=ifelse(is.na(dir_whole),0,dir_whole))
whole.only <- anti_join(whole$results,domain.sig,by=c("gene_id","comparison")) %>%
    transmute(gene_id,gene_name,comparison,domain="all",dir_whole=direction,dir_domain=0)

counts <- bind_rows(combined,whole.only) %>%
    count(comparison,domain,dir_whole,dir_domain,name="n_DEGs")
## Explicit zero entries replace the historical sample-specific add_row calls.
possible <- expand.grid(comparison=comparisons,domain=c("all",domain_names),
                        dir_whole=c(-1,0,1),dir_domain=c(-1,0,1),stringsAsFactors=FALSE) %>%
    filter((domain=="all" & dir_domain==0 & dir_whole!=0) | (domain!="all" & dir_domain!=0))
overlap.df <- left_join(possible,counts,by=c("comparison","domain","dir_whole","dir_domain")) %>%
    mutate(n_DEGs=ifelse(is.na(n_DEGs),0,n_DEGs),
           n_models=ifelse(dir_whole!=0 & dir_domain!=0,"two models","one model"),
           ## Preserve the historical directional display; discordant directions are reported below.
           dir_overall=ifelse(dir_domain<0 | dir_whole<0,"decreased","increased"),
           n_DEGs_dir=ifelse(dir_overall=="decreased",-n_DEGs,n_DEGs),
           comparison=factor(comparison,levels=comparisons),domain=factor(domain,levels=c("all",domain_names)))
overlap.df$facets <- factor(paste(overlap.df$domain,overlap.df$n_models),
    levels=c("all one model",paste(domain_names,"two models"),paste(domain_names,"one model")),
    labels=c("WT\nonly",rep("WT & DR\noverlap",length(domain_names)),rep("DR only",length(domain_names))))


# DOMAIN-RESTRICTED OVERLAP BETWEEN DOMAINS; DIAGONAL COUNTS DOMAIN-UNIQUE GENES #

comp.df <- bind_rows(lapply(comparisons,function(comparison) {
    sets <- lapply(domain_names,function(domain) {
        domain.sig$gene_id[domain.sig$comparison==comparison & domain.sig$domain==domain]
    })
    names(sets) <- domain_names
    bind_rows(lapply(domain_names,function(reference) {
        bind_rows(lapply(domain_names,function(query) {
            n_overlap <- if (reference==query) length(setdiff(sets[[reference]],unlist(sets[setdiff(domain_names,reference)]))) else length(intersect(sets[[reference]],sets[[query]]))
            data.frame(comparison=comparison,reference=reference,query=query,n_overlap=n_overlap,n_ref_total=length(sets[[reference]]))
        }))
    }))
})) %>%
    mutate(reference=factor(reference,levels=rev(domain_names)),query=factor(query,levels=domain_names),
           comparison=factor(comparison,levels=comparisons),
           fill_bin=cut(n_overlap,breaks=c(0,1,4,7,10,13,Inf),right=FALSE,
                        labels=c("0","1-3","4-6","7-9","10-12",">12")))


# SAVE OVERLAP COUNTS AND DIRECTION CHECKS #

summary.df <- bind_rows(lapply(comparisons,function(comparison) {
    wt <- whole.sig$gene_id[whole.sig$comparison==comparison]
    dr <- unique(domain.sig$gene_id[domain.sig$comparison==comparison])
    data.frame(comparison=comparison,whole_tissue=length(wt),domain_restricted=length(dr),
               shared=length(intersect(wt,dr)),whole_only=length(setdiff(wt,dr)),domain_only=length(setdiff(dr,wt)))
}))
summary_file <- paste0(output_prefix,"_WT-DR_DEG-overlap-summary.txt")
printTable <- function(x,...) print(as.data.frame(x),row.names=FALSE)
capture.output({
    cat("Run/input:",output_prefix,"\nAnnotation:",annotation,"\n")
    cat("WT = whole-tissue; DR = domain-restricted. DEG: F-test adj p<.05 and contrast t-test adj p<.05.\n\n")
    printTable(summary.df,row.names=FALSE)
    cat("\nGenes significant in both models with discordant directions:\n")
    printTable(filter(combined,dir_whole!=0,dir_domain!=dir_whole),row.names=FALSE)
    cat("\nGenes significant in opposite directions across domains:\n")
    printTable(domain.sig %>% group_by(gene_id,gene_name,comparison) %>%
          summarise(n_directions=n_distinct(dir_domain),.groups="drop") %>% filter(n_directions>1),row.names=FALSE)
    cat("\nGenes significant in opposite directions across NTC-versus-diagnosis comparisons (within each domain):\n")
    directions <- bind_rows(mutate(whole$results,model="whole-tissue"),
                            mutate(domain$results,model="domain-restricted"))
    printTable(directions %>% filter(grepl("NTC\\.",comparison)) %>% group_by(model,gene_id,gene_name,domain) %>%
          summarise(n_comparisons=n_distinct(comparison),n_directions=n_distinct(direction),.groups="drop") %>%
          filter(n_comparisons>1,n_directions>1),row.names=FALSE)
    cat("\nDirectional counts (a DR gene can occur in multiple domains):\n")
    printTable(filter(overlap.df,n_DEGs>0),row.names=FALSE)
    cat("\nDR overlap by domain: off-diagonal = shared; diagonal = unique to that domain.\n")
    printTable(comp.df,row.names=FALSE)
},file=summary_file)


# PLOT DIRECTIONAL COUNTS AND DOMAIN OVERLAPS USING THE REFERENCE STYLE #

p1 <- ggplot(overlap.df,aes(x=domain,y=n_DEGs_dir,fill=domain))+
    geom_bar(data=filter(overlap.df,dir_overall=="decreased"),aes(group=n_models),stat="identity",position="stack",color="black",linewidth=.3,width=.7)+
    geom_bar(data=filter(overlap.df,dir_overall=="increased"),aes(group=n_models),stat="identity",position="stack",color="black",linewidth=.3,width=.7)+
    geom_hline(yintercept=0,linewidth=1)+
    scale_fill_manual(values=c("WT"="grey",clus.pal),guide="none")+
    facet_grid(cols=vars(facets),rows=vars(comparison),scales="free_x",space="free")+
    labs(y="# DEGs (directional)",x="domain")+
    theme_bw()+theme(strip.background=element_rect(fill="white",color=NA),
                     text=element_text(size=8),axis.text.x=element_text(angle=90,hjust=1,vjust=.5),
                     panel.grid.major.x=element_blank(),panel.grid.minor=element_blank())
y_limit <- max(if (annotation=="domain_sp") 40 else 60,
               overlap.df %>% group_by(comparison,domain,n_models,dir_overall) %>% summarise(n=sum(n_DEGs),.groups="drop") %>% pull(n))
p1 <- p1+coord_cartesian(ylim=c(-y_limit,y_limit))
fill_colors <- setNames(c("white",RColorBrewer::brewer.pal(n=5,"Greys")[2:5],"black"),levels(comp.df$fill_bin))
p2 <- ggplot(mutate(comp.df,facets="col\n1"),aes(x=query,y=reference,fill=fill_bin))+
    geom_tile(color="black",linewidth=.3)+scale_fill_manual(values=fill_colors,drop=FALSE)+
    facet_grid(rows=vars(comparison),cols=vars(facets))+
    labs(x="domain",fill="# DR DEGs\noverlap")+
    theme_minimal()+theme(legend.position="none",axis.title.y=element_blank(),
        text=element_text(size=8),axis.text.x=element_text(angle=90,hjust=1,vjust=.5),
        axis.ticks=element_blank(),axis.ticks.length=unit(0,"pt"),
        strip.background=element_rect(fill="white",color=NA),
        panel.grid.major=element_blank(),panel.grid.minor=element_blank())
plegend <- ggplot(comp.df,aes(x=query,y=reference,fill=fill_bin))+
    geom_tile(color="black",linewidth=.3)+scale_fill_manual(values=fill_colors,drop=FALSE)+
    facet_wrap(vars(comparison),ncol=2)+labs(x="domain",y="domain",fill="# DR DEGs\noverlap")+
    theme_minimal()
pdf(file=paste0(output_prefix,"_WT-DR_DEG-overlap.pdf"),width=3.5,height=5.5)
grid.arrange(p1,p2,ncol=2,widths=c(2,1))
print(plegend)
dev.off()

cat("\nReproducibility information:\n\n")
print(sessioninfo::session_info(info=c("platform","packages","external")))
