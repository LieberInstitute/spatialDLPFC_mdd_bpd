args <- commandArgs(trailingOnly=TRUE)
if (length(args)!=2L) {
    stop("Usage: Rscript plot_DE-results_covariate-sensitivity.R <run_json> <results_dir>")
}
options(device=function(...) grDevices::pdf(file=NULL,...))
suppressPackageStartupMessages({
    library(dplyr)
    library(ggplot2)
    library(grid)
    library(jsonlite)
})
set.seed(123)
run <- fromJSON(args[[1L]],simplifyVector=FALSE)
results_dir <- args[[2L]]


# LOAD F-SIGNIFICANT GENES WITH AT LEAST ONE SIGNIFICANT T TEST #

## Keep the historical display names/order and include the additional PMI model.
covars = c("none","pc3 only","nspots","chrM_ratio","age","PMI","BMI","Smoking","RIN")
names(covars) <- c("baseline","pc3-only","nobs","chrM-ratio","age","PMI","BMI","smoking","RIN")

## Restrict comparisons to the covariate sets selected for this run.
available_covars <- unique(vapply(run$tables,
    function(x) x$covariate_set_id, character(1)))

if (!all(available_covars %in% names(covars))) {
    stop("Unknown covariate-set ID in run.json.")
}
covars <- covars[names(covars) %in% available_covars]

if (!all(c("baseline","pc3-only") %in% names(covars))) {
    stop("Overlap plots require baseline and pc3-only.")
}

annotation_names = c("domain_sp"="domain-SP","domain_ct"="domain-CT")
model_names = c("whole-tissue","domain-restricted")

## The summary already restricts to F-test adj p<.05; n_ttest_sig counts significant t tests.
deList <- lapply(run$tables,function(table) {
    if (!table$covariate_set_id %in% names(covars)) stop("No display label defined for covariate set: ",table$covariate_set_id)
    if (!table$annotation %in% names(annotation_names)) stop("This comparison requires domain_sp/domain_ct inputs.")
    deg.df = read.csv(file.path(results_dir,table$file),check.names=FALSE)
    stopifnot(all(c("gene_name","adj.P.Val","n_ttest_sig") %in% colnames(deg.df)))
    list(genes=filter(deg.df,adj.P.Val<.05,n_ttest_sig>0)$gene_name,
         covar=unname(covars[[table$covariate_set_id]]),
         annotation=unname(annotation_names[[table$annotation]]),model=table$model_type)
})


# COUNT UNIQUE GENES AND SHARED OVERLAPS USING THE HISTORICAL DEFINITION #

getIntersections <- function(upsetList) {
    totally.unique = lapply(names(upsetList),function(x) {
        ref1 = upsetList[[x]]
        q1 = unlist(upsetList[setdiff(names(upsetList),x)])
        return(setdiff(ref1,q1))
    })
    names(totally.unique) <- names(upsetList)

    all.overlaps = table(unlist(upsetList))
    all.overlaps = names(all.overlaps)[all.overlaps==length(upsetList)]

    ## The first set is the no-covariate baseline; all remaining sets include PC3.
    pc3.overlaps = table(unlist(upsetList[-1]))
    pc3.overlaps = setdiff(names(pc3.overlaps)[pc3.overlaps==(length(upsetList)-1)],all.overlaps)

    data.frame(group=c(names(upsetList),"all_models","pc3_models"),
        n_DEGs=c(sapply(totally.unique,length),length(all.overlaps),length(pc3.overlaps)),
        type=c(rep("unique",length(totally.unique)),"overlaps","overlaps"))
}

dfList <- lapply(model_names,function(model_name) {
    bind_rows(lapply(unname(annotation_names),function(annotation_name) {
        entries <- Filter(function(x) x$model==model_name && x$annotation==annotation_name,deList)
        entry_names <- vapply(entries,function(x) x$covar,character(1))
        if (anyDuplicated(entry_names) || !setequal(entry_names,unname(covars))) {
            stop("Expected one result for each covariate set for ",model_name," / ",annotation_name,".")
        }
        upsetList <- lapply(unname(covars),function(x) entries[[match(x,entry_names)]]$genes)
        names(upsetList) <- unname(covars)
        names(upsetList)[2] <- "pc3_only"
        cat("\nNumber of DEGs (",model_name,", ",annotation_name,"):\n",sep="")
        print(sapply(upsetList,length))
        getIntersections(upsetList) %>% mutate(annotation=annotation_name,model=model_name)
    }))
})

df.all = bind_rows(dfList) %>%
    mutate(group=factor(group,levels=rev(c("all_models","pc3_models","none","pc3_only","age","nspots","PMI","BMI","chrM_ratio","Smoking","RIN"))),
           annotation=factor(annotation,levels=rev(c("domain-SP","domain-CT"))),
           model=factor(model,levels=c("whole-tissue","domain-restricted")),
           type=factor(type,levels=c("overlaps","unique")))


# PRESERVE THE PUBLICATION FIGURE STYLING AND DIMENSIONS #

p1 <- ggplot(df.all,aes(y=group,x=n_DEGs,fill=annotation))+
    geom_bar(stat="identity",position="dodge")+
    scale_fill_manual(values=c("domain-SP"="black","domain-CT"="grey50"))+
    facet_grid(rows=vars(type),cols=vars(model),scales="free_y",space="free")+
    theme_bw()+theme(text=element_text(size=6),legend.position="inside",legend.position.inside=c(.8,.2),
                    legend.key.size=unit(6,"pt"))
pdf(file=paste0(run$id,"_similarity-dissimilarity.pdf"),width=3.5,height=3.5)
print(p1)
dev.off()

# COUNT F-SIGNIFICANT GENES WITH AT LEAST ONE SIGNIFICANT T TEST #

## Count genes, not significant contrasts; retain zero counts for empty DEG sets.
deg.df = bind_rows(lapply(deList,function(x) {
    data.frame(covar=x$covar,annotation=x$annotation,model=x$model,n=length(x$genes))
})) %>%
    mutate(covar=factor(covar,levels=unname(covars)),
           annotation=factor(annotation,levels=c("domain-SP","domain-CT")),
           model=factor(model,levels=c("whole-tissue","domain-restricted")))

p2 <- ggplot(deg.df,aes(x=covar,y=n,fill=annotation))+
    geom_bar(stat="identity",position="dodge")+
    scale_fill_manual(values=c("domain-SP"="black","domain-CT"="grey50"))+
    facet_wrap(vars(model),ncol=1)+
    theme_bw()+theme(text=element_text(size=6),legend.position="bottom",panel.grid.minor=element_blank())
pdf(file=paste0(run$id,"_number-DEGs.pdf"),width=3,height=3)
print(p2)
dev.off()

cat("\nReproducibility information:\n\n")
print(sessioninfo::session_info(info=c("platform","packages","external")))
