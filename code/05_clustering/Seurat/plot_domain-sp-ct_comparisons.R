# These plots belong inside the Seurat/Synapse conditional workflow.
# The comparison plots require unmerged MBv labels and transfer prediction scores.
# These inputs are not available from the public GSE333974 supplementary observations.

args <- commandArgs(trailingOnly=TRUE)
if (length(args) != 3L) {
    stop("Usage: Rscript plot_domain-sp-ct_comparisons.R <cluster_coldata> <transfer_results> <color_palettes>")
}

suppressPackageStartupMessages({
    library(dplyr)
    library(ggplot2)
    library(ggsankey)
})
set.seed(123)


# ALIGN QC-RETAINED CLUSTER ANNOTATIONS AND TRANSFER RESULTS #

clus.df <- read.csv(args[[1L]],row.names=1,check.names=FALSE)
mbv.results <- read.csv(args[[2L]],row.names=1,check.names=FALSE)
cpList <- readRDS(args[[3L]])
plot.df <- clus.df[!clus.df$remove_spots,,drop=FALSE]
spot_index <- match(plot.df$key,rownames(mbv.results))
stopifnot(!anyNA(spot_index), !anyDuplicated(rownames(mbv.results)),
          setequal(plot.df$key,rownames(mbv.results)))
mbv.results <- mbv.results[spot_index,,drop=FALSE]
plot.df$prediction.score.max <- mbv.results$prediction.score.max
plot.df$domain_ct <- factor(plot.df$domain_ct,
    levels=c("M.V","Ast","L2.3","L4","Inb","L5","L6","Olg"))


# SANKEY: ORIGINAL PRECAST, SMOOTHED PRECAST, MERGED AND ORIGINAL TRANSFER #

## Preserve the original four-stage flow, using the current annotation names.
plot.df$precast_original <- factor(plot.df$precast_k9_n1663_f,
    levels=c("Mng","L1","L2","L3.4","GABA","L5","L6","WM","low UMI"))
plot.df$precast_smoothed <- factor(plot.df$smoothed_k9_n1663_f,
    levels=c("L1","L2","L3.4","L5","L6","WM","low UMI","Mng","GABA"),
    labels=c("L1","L2","L3.4","L5","L6","WM","dropped","dropped","dropped"))
predicted_labels <- mbv.results$predicted.id
predicted_labels[predicted_labels %in% "Micro/Vasc"] <- "Micro.Vasc"
plot.df$seurat_original <- factor(predicted_labels,
    levels=c("Micro.Vasc","Astro","L2","L3","Inhb","L4","L5","L6","Oligo"))
stopifnot(!anyNA(plot.df[,c("precast_original","precast_smoothed","seurat_original","domain_ct")]),
          is.numeric(plot.df$prediction.score.max),all(is.finite(plot.df$prediction.score.max)))

sankey.df <- mutate(plot.df,
    sm_original=paste(precast_original,"sm og"),smoothed=paste(precast_smoothed,"sm"),
    se_original=paste(seurat_original,"se og"),seurat=paste(domain_ct,"se")) %>%
    make_long(sm_original,smoothed,seurat,se_original)

cl0 <- c(cpList$smoothed.bright,"Mng"=unname(cpList$low.res.bright["Micro.Vasc"]),
         "GABA"=unname(cpList$low.res.bright["Inhb"]),"low UMI"="grey")
names(cl0) <- paste(names(cl0),"sm og")
cl1 <- c(cpList$smoothed.bright,"dropped"="grey")
names(cl1) <- paste(names(cl1),"sm")
cl2 <- cpList$transfer.bright
names(cl2) <- paste(names(cl2),"se")
cl3 <- cpList$low.res.bright
names(cl3) <- paste(names(cl3),"se og")
node_names <- c(names(cl0),names(cl1),names(cl2),names(cl3))
pretty_names <- sub(" (sm og|sm|se og|se)$","",node_names)
pretty_names[pretty_names %in% "Micro.Vasc"] <- "M.V"
pretty_names[pretty_names %in% "Astro"] <- "Ast"
pretty_names[pretty_names %in% "Inhb"] <- "Inb"
pretty_names[pretty_names %in% "Oligo"] <- "Olg"
sankey.df$pretty_node <- factor(sankey.df$node,levels=node_names,labels=pretty_names)

pdf(file="domain-SP-CT_sankey.pdf")
p <- ggplot(sankey.df,aes(x=x,next_x=next_x,node=node,next_node=next_node,
                         fill=node,label=pretty_node)) +
    geom_sankey() + scale_fill_manual(values=c(cl0,cl1,cl2,cl3),guide="none") +
    theme_minimal()
print(p + geom_sankey_label())
print(p)
dev.off()


# DOMAIN-SP AND DOMAIN-CT AGREEMENT AND PREDICTION SCORES #

## Combine the dropped PRECAST categories, matching the Figure 1H reference.
plot.df$domain_sp_plot <- factor(as.character(plot.df$domain_sp),
    levels=c("L1","L2","L3.4","L5","L6","WM",
             "dropped.Mng","dropped.GABA","dropped.lowUMI"),
    labels=c("L1","L2","L3.4","L5","L6","WM","dropped","dropped","dropped"))
if (anyNA(plot.df$domain_sp_plot)) stop("Unexpected Domain-SP label in QC-retained spots.")
spots.df <- group_by(plot.df,domain_sp_plot,domain_ct) %>%
    summarise(n=n(),avg.score=mean(prediction.score.max),.groups="drop") %>%
    mutate(domain_sp_plot=factor(domain_sp_plot,levels=rev(levels(plot.df$domain_sp_plot))))
pdf(file="domain-SP-CT_compare_count-prediction-score_dotplot.pdf",
    width=3.4, height=3)
p <- ggplot(spots.df,aes(x=domain_ct,y=domain_sp_plot,size=n,color=avg.score)) +
    geom_point() +
    scale_color_gradientn("Avg. Seurat\nprediction\nscore",
        colors=c("white",RColorBrewer::brewer.pal(n=5,"Greys")), limits=c(0,1)) +
    scale_size("# spots",range=c(0,6),breaks=c(10,30,50)*1000,
        labels=function(x) paste0(x/1000,"k")) +
    scale_y_discrete("Domain-SP") +
    labs(title="Spot-level annotation",x="Domain-CT") +
    theme_minimal() + theme(panel.grid=element_blank(),aspect.ratio=1,
        legend.key.size=grid::unit(10,"pt"),legend.title=element_text(size=8),
        legend.text=element_text(size=7),plot.title=element_text(size=10),
        plot.subtitle=element_text(size=8),
        axis.text.x=element_text(angle=90,hjust=1,vjust=.5))
print(p)
dev.off()

cat("\nReproducibility information:\n\n")
print(sessioninfo::session_info(info = c("platform", "packages", "external")))
