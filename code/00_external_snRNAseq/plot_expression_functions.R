# Plot the same gene set across summarized expression objects.
# plot_settings is a named list matching list_summarized_objects; each entry may
# specify levels, labels, exclude, and title. Omitted settings use column order.
plot_prop_detected <- function(SZBD_gene_set, list_summarized_objects,
                               plot_settings=list()) {
    object_names <- names(list_summarized_objects)

    shared.genes <- Reduce(intersect,lapply(list_summarized_objects,rownames))
    plot.genes <- intersect(shared.genes,SZBD_gene_set)
    if (!length(plot.genes)) stop("No requested genes are shared by all summarized objects.")

    plots <- lapply(object_names,function(object_name) {
        se_summ <- list_summarized_objects[[object_name]]
        settings <- plot_settings[[object_name]]

        annotations <- colnames(se_summ)
        annotation_levels <- names(settings$palette)
        if (is.null(annotation_levels)) annotation_levels <- annotations

        ## Subset before realization; retain matrix dimensions for single genes/groups.
        values <- as.matrix(SummarizedExperiment::assay(se_summ,"logcounts.prop.detected")[plot.genes,,drop=FALSE])
        values.df <- data.frame(
            gene_id=rep(plot.genes,times=length(annotations)),
            annotation=factor(rep(annotations,each=length(plot.genes)),
                levels=annotation_levels),
            prop.detected=as.vector(values)
        )
        plot_title <- settings$title
        if (is.null(plot_title)) plot_title <- object_name
        ggplot(values.df,aes(x=annotation,y=prop.detected))+
            ggbeeswarm::geom_quasirandom(aes(color=annotation))+ylim(0,1)+
            scale_color_manual(values=settings$palette, guide="none")+
            geom_boxplot(alpha=0.5, outliers=FALSE)+
            labs(title=plot_title,x=NULL,y="Proportion of obs. with expression")+
            theme_minimal()+theme(panel.grid.major.x=element_blank(), panel.grid.minor=element_blank())
    })
    names(plots) <- object_names
    return(plots)
}
