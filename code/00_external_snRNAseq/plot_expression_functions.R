# Plot the same gene set across summarized expression objects.
# plot_settings is a named list matching list_summarized_objects; each entry may
# specify levels, labels, exclude, and title. Omitted settings use column order.
plot_prop_detected <- function(SZBD_gene_set, list_summarized_objects,
                               plot_settings=list()) {
    object_names <- names(list_summarized_objects)
    if (!length(list_summarized_objects) || is.null(object_names) ||
        anyNA(object_names) || any(!nzchar(object_names)) || anyDuplicated(object_names)) {
        stop("Provide a nonempty named list of summarized objects with unique names.")
    }
    if (length(plot_settings) && (is.null(names(plot_settings)) ||
        anyDuplicated(names(plot_settings)) || any(!names(plot_settings) %in% object_names))) {
        stop("plot_settings must be named to match the summarized objects.")
    }
    shared.genes <- Reduce(intersect,lapply(list_summarized_objects,rownames))
    plot.genes <- intersect(shared.genes,SZBD_gene_set)
    if (!length(plot.genes)) stop("No requested genes are shared by all summarized objects.")

    plots <- lapply(object_names,function(object_name) {
        se_summ <- list_summarized_objects[[object_name]]
        settings <- plot_settings[[object_name]]
        annotations <- colnames(se_summ)
        if (is.null(annotations) || anyNA(annotations) || anyDuplicated(annotations)) {
            stop("Missing or duplicated annotation names in ",object_name)
        }
        keep <- !annotations %in% settings$exclude
        annotations <- annotations[keep]
        if (!length(annotations)) stop("No annotations remain in ",object_name)
        annotation_levels <- settings$levels
        if (is.null(annotation_levels)) annotation_levels <- annotations
        if (any(!annotations %in% annotation_levels)) {
            stop("Annotation levels omit columns in ",object_name,"; use exclude to remove them explicitly.")
        }
        annotation_labels <- settings$labels
        if (is.null(annotation_labels)) annotation_labels <- annotation_levels
        if (length(annotation_labels)!=length(annotation_levels)) {
            stop("Provide one label per annotation level in ",object_name)
        }
        ## Subset before realization; retain matrix dimensions for single genes/groups.
        values <- as.matrix(SummarizedExperiment::assay(se_summ,"logcounts.prop.detected")[plot.genes,keep,drop=FALSE])
        values.df <- data.frame(
            gene_id=rep(plot.genes,times=length(annotations)),
            annotation=factor(rep(annotations,each=length(plot.genes)),
                levels=annotation_levels,labels=annotation_labels),
            prop.detected=as.vector(values)
        )
        plot_title <- settings$title
        if (is.null(plot_title)) plot_title <- object_name
        ggplot2::ggplot(values.df,ggplot2::aes(x=annotation,y=prop.detected))+
            ggbeeswarm::geom_quasirandom()+
            ggplot2::ylim(0,1)+
            ggplot2::labs(title=plot_title,x=NULL,y="Proportion detected")
    })
    names(plots) <- object_names
    return(plots)
}
