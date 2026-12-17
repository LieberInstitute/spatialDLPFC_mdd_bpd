load_DEGs <- function(t_file, deg_file, model_type, source, annotation_levels=NULL) {
    comparisons = c("F_NTC.MDD","F_NTC.BD","F_MDD.BD",
                    "M_NTC.MDD","M_NTC.BD","M_MDD.BD")
    if (!model_type %in% c("whole-tissue","domain-restricted")) stop("Unknown model type: ",model_type)
    t.df = read.csv(t_file,check.names=FALSE)
    deg.df = read.csv(deg_file,check.names=FALSE)
    stopifnot(all(c("gene_id","logFC","adj.P.Val","sex","group") %in% colnames(t.df)),
              "gene_id" %in% colnames(deg.df))
    if (model_type=="whole-tissue") {
        t.df$annotation = "all"
    } else {
        stopifnot("annotation" %in% colnames(t.df))
        if (is.null(annotation_levels)) annotation_levels = unique(t.df$annotation)
        if (!all(t.df$annotation %in% annotation_levels)) stop("Annotation levels omit domains present in the results.")
        t.df$annotation = factor(t.df$annotation,levels=annotation_levels)
    }
    t.df$dir = factor(sign(t.df$logFC),levels=c(1,-1),labels=c("Inc.","Dec."))
    ## Only genes passing the joint F test are eligible for a significant t test.
    ## Match gene IDs because gene symbols can be duplicated.
    t.df$adj.P.Val2 = ifelse(t.df$gene_id %in% deg.df$gene_id,t.df$adj.P.Val,.5)
    t.df$sex.group = factor(paste(t.df$sex,t.df$group,sep="_"),levels=comparisons)
    if (anyNA(t.df$sex.group)) stop("Unexpected sex/diagnosis comparison in ",t_file)
    t.df$source = source
    t.df$model_type = model_type
    t.df$annot_source = paste(t.df$annotation,t.df$source)
    return(t.df)
}

load_DEG_tables <- function(t_files, deg_files, source) {
    ## Match files by model/run prefix rather than their staging or arrival order.
    t_prefix = sub("_moderated-t-test\\.csv$","",basename(t_files))
    deg_prefix = sub("_degs-F-test-t-test\\.csv$","",basename(deg_files))
    stopifnot(!anyDuplicated(t_prefix),!anyDuplicated(deg_prefix),setequal(t_prefix,deg_prefix))
    deList <- lapply(seq_along(t_files),function(i) {
        model_type = sub("^(whole-tissue|domain-restricted)-model_.*$","\\1",t_prefix[[i]])
        load_DEGs(t_files[[i]],deg_files[[match(t_prefix[[i]],deg_prefix)]],model_type,source)
    })
    names(deList) <- t_prefix
    return(deList)
}
