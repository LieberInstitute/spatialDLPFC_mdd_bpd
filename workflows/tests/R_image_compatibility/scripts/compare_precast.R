args <- commandArgs(trailingOnly=TRUE)
stopifnot(length(args)==2L)
suppressPackageStartupMessages(library(Seurat))
a.env <- new.env();b.env <- new.env()
load(args[[1L]],envir=a.env);load(args[[2L]],envir=b.env)
a <- a.env$seuInt;b <- b.env$seuInt
stopifnot(inherits(a,"Seurat"),inherits(b,"Seurat"))
report <- data.frame(check=character(),passed=logical(),max_abs_difference=numeric())
check <- function(name,x,y) {
    delta <- NA_real_
    if(is.numeric(x) && is.numeric(y) && identical(dim(x),dim(y)) && length(x)==length(y)) {
        d <- abs(x-y);delta <- if(length(d) && !all(is.na(d))) max(d,na.rm=TRUE) else NA_real_
    }
    report <<- rbind(report,data.frame(check=name,passed=identical(x,y),max_abs_difference=delta))
}
check("cell_order",colnames(a),colnames(b))
check("feature_order",rownames(a),rownames(b))
check("colData_and_cluster_labels",a[[]],b[[]])
check("active_ident",Idents(a),Idents(b))
check("assay_names",Assays(a),Assays(b))
for (assay in intersect(Assays(a),Assays(b))) {
    check(paste(assay,"layers"),Layers(a[[assay]]),Layers(b[[assay]]))
    check(paste(assay,"feature_metadata"),a[[assay]][[]],b[[assay]][[]])
    check(paste(assay,"variable_features"),VariableFeatures(a[[assay]]),VariableFeatures(b[[assay]]))
    for(layer in intersect(Layers(a[[assay]]),Layers(b[[assay]]))) {
        check(paste(assay,layer),LayerData(a[[assay]],layer=layer),LayerData(b[[assay]],layer=layer))
    }
}
check("reduction_names",Reductions(a),Reductions(b))
for (red in intersect(Reductions(a),Reductions(b))) {
    check(paste(red,"embeddings"),Embeddings(a,red),Embeddings(b,red))
    check(paste(red,"loadings"),Loadings(a,red),Loadings(b,red))
    check(paste(red,"stdev"),Stdev(a,red),Stdev(b,red))
}
# Command timestamps and elapsed times are deliberately excluded.
write.csv(report,"PRECAST_k9_n1663_image_comparison.csv",row.names=FALSE)
print(report)
if(!all(report$passed)) stop("PRECAST equivalence failed; see comparison CSV in task work directory.")
