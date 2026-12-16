groupContrasts <- function(.fit_results, .comparisons, return_contrasts=FALSE) {
    ## Explicit coefficient names avoid partial matches between domain labels.
    cont_mtx <- matrix(0,nrow=ncol(coef(.fit_results)),ncol=nrow(.comparisons),
                       dimnames=list(colnames(coef(.fit_results)),.comparisons$coef))
    needed <- unique(c(.comparisons$reference,.comparisons$comparison))
    if (!all(needed %in% rownames(cont_mtx))) {
        stop("Required group coefficients are absent: ",paste(setdiff(needed,rownames(cont_mtx)),collapse=", "))
    }
    for (i in seq_len(nrow(.comparisons))) {
        cont_mtx[.comparisons$reference[[i]],i] <- -1
        cont_mtx[.comparisons$comparison[[i]],i] <- 1
    }
    if (return_contrasts) return(cont_mtx)
    contrasts.fit(.fit_results,cont_mtx)
}

getTopTable <- function(eBayes_results, .coef="all", gene_data) {
    all_coef <- identical(.coef,"all")
    if (all_coef || length(.coef)>1L) {
        selected <- if (all_coef) seq_len(ncol(coef(eBayes_results))) else .coef
        t.df <- topTable(eBayes_results,n=Inf,coef=selected,sort.by="none")
        stopifnot(identical(rownames(t.df),rownames(eBayes_results)))
        t.df$df.prior <- eBayes_results$df.prior
        t.df$df.total <- eBayes_results$df.total
    } else {
        t.df <- topTable(eBayes_results,coef=.coef,n=Inf)
    }
    t.df$gene_id <- rownames(t.df)
    t.df$gene_name <- gene_data[t.df$gene_id,"gene_name"]
    rownames(t.df) <- NULL
    t.df
}

sexTopTable <- function(.eBayes_results, comparisons, gene_data) {
    resList <- lapply(seq_len(nrow(comparisons)),function(i) {
        t.df <- getTopTable(.eBayes_results,comparisons$coef[[i]],gene_data)
        t.df$coef <- comparisons$coef[[i]]
        t.df$sex <- comparisons$sex[[i]]
        t.df$group <- comparisons$group[[i]]
        if ("annotation" %in% colnames(comparisons)) t.df$annotation <- comparisons$annotation[[i]]
        t.df
    })
    results <- do.call(rbind,resList)
    results$sex <- factor(results$sex,levels=c("F","M"))
    results$group <- factor(results$group,levels=c("NTC.MDD","NTC.BD","MDD.BD"))
    if ("annotation" %in% colnames(results)) {
        results$annotation <- factor(results$annotation,levels=unique(comparisons$annotation))
    }
    results
}
