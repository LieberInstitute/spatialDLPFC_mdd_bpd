args <- commandArgs(trailingOnly=TRUE)
stopifnot(length(args)==3L)
a <- read.csv(args[[1L]],row.names=1,check.names=FALSE)
b <- read.csv(args[[2L]],row.names=1,check.names=FALSE)
# Runtime and feature-metadata columns are not numerical nnSVG results.
statistics <- c("n_spots_nonzero","sigma.sq","tau.sq","phi","loglik","mean","var",
                "spcov","prop_sv","loglik_lm","LR_stat","rank","pval","padj")
report <- data.frame(sample_id=args[[3L]],check="gene_ids_and_order",
    passed=identical(rownames(a),rownames(b)),n_different=NA_integer_,max_abs_difference=NA_real_)
for (stat in statistics) {
    present <- stat %in% colnames(a) && stat %in% colnames(b)
    pass <- present && identical(a[[stat]],b[[stat]])
    n_diff <- NA_integer_; max_diff <- NA_real_
    if (present && nrow(a)==nrow(b)) {
        equal <- (is.na(a[[stat]]) & is.na(b[[stat]])) |
            (!is.na(a[[stat]]) & !is.na(b[[stat]])) & a[[stat]]==b[[stat]]
        n_diff <- sum(!equal)
        delta <- abs(a[[stat]]-b[[stat]])
        max_diff <- if(all(is.na(delta))) NA_real_ else max(delta,na.rm=TRUE)
    }
    report <- rbind(report,data.frame(sample_id=args[[3L]],check=stat,passed=pass,
        n_different=n_diff,max_abs_difference=max_diff))
}
write.csv(report,paste0(args[[3L]],"_nnSVG_comparison.csv"),row.names=FALSE)
print(report)
if (!all(report$passed)) stop("nnSVG equivalence failed; see comparison CSV in task work directory.")
