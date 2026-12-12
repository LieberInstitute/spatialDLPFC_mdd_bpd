args <- commandArgs(trailingOnly=TRUE)
stopifnot(length(args)==3L)
a <- readRDS(args[[1L]]); b <- readRDS(args[[2L]])
stopifnot(identical(a$sample_id,args[[3L]]),identical(a$sample_id,b$sample_id))
checks <- c("genes","spots","sample_size_factors","sample_logcounts","reference_scale_logcounts")
report <- data.frame(sample_id=args[[3L]],check=checks,
    passed=vapply(checks,function(k)identical(a[[k]],b[[k]]),logical(1)))
report <- rbind(report,data.frame(sample_id=args[[3L]],
    check=c("historical_image_vs_rebuild_logcounts","seurat_image_vs_rebuild_logcounts"),
    passed=c(a$reference_exact,b$reference_exact)))
write.csv(report,paste0(args[[3L]],"_normalization_comparison.csv"),row.names=FALSE)
print(report)
cat("Reference-scale maximum differences:",a$reference_max_abs,b$reference_max_abs,"\n")
if (!all(report$passed)) stop("Normalization equivalence failed; see comparison CSV in task work directory.")
