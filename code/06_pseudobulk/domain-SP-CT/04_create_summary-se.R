args <- commandArgs(trailingOnly=TRUE)
if (length(args)!=3L) {
    stop("Usage: Rscript 04_create_summary-se.R <annotated_assay_h5> <aggregation_functions> <output_dir>")
}
h5_prefix <- sub("assays\\.h5$","",basename(args[[1L]]))
output_prefix <- sub("postQC_norm_$","",h5_prefix)
output_dir <- args[[3L]]

suppressPackageStartupMessages({
    library(SpatialExperiment)
    library(HDF5Array)
    library(SingleCellExperiment)
    library(DelayedArray)
    library(scuttle)
})
set.seed(123)
setAutoBlockSize(1e9)
source(args[[2L]])


# USE THE SAME SPOT SELECTION AS INTERSECTION PSEUDOBULK CREATION #

spe <- loadHDF5SummarizedExperiment(dir=dirname(args[[1L]]),prefix=h5_prefix)
stopifnot(all(c("sample_id","domain_sp","domain_ct","dx","sex") %in% colnames(colData(spe))))
n_input_spots <- ncol(spe)
keep_spots <- !is.na(spe$domain_sp) & !is.na(spe$domain_ct)
spe <- spe[,keep_spots]
stopifnot(!anyNA(spe$sample_id))
spe <- spe[,spe$domain_ct %in% c("Ast","Inb")]
if (!ncol(spe)) stop("No Ast/Inb spots with both annotations remain.")
cat("\nSpots selected:",ncol(spe),"of",n_input_spots,"\n")

## This describes spot expression, not the later detected-gene pseudobulk QC.
## Keep Inb-WM here as in 01_create_pseudobulk.R; the formatter selects modeled SP levels.
metadata_columns <- intersect(c("brnum","MBv_sample","dx","sex","age","RIN","batch","slide"),colnames(colData(spe)))
ids <- colData(spe)[,c("domain_ct","domain_sp"),drop=FALSE]
sce <- SingleCellExperiment(assays=list(logcounts=logcounts(spe)),rowData=rowData(spe),
    colData=colData(spe)[,metadata_columns,drop=FALSE],metadata=metadata(spe))


# SUMMARIZE MEAN EXPRESSION AND PROPORTION DETECTED BY CT AND SP #

cat(format(Sys.time()),"Aggregate logcounts by domain_ct and domain_sp\n")
se_summ <- aggregateSCE(sce,ids)
metadata(se_summ)$intersection_summary <- list(
    grouping=c("domain_ct","domain_sp"),domain_ct=c("Ast","Inb"),
    selection="Both domain labels present, then Ast/Inb; same as intersection creation.",
    input_spe=args[[1L]],n_input_spots=n_input_spots,n_retained_spots=ncol(sce),
    detection="Spot logcounts > 0; proportion across contributing spots, not pseudobulk columns."
)
cat("\nTotal spots aggregated:",sum(se_summ$nobs),"\n")
print(dim(se_summ))
print(colData(se_summ)[,c("domain_ct","domain_sp","nobs")])
if (!dir.exists(output_dir)) dir.create(output_dir,recursive=TRUE)
output_file <- file.path(output_dir,paste0(output_prefix,"summarized_domain-ct-domain-sp.Rdata"))
save(se_summ,file=output_file)
cat("\nSummary saved to:",output_file,"\n")

cat("\nReproducibility information:\n\n")
print(sessioninfo::session_info(info = c("platform", "packages", "external")))
