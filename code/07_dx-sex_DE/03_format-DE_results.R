args <- commandArgs(trailingOnly=TRUE)
if (length(args)!=3L) {
    stop("Usage: Rscript 03_format-DE_results.R <model_fit> <prepared_pseudobulk> <formatting_functions>")
}
suppressPackageStartupMessages({
	library(SingleCellExperiment)
	library(limma)
})
set.seed(123)
source(args[[3L]],local=TRUE)


# LOAD THE FIT, MODEL OPTIONS AND GENE ANNOTATIONS #

results <- readRDS(args[[1L]])
run <- results$DE$run
if (is.null(run$output_prefix) || is.null(run$annotation)) stop("Fit must record model options in results$DE$run.")
## Both model scripts use lmFit-voom_<model-type>-model_<output-prefix>.rda.
model_type <- sub("^lmFit-voom_(whole-tissue|domain-restricted)-model_.*$","\\1",basename(args[[1L]]))
if (!model_type %in% c("whole-tissue","domain-restricted")) stop("Cannot identify model type from fit filename.")
input <- new.env()
load(args[[2L]],envir=input)
se_pseudo <- input$se_pseudo
gene_data <- as.data.frame(rowData(se_pseudo))
stopifnot("gene_name" %in% colnames(gene_data),
          all(rownames(results) %in% rownames(gene_data)))


# DEFINE THE SAME SIX SEX-SPECIFIC DIAGNOSIS CONTRASTS FOR EITHER MODEL #

comparisons <- data.frame(
    sex=rep(c("F","M"),3),
    group=rep(c("NTC.MDD","NTC.BD","MDD.BD"),each=2),
    dx_reference=rep(c("NTC","NTC","MDD"),each=2),
    dx_comparison=rep(c("MDD","BD","BD"),each=2)
)
comparisons$coef <- paste(comparisons$sex,comparisons$group,sep="_")
if (model_type=="domain-restricted") {
    ## Future domain-restricted fits use interaction(dx, annotation, sex).
    annotation <- colData(se_pseudo)[[run$annotation]]
    if (is.null(annotation)) stop("Requested annotation is absent: ",run$annotation)
    annot_names <- levels(droplevels(as.factor(annotation)))
    comparisons <- do.call(rbind,lapply(annot_names,function(x) {
        tmp <- comparisons
        tmp$annotation <- x
        tmp$coef <- paste(x,tmp$coef,sep="_")
        tmp
    }))
}
## Whole-tissue group coefficients contain dx.sex; domain-restricted contain dx.annotation.sex.
annotation_part <- if (model_type=="domain-restricted") paste0(comparisons$annotation,".") else ""
comparisons$reference <- paste0("group",comparisons$dx_reference,".",annotation_part,comparisons$sex)
comparisons$comparison <- paste0("group",comparisons$dx_comparison,".",annotation_part,comparisons$sex)


# APPLY CONTRASTS AND SHARE MODERATION / TABLE FORMATTING #

eb <- eBayes(groupContrasts(results,comparisons),trend=TRUE,robust=TRUE)

## F statistics: joint diagnosis contrasts, across all domains for the restricted model.
eb.f <- getTopTable(eb,.coef="all",gene_data=gene_data)
eb.f$F_design <- if (model_type=="whole-tissue") "~ 0 + dx*sex" else "~ 0 + dx*sex*annotation"
if (model_type=="domain-restricted") eb.f$annotation <- "all"

## Moderated t statistics: BH across all genes and all selected contrasts/domains.
sex.res <- sexTopTable(eb,comparisons,gene_data)
sex.res$adj.P.Val <- p.adjust(sex.res$P.Value,method="BH")


# SAVE BOTH RESULT TABLES WITH THE SAME MODEL-SPECIFIC PREFIX #

output_prefix <- paste0(model_type,"-model_",run$output_prefix)
write.csv(eb.f,paste0(output_prefix,"_F-test.csv"),row.names=FALSE)
write.csv(sex.res,paste0(output_prefix,"_moderated-t-test.csv"),row.names=FALSE)
cat("\nFormatted",model_type,"model:",nrow(eb.f),"genes;",nrow(comparisons),"contrasts.\n")

cat("\nReproducibility information:\n\n")
print(sessioninfo::session_info(info = c("platform", "packages", "external")))
