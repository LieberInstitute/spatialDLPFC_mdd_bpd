args <- commandArgs(trailingOnly=TRUE)
if (length(args)!=5L) {
    stop("Usage: Rscript 03_format-DE_results.R <model_fit> <prepared_pseudobulk> <formatting_functions> <output_dir> <expression_summary>")
}
suppressPackageStartupMessages({
	library(SingleCellExperiment)
	library(limma)
    library(dplyr)
})
set.seed(123)
source(args[[3L]],local=TRUE)
results_dir <- file.path(args[[4L]],"DE-results")
summary_dir <- file.path(args[[4L]],"DEG-summary")
if (!dir.exists(results_dir)) dir.create(results_dir,recursive=TRUE)
if (!dir.exists(summary_dir)) dir.create(summary_dir,recursive=TRUE)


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
    sex=rep(c("F","M"),each=3),
    group=rep(c("NTC.MDD","NTC.BD","MDD.BD"),2),
    dx_reference=rep(c("NTC","NTC","MDD"),2),
    dx_comparison=rep(c("MDD","BD","BD"),2)
)
comparisons$coef <- paste(comparisons$sex,comparisons$group,sep="_")
#### Repeat under name 'sex.group' to survive domain-restricted replacement of coef
comparisons$sex.group <- paste(comparisons$sex,comparisons$group,sep="_")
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

## Moderated t statistics: BH across all genes and all selected contrasts/domains.
sex.res <- sexTopTable(eb,comparisons,gene_data)
sex.res$adj.P.Val <- p.adjust(sex.res$P.Value,method="BH")


# SAVE BOTH RESULT TABLES WITH THE SAME MODEL-SPECIFIC PREFIX #

output_prefix <- paste0(model_type,"-model_",run$output_prefix)
write.csv(eb.f,file.path(results_dir,paste0(output_prefix,"_F-test.csv")),row.names=FALSE)
write.csv(sex.res,file.path(results_dir,paste0(output_prefix,"_moderated-t-test.csv")),row.names=FALSE)
cat("\nFormatted",model_type,"model:",nrow(eb.f),"genes;",nrow(comparisons),"contrasts.\n")


# SAVE DEG RESULTS DATAFRAME #

#### DEG definition: F-test adj p<.05 & t-test adj p<.05
f_sig = filter(eb.f, adj.P.Val<.05)

# ADD SPOT-LEVEL DETECTION PROPORTIONS FOR THE RELEVANT CT #

summary_input <- new.env()
load(args[[5L]],envir=summary_input)
se_summ <- summary_input$se_summ
stopifnot("domain_ct" %in% colnames(colData(se_summ)),
          "logcounts.prop.detected" %in% assayNames(se_summ),
          !anyDuplicated(rownames(se_summ)),all(f_sig$gene_id %in% rownames(se_summ)))
if (model_type=="whole-tissue") {
    ## Use the existing Stage02 CT summary: one aggregated proportion for this CT.
    ct_index <- which(as.character(se_summ$domain_ct)==run$domain_ct)
    if (length(ct_index)!=1L) stop("Expected one whole-CT summary column for ",run$domain_ct)
    f_sig$prop.spots.detected <- round(as.numeric(assay(se_summ,"logcounts.prop.detected")[f_sig$gene_id,ct_index]),3)
} else {
    stopifnot("domain_sp" %in% colnames(colData(se_summ)))
    ct_index <- which(as.character(se_summ$domain_ct)==run$domain_ct)
    summary_domains <- as.character(se_summ$domain_sp[ct_index])
    if (anyDuplicated(summary_domains) || !all(annot_names %in% summary_domains)) {
        stop("Missing or duplicated CT-by-SP expression summaries for ",run$domain_ct)
    }
    ct_index <- ct_index[match(annot_names,summary_domains)]
    tmp <- as.data.frame(round(assay(se_summ,"logcounts.prop.detected")[f_sig$gene_id,ct_index,drop=FALSE],3))
    colnames(tmp) <- paste0("prop.spots.detected_",annot_names)
    f_sig <- cbind(f_sig,tmp)
}

## t test
t_sig_pvt = filter(sex.res, gene_id %in% f_sig$gene_id) %>%
  group_by(gene_id, gene_name) %>% mutate(n_ttest_sig=sum(adj.P.Val<.05)) %>%
  ungroup() %>%
  mutate(t_sig= cut(adj.P.Val, breaks=c(0,.0001, .01, .05, 1),
        labels=c("padj<.0001","padj<.01","padj<.05","NS"),
        right=FALSE, include.lowest=TRUE)) %>%
  select(AveExpr, n_ttest_sig, t_sig, gene_id, gene_name, coef) %>%
  tidyr::pivot_wider(names_from="coef", values_from="t_sig")

if(model_type=="whole-tissue") {
    deg.df = left_join(f_sig, t_sig_pvt, by=c("AveExpr","gene_id","gene_name"), suffix=c("_coef","_ttest"))
}

if(model_type=="domain-restricted") {
    sig.by.annot = filter(sex.res, gene_id %in% f_sig$gene_id) %>%
        group_by(gene_id, gene_name, annotation) %>% summarise(n_ttest_sig=sum(adj.P.Val<.05),.groups="drop") %>%
        tidyr::pivot_wider(names_from="annotation", names_prefix="n_ttest_sig_", values_from="n_ttest_sig")
    sig.by.group = filter(sex.res, gene_id %in% f_sig$gene_id) %>%
        mutate(sex.group=factor(paste(sex, group, sep="_"), levels=unique(comparisons$sex.group))) %>%
        group_by(gene_id, gene_name, sex.group) %>% summarise(n_ttest_sig=sum(adj.P.Val<.05),.groups="drop") %>%
        tidyr::pivot_wider(names_from="sex.group", names_prefix="n_ttest_sig_", values_from="n_ttest_sig")

    t_sig_pvt2 = left_join(t_sig_pvt, sig.by.annot, by=c("gene_id","gene_name")) %>%
        left_join(sig.by.group, by=c("gene_id","gene_name"))
    t_sig_pvt2 = t_sig_pvt2[,c("AveExpr","gene_id","gene_name","n_ttest_sig",
                                     setdiff(colnames(sig.by.annot),c("gene_id","gene_name")),
                                     setdiff(colnames(sig.by.group),c("gene_id","gene_name")),
                                     setdiff(colnames(t_sig_pvt),c("AveExpr","gene_id","gene_name","n_ttest_sig")))]

    deg.df = left_join(f_sig, t_sig_pvt2, by=c("AveExpr","gene_id","gene_name"), suffix=c("_coef","_ttest"))
}

write.csv(deg.df,file=file.path(summary_dir,paste0(output_prefix,"_degs-F-test-t-test.csv")),row.names=FALSE)

cat("\nReproducibility information:\n\n")
print(sessioninfo::session_info(info = c("platform", "packages", "external")))
