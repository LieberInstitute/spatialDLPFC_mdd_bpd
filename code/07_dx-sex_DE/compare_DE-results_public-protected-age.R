args <- commandArgs(trailingOnly=TRUE)
if (!length(args) %in% 3:5) {
    stop("Usage: Rscript compare_DE-results_public-protected-age.R <protected_stage04_dir> <public_stage04_dir> <output_dir> [protected_run] [public_run]")
}
protected_dir <- args[[1L]]
public_dir <- args[[2L]]
output_dir <- args[[3L]]
protected_run <- if (length(args)>=4L) args[[4L]] else "historical-reproduction"
public_run <- if (length(args)>=5L) args[[5L]] else "age-decimal-sensitivity"

suppressPackageStartupMessages({
    library(SingleCellExperiment)
    library(dplyr)
})

## Load each object separately so the shared se_pseudo name is not overwritten.
loadPseudobulk <- function(file) {
    input <- new.env()
    load(file,envir=input)
    input$se_pseudo
}

compareStatistics <- function(x,y) {
    difference = abs(y-x)
    variable <- length(x)>1L && sd(x)>0 && sd(y)>0
    data.frame(pearson=if (variable) cor(x,y) else NA_real_,
               spearman=if (variable) cor(x,y,method="spearman") else NA_real_,
               max_abs_difference=max(difference),median_abs_difference=median(difference),
               p95_abs_difference=unname(quantile(difference,.95)))
}

inputList <- list()
designList <- list()
summaryList <- list()
statList <- list()
fChangeList <- list()
degChangeList <- list()
contrastList <- list()

for (annotation in c("sp","ct")) {

    # COMPARE PREPARED PSEUDOBULK OBJECTS AND AGE VALUES #

    cat("\nCompare prepared domain-",annotation," inputs\n",sep="")
    protected_prefix <- paste0(protected_run,"_mbv-",annotation)
    public_prefix <- paste0(public_run,"_mbv-",annotation)
    se.protected <- loadPseudobulk(file.path(protected_dir,"DE-input",paste0(protected_prefix,"_prepared.Rdata")))
    se.public <- loadPseudobulk(file.path(public_dir,"DE-input",paste0(public_prefix,"_prepared.Rdata")))
    stopifnot(all(c("sample_id","nobs","pc3","age") %in% colnames(colData(se.protected))),
              all(c("sample_id","nobs","pc3","age") %in% colnames(colData(se.public))),
              setequal(rownames(se.protected),rownames(se.public)),
              setequal(colnames(se.protected),colnames(se.public)))
    se.public <- se.public[match(rownames(se.protected),rownames(se.public)),
                           match(colnames(se.protected),colnames(se.public))]

    ## Compare ages once per sample rather than repeatedly for each domain.
    keep.samples <- !duplicated(se.protected$sample_id)
    age.protected <- se.protected$age[keep.samples]
    age.public <- se.public$age[keep.samples]
    round.different <- abs(age.public-round(age.protected,1))>1e-10
    inputList[[annotation]] <- data.frame(
        annotation=annotation,n_genes=nrow(se.protected),n_pseudobulks=ncol(se.protected),n_samples=sum(keep.samples),
        counts_identical=identical(counts(se.protected),counts(se.public)),
        logcounts_identical=identical(logcounts(se.protected),logcounts(se.public)),
        sample_ids_identical=identical(se.protected$sample_id,se.public$sample_id),
        nobs_identical=identical(se.protected$nobs,se.public$nobs),
        pc3_identical=identical(se.protected$pc3,se.public$pc3),
        age_different_samples=sum(abs(age.public-age.protected)>1e-10),
        max_age_difference=max(abs(age.public-age.protected)),
        public_age_has_one_decimal=all(abs(age.public*10-round(age.public*10))<1e-10),
        public_age_equals_R_round=all(!round.different),
        n_R_round_differences=sum(round.different),
        R_round_differences_are_ties=all(abs(abs(age.public[round.different]-age.protected[round.different])-.05)<1e-10),
        protected_age_source=unname(metadata(se.protected)$DE$covariate_sources["age"]),
        public_age_source=unname(metadata(se.public)$DE$covariate_sources["age"])
    )
    rm(se.protected,se.public)
    invisible(gc())

    for (model_type in c("whole-tissue","domain-restricted")) {
        cat("\nCompare ",model_type," / domain-",annotation,"\n",sep="")
        id <- paste(model_type,annotation,sep="_")
        protected_model <- paste0(model_type,"-model_",protected_prefix)
        public_model <- paste0(model_type,"-model_",public_prefix)

        # COMPARE THE MODEL DESIGNS #

        fit.protected <- readRDS(file.path(protected_dir,"fitted-models",paste0("lmFit-voom_",protected_model,".rda")))
        fit.public <- readRDS(file.path(public_dir,"fitted-models",paste0("lmFit-voom_",public_model,".rda")))
        stopifnot(setequal(rownames(fit.protected$design),rownames(fit.public$design)),
                  setequal(colnames(fit.protected$design),colnames(fit.public$design)))
        design.public <- fit.public$design[match(rownames(fit.protected$design),rownames(fit.public$design)),
                                          match(colnames(fit.protected$design),colnames(fit.public$design)),drop=FALSE]
        designList[[id]] <- bind_rows(lapply(colnames(fit.protected$design),function(column) {
            data.frame(model=model_type,annotation=annotation,column=column,
                       identical=identical(fit.protected$design[,column],design.public[,column]),
                       max_abs_difference=max(abs(fit.protected$design[,column]-design.public[,column])))
        }))

        # ALIGN THE F-TEST AND T-TEST RESULTS BY GENE AND CONTRAST #

        f.protected <- read.csv(file.path(protected_dir,"DE-results",paste0(protected_model,"_F-test.csv")),check.names=FALSE)
        f.public <- read.csv(file.path(public_dir,"DE-results",paste0(public_model,"_F-test.csv")),check.names=FALSE)
        stopifnot(!anyDuplicated(f.protected$gene_id),!anyDuplicated(f.public$gene_id),
                  setequal(f.protected$gene_id,f.public$gene_id))
        f.public <- f.public[match(f.protected$gene_id,f.public$gene_id),,drop=FALSE]

        t.protected <- read.csv(file.path(protected_dir,"DE-results",paste0(protected_model,"_moderated-t-test.csv")),check.names=FALSE)
        t.public <- read.csv(file.path(public_dir,"DE-results",paste0(public_model,"_moderated-t-test.csv")),check.names=FALSE)
        protected_keys <- paste(t.protected$gene_id,t.protected$coef,sep="|")
        public_keys <- paste(t.public$gene_id,t.public$coef,sep="|")
        stopifnot(!anyDuplicated(protected_keys),!anyDuplicated(public_keys),setequal(protected_keys,public_keys))
        t.public <- t.public[match(protected_keys,public_keys),,drop=FALSE]
        stopifnot(identical(f.protected$gene_name,f.public$gene_name),
                  identical(t.protected$gene_name,t.public$gene_name),
                  all(t.protected$gene_id %in% f.protected$gene_id))

        # COMPARE F-SIGNIFICANT GENES AND JOINT F/T DEG CALLS #

        f.sig.protected <- f.protected$adj.P.Val<.05
        f.sig.public <- f.public$adj.P.Val<.05
        t.sig.protected <- t.protected$adj.P.Val<.05
        t.sig.public <- t.public$adj.P.Val<.05
        fdr.protected <- f.protected$adj.P.Val[match(t.protected$gene_id,f.protected$gene_id)]
        fdr.public <- f.public$adj.P.Val[match(t.public$gene_id,f.public$gene_id)]
        deg.protected <- t.sig.protected & fdr.protected<.05
        deg.public <- t.sig.public & fdr.public<.05
        shared <- deg.protected & deg.public
        genes.protected <- unique(t.protected$gene_id[deg.protected])
        genes.public <- unique(t.public$gene_id[deg.public])

        ## Verify that the saved DEG summaries agree with the full result tables.
        d.protected <- read.csv(file.path(protected_dir,"DEG-summary",paste0(protected_model,"_degs-F-test-t-test.csv")),check.names=FALSE)
        d.public <- read.csv(file.path(public_dir,"DEG-summary",paste0(public_model,"_degs-F-test-t-test.csv")),check.names=FALSE)
        stopifnot(setequal(d.protected$gene_id,f.protected$gene_id[f.sig.protected]),
                  setequal(d.public$gene_id,f.public$gene_id[f.sig.public]),
                  setequal(d.protected$gene_id[d.protected$n_ttest_sig>0],genes.protected),
                  setequal(d.public$gene_id[d.public$n_ttest_sig>0],genes.public))

        summaryList[[id]] <- data.frame(
            model=model_type,annotation=annotation,genes_tested=nrow(f.protected),gene_contrast_pairs=nrow(t.protected),
            f_sig_protected=sum(f.sig.protected),f_sig_public=sum(f.sig.public),f_sig_shared=sum(f.sig.protected & f.sig.public),
            f_lost=sum(f.sig.protected & !f.sig.public),f_gained=sum(!f.sig.protected & f.sig.public),
            t_sig_protected=sum(t.sig.protected),t_sig_public=sum(t.sig.public),
            t_lost=sum(t.sig.protected & !t.sig.public),t_gained=sum(!t.sig.protected & t.sig.public),
            deg_pairs_protected=sum(deg.protected),deg_pairs_public=sum(deg.public),deg_pairs_shared=sum(shared),
            deg_pairs_lost=sum(deg.protected & !deg.public),deg_pairs_gained=sum(!deg.protected & deg.public),
            deg_genes_protected=length(genes.protected),deg_genes_public=length(genes.public),
            deg_genes_shared=length(intersect(genes.protected,genes.public)),
            deg_genes_lost=length(setdiff(genes.protected,genes.public)),deg_genes_gained=length(setdiff(genes.public,genes.protected)),
            shared_deg_pair_direction_changes=sum(sign(t.protected$logFC[shared])!=sign(t.public$logFC[shared])),
            all_pair_direction_changes=sum(sign(t.protected$logFC)!=sign(t.public$logFC)),
            correlation_protected=fit.protected$DE$correlation,correlation_public=fit.public$DE$correlation
        )

        # COMPARE STATISTICS AND RECORD EACH CHANGED CALL #

        statList[[paste0(id,"_F")]] <- bind_rows(lapply(c("F","P.Value","adj.P.Val"),function(statistic) {
            data.frame(model=model_type,annotation=annotation,table="F",statistic=statistic,
                       compareStatistics(f.protected[[statistic]],f.public[[statistic]]))
        }))
        statList[[paste0(id,"_t")]] <- bind_rows(lapply(c("logFC","t","P.Value","adj.P.Val"),function(statistic) {
            data.frame(model=model_type,annotation=annotation,table="t",statistic=statistic,
                       compareStatistics(t.protected[[statistic]],t.public[[statistic]]))
        }))

        ## Subset the full dataframe first so zero changed calls still produce valid CSV headers.
        fChangeList[[id]] <- data.frame(
            gene_id=f.protected$gene_id,gene_name=f.protected$gene_name,
            F_protected=f.protected$F,F_public=f.public$F,
            fdr_protected=f.protected$adj.P.Val,fdr_public=f.public$adj.P.Val,
            status=ifelse(f.sig.protected,"lost_with_public","gained_with_public")
        ) %>%
            filter(f.sig.protected!=f.sig.public) %>% mutate(model=model_type,annotation=annotation,.before=1)
        degChangeList[[id]] <- data.frame(
            gene_id=t.protected$gene_id,gene_name=t.protected$gene_name,contrast=t.protected$coef,
            logFC_protected=t.protected$logFC,logFC_public=t.public$logFC,
            t_fdr_protected=t.protected$adj.P.Val,t_fdr_public=t.public$adj.P.Val,
            f_fdr_protected=fdr.protected,f_fdr_public=fdr.public,
            status=ifelse(deg.protected,"lost_with_public","gained_with_public")
        ) %>%
            filter(deg.protected!=deg.public) %>% mutate(model=model_type,annotation=annotation,.before=1)

        contrastList[[id]] <- bind_rows(lapply(unique(t.protected$coef),function(comparison) {
            keep <- t.protected$coef==comparison
            data.frame(model=model_type,annotation=annotation,contrast=comparison,
                       protected=sum(deg.protected[keep]),public=sum(deg.public[keep]),
                       shared=sum(shared[keep]),lost=sum(deg.protected[keep] & !deg.public[keep]),
                       gained=sum(!deg.protected[keep] & deg.public[keep]))
        }))
        rm(f.protected,f.public,t.protected,t.public,fit.protected,fit.public,d.protected,d.public)
        invisible(gc())
    }
}


# SAVE COMPARISON TABLES AND A READABLE SUMMARY #

if (!dir.exists(output_dir)) dir.create(output_dir,recursive=TRUE)
input.df <- as.data.frame(bind_rows(inputList))
design.df <- as.data.frame(bind_rows(designList))
summary.df <- as.data.frame(bind_rows(summaryList))
stat.df <- as.data.frame(bind_rows(statList))
f.changed <- as.data.frame(bind_rows(fChangeList))
deg.changed <- as.data.frame(bind_rows(degChangeList))
contrast.df <- as.data.frame(bind_rows(contrastList))
write.csv(input.df,file.path(output_dir,"input_checks.csv"),row.names=FALSE)
write.csv(design.df,file.path(output_dir,"design_checks.csv"),row.names=FALSE)
write.csv(summary.df,file.path(output_dir,"summary.csv"),row.names=FALSE)
write.csv(stat.df,file.path(output_dir,"statistic_agreement.csv"),row.names=FALSE)
write.csv(f.changed,file.path(output_dir,"changed_F-test_calls.csv"),row.names=FALSE)
write.csv(deg.changed,file.path(output_dir,"changed_DEG_calls.csv"),row.names=FALSE)
write.csv(contrast.df,file.path(output_dir,"per_contrast_counts.csv"),row.names=FALSE)

# SUMMARIZE REPRODUCIBILITY IN PLAIN LANGUAGE #

format_count <- function(x) format(x,big.mark=",",scientific=FALSE,trim=TRUE)
format_pair <- function(x,y) paste(format_count(x),"->",format_count(y))
count_text <- function(x,noun) paste(format_count(x),ifelse(x==1,noun,paste0(noun,"s")))
wrap_text <- function(x) unlist(lapply(x,strwrap,width=110))
model_labels <- c("whole-tissue"="Whole-tissue","domain-restricted"="Domain-restricted")

## Keep the overview compact; detailed statistics remain in the accompanying CSVs.
summary.df <- arrange(summary.df,match(model,c("whole-tissue","domain-restricted")),match(annotation,c("sp","ct")))
overview.df <- data.frame(
    Model=unname(model_labels[summary.df$model]),Annotation=paste0("Domain-",toupper(summary.df$annotation)),
    "F-significant genes"=format_pair(summary.df$f_sig_protected,summary.df$f_sig_public),
    "Unique DEG genes"=format_pair(summary.df$deg_genes_protected,summary.df$deg_genes_public),
    "DEG contrast calls"=format_pair(summary.df$deg_pairs_protected,summary.df$deg_pairs_public),check.names=FALSE
)
old_width <- getOption("width")
options(width=160)
overview_text <- capture.output(print(overview.df,row.names=FALSE,right=FALSE))

same_calls <- summary.df$deg_pairs_lost==0 & summary.df$deg_pairs_gained==0
result_text <- paste0("Public covariates reproduce exactly the same joint DEG calls in ",sum(same_calls),
                      " of ",nrow(summary.df)," model/annotation comparisons.")
if (all(same_calls)) {
    result_text <- c(result_text,"No joint DEG calls are lost or gained.")
} else {
    result_text <- c(result_text,unlist(lapply(which(!same_calls),function(i) {
        x <- summary.df[i,]
        text <- paste0(model_labels[[x$model]]," / domain-",toupper(x$annotation),": public results lose ",
                       count_text(x$deg_genes_lost,"unique DEG gene")," and ",count_text(x$deg_pairs_lost,"contrast-level DEG call"),
                       "; they gain ",count_text(x$deg_genes_gained,"unique DEG gene")," and ",
                       count_text(x$deg_pairs_gained,"contrast-level DEG call"),".")
        if (x$deg_pairs_protected>0) text <- c(text,paste0(
            "Public results retain ",format_count(x$deg_genes_shared)," of ",format_count(x$deg_genes_protected),
            " protected-reference DEG genes (",sprintf("%.2f",100*x$deg_genes_shared/x$deg_genes_protected),"%) and ",
            format_count(x$deg_pairs_shared)," of ",format_count(x$deg_pairs_protected)," DEG calls (",
            sprintf("%.2f",100*x$deg_pairs_shared/x$deg_pairs_protected),"%)."))
        text
    })))
}
shared_calls <- sum(summary.df$deg_pairs_shared)
direction_changes <- sum(summary.df$shared_deg_pair_direction_changes)
if (shared_calls>0) result_text <- c(result_text,if (direction_changes==0) {
    "All DEG calls significant in both analyses retain the same effect direction."
} else paste0(format_count(direction_changes)," shared DEG calls change effect direction."))

## Explain threshold crossings instead of printing wide result dataframes.
if (!nrow(f.changed)) {
    threshold_text <- "The F-significant gene sets are identical in all comparisons."
} else {
    f.groups <- f.changed %>%
        group_by(model,annotation,status,fdr_protected,fdr_public) %>%
        summarise(genes=paste(gene_name,collapse=", "),.groups="drop")
    threshold_text <- unlist(lapply(seq_len(nrow(f.groups)),function(i) {
        x <- f.groups[i,]
        paste0(model_labels[[x$model]]," / domain-",toupper(x$annotation),": F-test significance is ",
               if (x$status=="lost_with_public") "lost" else "gained", " for ",x$genes,
               ". F-test FDR changes from ",sprintf("%.8f",x$fdr_protected)," to ",sprintf("%.8f",x$fdr_public),".")
    }))
    threshold_text <- c(threshold_text,"An F-test threshold crossing changes a joint DEG call only when the relevant t test is also significant.")
}
lost_calls <- filter(deg.changed,status=="lost_with_public")
if (nrow(lost_calls)) {
    f_gate_only <- lost_calls$f_fdr_public>=.05 & lost_calls$t_fdr_public<.05
    threshold_text <- c(threshold_text,paste0(format_count(sum(f_gate_only))," of the ",
        format_count(nrow(lost_calls))," lost DEG calls still have t-test FDR < .05 in the public results; ",
        "they are removed by the F-test eligibility criterion."))
}

## T-test-only significance is distinct from the joint F/t DEG definition.
t.changed <- filter(summary.df,t_lost>0 | t_gained>0)
if (nrow(t.changed)) threshold_text <- c(threshold_text,unlist(lapply(seq_len(nrow(t.changed)),function(i) {
    x <- t.changed[i,]
    paste0("Before applying F-test eligibility, ",model_labels[[x$model]]," / domain-",toupper(x$annotation),
           " has ",format_pair(x$t_sig_protected,x$t_sig_public)," significant t-test calls (",
           format_count(x$t_lost)," lost, ",format_count(x$t_gained)," gained). The overview reports joint DEG calls.")
})))

agreement <- filter(stat.df,statistic %in% c("F","t","logFC"))
correlations <- agreement$pearson[is.finite(agreement$pearson)]
statistic_text <- c(
    if (length(correlations)) paste0("Pearson correlations across F statistics, t statistics, and logFC range from ",
        sprintf("%.9f",min(correlations))," to ",sprintf("%.9f",max(correlations)),".") else
        "Pearson correlations are undefined because the compared statistics have no variation.",
    paste0("The largest absolute logFC difference is ",
           sprintf("%.6f",max(stat.df$max_abs_difference[stat.df$statistic=="logFC"])),"."),
    "Effect-direction agreement above refers to shared significant DEG calls. Sign changes among other tested pairs are recorded in summary.csv."
)

check_columns <- c("counts_identical","logcounts_identical","sample_ids_identical","nobs_identical","pc3_identical")
check_labels <- c("counts","logcounts","sample IDs","nobs","PC3")
input_text <- unlist(lapply(seq_len(nrow(input.df)),function(i) {
    x <- input.df[i,]
    different <- !as.logical(x[,check_columns])
    c(paste0("Domain-",toupper(x$annotation),": ",format_count(x$n_samples)," samples, ",
        format_count(x$n_pseudobulks)," pseudobulks, and ",format_count(x$n_genes)," genes. ",
        if (!any(different)) "Counts, logcounts, sample IDs, nobs, and PC3 match exactly." else
            paste0("Checks that differ: ",paste(check_labels[different],collapse=", "),".")),
      paste0("Age differs for ",format_count(x$age_different_samples)," samples, by at most ",
             sprintf("%.4f",x$max_age_difference)," years. ",
             if (x$public_age_has_one_decimal) "Public ages have one-decimal precision." else
                 "Public ages are not all stored at one-decimal precision."),
      if (x$n_R_round_differences>0) paste0("Public ages differing from R round(protected_age, 1): ",format_count(x$n_R_round_differences),". ",
          if (x$R_round_differences_are_ties) "All are halfway-rounding ties; they reflect rounding conventions." else
              "These differences are not all explained by halfway-rounding ties.")
    )
}))
changed_columns <- unique(design.df$column[!design.df$identical])
input_text <- c(input_text,if (!length(changed_columns)) "All model-design columns match exactly." else
    if (identical(changed_columns,"age")) "Age is the only model-design column that differs." else
        paste0("Model-design columns that differ: ",paste(changed_columns,collapse=", "),
               ". Differences cannot be attributed solely to age precision."))

comparison_text <- c(
    "Stage04: reproducibility with publicly available age covariates",
    "",
    "Main finding",
    "------------",
    wrap_text(result_text),
    "",
    "Reference and interpretation",
    "----------------------------",
    wrap_text(c(
        "Lost/gained calls are defined relative to the protected-covariate results.",
        "The protected-covariate results were used in Thompson et al. (2026), bioRxiv preprint version 1, and are the results available in the supplementary material of that manuscript.",
        "https://www.biorxiv.org/content/10.64898/2026.10.22.761067v1",
        "Both analyses request PC3, nobs (historical nspots), and age. A DEG requires F-test FDR < .05 and moderated t-test FDR < .05.",
        "A unique DEG gene is counted once per model/annotation analysis. A DEG contrast call additionally identifies its sex/diagnosis comparison and, for the domain-restricted model, its domain."
    )),
    "",
    "Counts: protected -> public",
    "--------------------------",
    overview_text,
    "",
    "What changed at the significance threshold?",
    "------------------------------------------",
    wrap_text(threshold_text),
    "",
    "How similar are the numerical estimates?",
    "---------------------------------------",
    wrap_text(statistic_text),
    "",
    "Were the inputs otherwise the same?",
    "----------------------------------",
    wrap_text(input_text),
    "",
    "Sources and detailed outputs",
    "----------------------------",
    paste0("Protected results: ",protected_dir," (",protected_run,")"),
    paste0("Public results: ",public_dir," (",public_run,")"),
    "",
    "summary.csv: complete counts, including t-test-only and direction changes.",
    "changed_F-test_calls.csv: every gene crossing the F-test FDR threshold.",
    "changed_DEG_calls.csv: every lost/gained joint DEG call, with FDRs and logFCs.",
    "statistic_agreement.csv: Pearson/Spearman correlations and numerical differences.",
    "input_checks.csv and design_checks.csv: the input/model checks summarized above.",
    "per_contrast_counts.csv: protected/public DEG counts for each contrast.",
    "",
    "Individual protected ages and model-design values are not included in these outputs."
)
writeLines(comparison_text,file.path(output_dir,"comparison.txt"))
cat(paste(comparison_text,collapse="\n"),"\n")
cat("\nComparison report saved to:",file.path(output_dir,"comparison.txt"),"\n")
options(width=old_width)

cat("\nReproducibility information:\n\n")
print(sessionInfo())
