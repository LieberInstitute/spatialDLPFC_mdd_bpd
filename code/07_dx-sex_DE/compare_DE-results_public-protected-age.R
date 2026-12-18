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

## Report aggregate age differences, without writing individual protected ages or design values.
comparison_text <- c(
    "Stage04 public versus protected age comparison",
    "",
    paste0("Protected results: ",protected_dir," (",protected_run,")"),
    paste0("Public results: ",public_dir," (",public_run,")"),
    "DEG calls require F-test adjusted P < 0.05 and t-test adjusted P < 0.05.",
    "Lost/gained calls are defined relative to the protected-covariate results.",
    "",
    "Prepared input checks:",capture.output(print(input.df,row.names=FALSE)),
    "",
    "Model-design columns that differ:",capture.output(print(filter(design.df,!identical),row.names=FALSE)),
    "",
    "DEG counts (unique genes versus gene/contrast calls):",capture.output(print(summary.df,row.names=FALSE)),
    "",
    "Changed F-test calls:",capture.output(print(f.changed,row.names=FALSE)),
    "",
    "Changed joint DEG calls:",capture.output(print(deg.changed,row.names=FALSE)),
    "",
    "Statistic agreement:",capture.output(print(stat.df,row.names=FALSE)),
    "",
    "Rounding check: R uses ties-to-even; a public one-decimal age may differ from round(protected_age,1) at halfway ties.",
    "See the CSV files for complete numeric comparisons and per-contrast counts."
)
writeLines(comparison_text,file.path(output_dir,"comparison.txt"))
print(summary.df)
cat("\nComparison tables saved to:",output_dir,"\n")

cat("\nReproducibility information:\n\n")
print(sessionInfo())
