args <- commandArgs(trailingOnly=TRUE)
if (!length(args) %in% 2:5) {
    stop("Usage: Rscript compare_DE-results_n119-n109.R <n119_stage04_dir> <output_dir> [n109_stage04_dir] [n119_run] [n109_run]")
}
n119_dir <- args[[1L]]
output_dir <- args[[2L]]
n109_dir <- if (length(args)>=3L) args[[3L]] else n119_dir
n119_run <- if (length(args)>=4L) args[[4L]] else "historical-reproduction"
n109_run <- if (length(args)>=5L) args[[5L]] else "n109-sensitivity"

suppressPackageStartupMessages({
    library(SingleCellExperiment)
    library(dplyr)
})

loadPseudobulk <- function(file) {
    input <- new.env()
    load(file,envir=input)
    if (is.null(input$se_pseudo)) stop("Missing se_pseudo in ",file)
    input$se_pseudo
}
compareStatistics <- function(x,y) {
    keep <- is.finite(x) & is.finite(y)
    x <- x[keep]; y <- y[keep]
    variable <- length(x)>1L && sd(x)>0 && sd(y)>0
    difference <- abs(y-x)
    data.frame(n_pairs=length(x),n_nonfinite=sum(!keep),
        pearson=if (variable) cor(x,y) else NA_real_,
        spearman=if (variable) cor(x,y,method="spearman") else NA_real_,
        max_abs_difference=if (length(x)) max(difference) else NA_real_,
        median_abs_difference=if (length(x)) median(difference) else NA_real_,
        p95_abs_difference=if (length(x)) unname(quantile(difference,.95)) else NA_real_)
}
countCalls <- function(x,y) {
    shared <- x & y
    data.frame(n119=sum(x),n109=sum(y),shared=sum(shared),lost=sum(x & !y),gained=sum(!x & y),
        retention=if (sum(x)) sum(shared)/sum(x) else NA_real_,
        jaccard=if (sum(x | y)) sum(shared)/sum(x | y) else NA_real_)
}

inputList <- donorList <- designList <- summaryList <- statList <- list()
fChangeList <- degChangeList <- effectList <- contrastList <- list()
for (annotation in c("sp","ct")) {
    cat("\nCompare domain-",annotation," inputs\n",sep="")
    prefix119 <- paste0(n119_run,"_mbv-",annotation)
    prefix109 <- paste0(n109_run,"_mbv-",annotation)
    se119 <- loadPseudobulk(file.path(n119_dir,"DE-input",paste0(prefix119,"_prepared.Rdata")))
    se109 <- loadPseudobulk(file.path(n109_dir,"DE-input",paste0(prefix109,"_prepared.Rdata")))
    stopifnot(!anyDuplicated(rownames(se119)),!anyDuplicated(rownames(se109)),
        !anyDuplicated(colnames(se119)),!anyDuplicated(colnames(se109)),
        setequal(rownames(se119),rownames(se109)),all(colnames(se109) %in% colnames(se119)),
        all(c("sample_id","brnum","nobs","pc3","age") %in% colnames(colData(se119))),
        all(c("sample_id","brnum","nobs","pc3","age") %in% colnames(colData(se109))))
    ## Align the full-data object to the retained genes and pseudobulk groups.
    retained <- se119[match(rownames(se109),rownames(se119)),match(colnames(se109),colnames(se119))]
    info119 <- metadata(se119)$DE
    info109 <- metadata(se109)$DE
    inputList[[annotation]] <- data.frame(annotation=annotation,n_genes=nrow(se109),
        n119_donors=length(unique(se119$brnum)),n109_donors=length(unique(se109$brnum)),
        n119_samples=length(unique(se119$sample_id)),n109_samples=length(unique(se109$sample_id)),
        n119_pseudobulks=ncol(se119),n109_pseudobulks=ncol(se109),
        retained_counts_identical=identical(as.matrix(counts(retained)),as.matrix(counts(se109))),
        retained_logcounts_identical=identical(as.matrix(logcounts(retained)),as.matrix(logcounts(se109))),
        retained_nobs_identical=identical(retained$nobs,se109$nobs),
        retained_pc3_identical=identical(retained$pc3,se109$pc3),
        retained_age_identical=identical(retained$age,se109$age),
        covariates_identical=setequal(info119$covariates,info109$covariates),
        covariate_sources_identical=identical(info119$covariate_sources,info109$covariate_sources),
        n119_gene_input=if (is.null(info119$DE_gene_input)) NA_character_ else info119$DE_gene_input,
        n109_gene_input=if (is.null(info109$DE_gene_input)) NA_character_ else info109$DE_gene_input)
    removed <- setdiff(unique(as.character(se119$brnum)),unique(as.character(se109$brnum)))
    donorList[[annotation]] <- data.frame(annotation=rep(annotation,length(removed)),brnum=removed)
    rm(se119,se109,retained); invisible(gc())

    for (model_type in c("whole-tissue","domain-restricted")) {
        cat("\nCompare ",model_type," / domain-",annotation,"\n",sep="")
        id <- paste(model_type,annotation,sep="_")
        model119 <- paste0(model_type,"-model_",prefix119)
        model109 <- paste0(model_type,"-model_",prefix109)
        fit119 <- readRDS(file.path(n119_dir,"fitted-models",paste0("lmFit-voom_",model119,".rda")))
        fit109 <- readRDS(file.path(n109_dir,"fitted-models",paste0("lmFit-voom_",model109,".rda")))
        stopifnot(!anyDuplicated(rownames(fit119$design)),!anyDuplicated(rownames(fit109$design)),
            all(rownames(fit109$design) %in% rownames(fit119$design)),
            setequal(colnames(fit119$design),colnames(fit109$design)))
        design119 <- fit119$design[match(rownames(fit109$design),rownames(fit119$design)),
                                  match(colnames(fit109$design),colnames(fit119$design)),drop=FALSE]
        designList[[id]] <- bind_rows(lapply(colnames(design119),function(column) {
            data.frame(model=model_type,annotation=annotation,column=column,
                identical=identical(design119[,column],fit109$design[,column]),
                max_abs_difference=max(abs(design119[,column]-fit109$design[,column])))
        }))
        f119 <- read.csv(file.path(n119_dir,"DE-results",paste0(model119,"_F-test.csv")),check.names=FALSE)
        f109 <- read.csv(file.path(n109_dir,"DE-results",paste0(model109,"_F-test.csv")),check.names=FALSE)
        t119 <- read.csv(file.path(n119_dir,"DE-results",paste0(model119,"_moderated-t-test.csv")),check.names=FALSE)
        t109 <- read.csv(file.path(n109_dir,"DE-results",paste0(model109,"_moderated-t-test.csv")),check.names=FALSE)
        stopifnot(!anyDuplicated(f119$gene_id),!anyDuplicated(f109$gene_id),setequal(f119$gene_id,f109$gene_id))
        f109 <- f109[match(f119$gene_id,f109$gene_id),,drop=FALSE]
        key119 <- paste(t119$gene_id,t119$coef,sep="|")
        key109 <- paste(t109$gene_id,t109$coef,sep="|")
        stopifnot(!anyDuplicated(key119),!anyDuplicated(key109),setequal(key119,key109),
            all(t119$gene_id %in% f119$gene_id))
        t109 <- t109[match(key119,key109),,drop=FALSE]
        for (df in list(f119,f109,t119,t109)) {
            if (anyNA(df$adj.P.Val) || any(!is.finite(df$adj.P.Val)) || any(df$adj.P.Val<0 | df$adj.P.Val>1)) {
                stop("Invalid adjusted p-values in ",id)
            }
        }
        stopifnot(identical(f119$gene_name,f109$gene_name),identical(t119$gene_name,t109$gene_name),
            all(is.finite(t119$logFC)),all(is.finite(t109$logFC)))
        fdr119 <- f119$adj.P.Val[match(t119$gene_id,f119$gene_id)]
        fdr109 <- f109$adj.P.Val[match(t109$gene_id,f109$gene_id)]
        fs119 <- f119$adj.P.Val<.05; fs109 <- f109$adj.P.Val<.05
        deg119 <- fdr119<.05 & t119$adj.P.Val<.05
        deg109 <- fdr109<.05 & t109$adj.P.Val<.05
        shared <- deg119 & deg109
        delta <- t109$logFC-t119$logFC
        ## Strict reversals require opposite nonzero signs; transitions to zero are separate.
        reversal <- t119$logFC*t109$logFC<0
        summaryList[[id]] <- data.frame(model=model_type,annotation=annotation,genes_tested=nrow(f119),
            f_sig_n119=sum(fs119),f_sig_n109=sum(fs109),f_lost=sum(fs119 & !fs109),f_gained=sum(!fs119 & fs109),
            deg_genes_n119=length(unique(t119$gene_id[deg119])),deg_genes_n109=length(unique(t109$gene_id[deg109])),
            deg_genes_shared=length(intersect(unique(t119$gene_id[deg119]),unique(t109$gene_id[deg109]))),
            deg_genes_lost=length(setdiff(unique(t119$gene_id[deg119]),unique(t109$gene_id[deg109]))),
            deg_genes_gained=length(setdiff(unique(t109$gene_id[deg109]),unique(t119$gene_id[deg119]))),
            deg_pairs_n119=sum(deg119),deg_pairs_n109=sum(deg109),deg_pairs_shared=sum(shared),
            deg_pairs_lost=sum(deg119 & !deg109),deg_pairs_gained=sum(!deg119 & deg109),
            n119_deg_retention=if (sum(deg119)) sum(shared)/sum(deg119) else NA_real_,
            reversals_all=sum(reversal),reversals_n119_degs=sum(reversal & deg119),reversals_shared_degs=sum(reversal & shared),
            correlation_n119=fit119$DE$correlation,correlation_n109=fit109$DE$correlation)
        fChangeList[[id]] <- data.frame(model=model_type,annotation=annotation,gene_id=f119$gene_id,
            gene_name=f119$gene_name,F_n119=f119$F,F_n109=f109$F,
            fdr_n119=f119$adj.P.Val,fdr_n109=f109$adj.P.Val,
            status=ifelse(fs119,"lost_with_n109","gained_with_n109")) %>% filter(fs119!=fs109)
        changes <- data.frame(model=model_type,annotation=annotation,gene_id=t119$gene_id,
            gene_name=t119$gene_name,contrast=t119$coef,
            domain=if ("annotation" %in% names(t119)) as.character(t119$annotation) else "whole-tissue",
            logFC_n119=t119$logFC,logFC_n109=t109$logFC,logFC_difference=delta,
            abs_logFC_difference=abs(delta),direction_reversal=reversal,
            f_fdr_n119=fdr119,f_fdr_n109=fdr109,t_fdr_n119=t119$adj.P.Val,t_fdr_n109=t109$adj.P.Val,
            deg_n119=deg119,deg_n109=deg109,
            status=ifelse(shared,"shared",ifelse(deg119,"lost_with_n109",ifelse(deg109,"gained_with_n109","neither"))))
        ## Retain every n119/n109 DEG pair, not only calls that cross a threshold.
        effectList[[id]] <- changes %>% filter(deg_n119 | deg_n109) %>% arrange(desc(abs_logFC_difference))
        degChangeList[[id]] <- changes %>% filter(deg_n119!=deg_n109) %>%
            mutate(f_threshold_crossed=(f_fdr_n119<.05)!=(f_fdr_n109<.05),
                   t_threshold_crossed=(t_fdr_n119<.05)!=(t_fdr_n109<.05))
        statList[[paste0(id,"_F")]] <- bind_rows(lapply(c("F","P.Value","adj.P.Val"),function(statistic) {
            data.frame(model=model_type,annotation=annotation,contrast="joint F-test",subset="all genes",statistic=statistic,
                compareStatistics(f119[[statistic]],f109[[statistic]]))
        }))
        for (comparison in unique(t119$coef)) {
            keep <- t119$coef==comparison
            domain <- unique(changes$domain[keep]);stopifnot(length(domain)==1L)
            contrastList[[paste(id,comparison,sep="_")]] <- data.frame(model=model_type,annotation=annotation,
                domain=domain,contrast=comparison,countCalls(deg119[keep],deg109[keep]),
                reversals_n119_degs=sum(reversal[keep] & deg119[keep]),
                reversals_shared_degs=sum(reversal[keep] & shared[keep]))
            for (selection in c("all genes","n119 DEGs")) {
                selected <- keep & if (selection=="n119 DEGs") deg119 else TRUE
                statList[[paste(id,comparison,selection,sep="_")]] <- bind_rows(lapply(c("logFC","t","P.Value","adj.P.Val"),function(statistic) {
                    data.frame(model=model_type,annotation=annotation,contrast=comparison,subset=selection,statistic=statistic,
                        compareStatistics(t119[[statistic]][selected],t109[[statistic]][selected]))
                }))
            }
        }
        rm(f119,f109,t119,t109,fit119,fit109,changes); invisible(gc())
    }
}


# SAVE COMPARISON TABLES AND A READABLE SUMMARY #

if (!dir.exists(output_dir)) dir.create(output_dir,recursive=TRUE)
input.df <- bind_rows(inputList)
summary.df <- bind_rows(summaryList)
stat.df <- bind_rows(statList)
contrast.df <- bind_rows(contrastList)
tables <- list(input_checks=input.df,excluded_donors=bind_rows(donorList),design_checks=bind_rows(designList),
    summary=summary.df,statistic_agreement=stat.df,per_contrast_counts=contrast.df,
    changed_F_test_calls=bind_rows(fChangeList),changed_DEG_calls=bind_rows(degChangeList),
    DEG_effect_changes=bind_rows(effectList))
for (name in names(tables)) write.csv(tables[[name]],file.path(output_dir,paste0(name,".csv")),row.names=FALSE)

format_count <- function(x) format(x,big.mark=",",scientific=FALSE,trim=TRUE)
summary_text <- unlist(lapply(seq_len(nrow(summary.df)),function(i) {
    x <- summary.df[i,]
    paste0(x$model," / domain-",x$annotation,": ",format_count(x$deg_pairs_n119)," -> ",format_count(x$deg_pairs_n109),
        " DEG calls; ",format_count(x$deg_pairs_shared)," shared, ",format_count(x$deg_pairs_lost)," lost, ",
        format_count(x$deg_pairs_gained)," gained. Retained ",
        if (is.na(x$n119_deg_retention)) "not applicable (no n119 calls)" else paste0(round(100*x$n119_deg_retention,1),"% of n119 calls"),
        "; ",format_count(x$reversals_shared_degs)," direction reversals among shared calls.")
}))
input_text <- unlist(lapply(seq_len(nrow(input.df)),function(i) {
    x <- input.df[i,]
    paste0("Domain-",x$annotation,": ",x$n119_donors," -> ",x$n109_donors," donors; ",
        x$n119_pseudobulks," -> ",x$n109_pseudobulks," pseudobulks; ",x$n_genes," matched genes. ",
        "Retained counts/logcounts/nobs/PC3/age identical: ",paste(unlist(x[1,c("retained_counts_identical",
        "retained_logcounts_identical","retained_nobs_identical","retained_pc3_identical","retained_age_identical")]),collapse=" / "),".")
}))
checks <- unlist(input.df[,c("retained_counts_identical","retained_logcounts_identical","retained_nobs_identical",
    "retained_pc3_identical","retained_age_identical","covariates_identical","covariate_sources_identical")])
statistic_text <- unlist(lapply(seq_len(nrow(summary.df)),function(i) {
    x <- summary.df[i,]
    stats <- filter(stat.df,model==x$model,annotation==x$annotation,subset=="all genes")
    effects <- filter(stats,statistic=="logFC")
    tstats <- filter(stats,statistic=="t")
    minimum_cor <- function(values) if (all(is.na(values))) "not estimable" else format(min(values,na.rm=TRUE),digits=8)
    paste0(x$model," / domain-",x$annotation,": minimum per-contrast Pearson correlation: logFC ",
        minimum_cor(effects$pearson),", t ",minimum_cor(tstats$pearson),
        "; largest absolute logFC change ",format(max(effects$max_abs_difference),digits=6),".")
}))
comparison_text <- c("n119 versus n109 donor-sensitivity comparison","",
    "Lost/gained calls are defined relative to the n119 results.",
    "A DEG call requires BOTH the joint F-test and the gene/contrast t-test adjusted p-values <0.05.",
    "A gene may contribute multiple calls across domains and diagnosis/sex contrasts.",
    "Direction reversal means strictly opposite nonzero logFC signs.","",
    "DEG retention", "-------------",summary_text,"",
    "Numerical stability across all tested genes","------------------------------------------",statistic_text,"",
    "Prepared input checks","---------------------",input_text,
    if (anyNA(checks) || !all(checks)) "WARNING: input/provenance checks differ; review input_checks.csv before attributing changes solely to donor exclusion." else "Retained input values and covariate provenance match.","",
    "Interpretation","--------------",
    "Losing significance does not by itself imply a changed biological effect: donor exclusion affects precision and may change effect estimates.",
    "changed_DEG_calls.csv lists exact F/t FDRs and logFC changes; threshold crossings are recorded without an arbitrary 'near threshold' cutoff.",
    "DEG_effect_changes.csv includes shared as well as lost/gained calls, ordered by absolute logFC change within each model/annotation.",
    "statistic_agreement.csv reports per-contrast logFC/t correlations and differences across all genes and separately among n119 DEGs.",
    "Design values may differ because the fitting script rescales numeric covariates within the selected observations. See design_checks.csv.",
    "The models also re-estimate voom weights and within-sample correlation; these are donor-exclusion sensitivity results, not a rerun expected to be identical.","",
    paste0("n119 results: ",n119_dir," (",n119_run,")"),paste0("n109 results: ",n109_dir," (",n109_run,")"),"",
    "Additional tables: summary.csv, per_contrast_counts.csv, changed_F_test_calls.csv, excluded_donors.csv, input_checks.csv, design_checks.csv.",
    "No individual protected covariate values or design-matrix values are exported.")
writeLines(comparison_text,file.path(output_dir,"comparison.txt"))
cat(paste(comparison_text,collapse="\n"),"\n")
cat("\nReproducibility information:\n\n")
print(sessionInfo())
