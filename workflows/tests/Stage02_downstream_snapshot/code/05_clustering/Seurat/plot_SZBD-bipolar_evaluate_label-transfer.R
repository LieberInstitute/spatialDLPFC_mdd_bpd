args <- commandArgs(trailingOnly=TRUE)
if (length(args) != 3L) {
    stop("Usage: Rscript plot_SZBD-bipolar_evaluate_label-transfer.R <azimuth_results> <low_res_results> <filtered_observations>")
}
suppressPackageStartupMessages({
    library(bluster)
    library(pheatmap)
})
set.seed(123)


# ALIGN TRANSFER RESULTS TO THE FILTERED NUCLEUS METADATA #

az.results <- read.csv(args[[1L]], row.names=1)
lr.results <- read.csv(args[[2L]], row.names=1)
stopifnot(identical(rownames(az.results), rownames(lr.results)))

mdata <- read.csv(args[[3L]], check.names=FALSE)
stopifnot(all(c("key","azimuth") %in% colnames(mdata)),
          !anyNA(mdata$key), !anyDuplicated(mdata$key), all(nzchar(mdata$key)),
          nrow(az.results)>0L, setequal(rownames(az.results),rownames(lr.results)))
metadata_index <- match(rownames(az.results),mdata$key)
if (anyNA(metadata_index)) stop("Transferred nuclei are missing from the filtered observations CSV.")
mdata <- mdata[metadata_index,,drop=FALSE]
rownames(mdata) <- mdata$key

stopifnot(!anyNA(mdata$azimuth), all(nzchar(mdata$azimuth)),
          "predicted.id" %in% colnames(az.results), !anyNA(az.results$predicted.id),
          "predicted.id" %in% colnames(lr.results), !anyNA(lr.results$predicted.id))


# COMPARE PREDICTED LABELS TO THE ORIGINAL AZIMUTH ANNOTATIONS #

check1 <- pairwiseRand(mdata$azimuth, az.results$predicted.id, mode="ratio")
rand1 <- pairwiseRand(mdata$azimuth, az.results$predicted.id, mode="index")
rand2 <- pairwiseRand(mdata$azimuth, lr.results$predicted.id, mode="index")
cat("Azimuth pairwise Rand ratios:\n")
print(check1)
cat("Azimuth transfer Rand index:",rand1,"\n")
cat("Low-resolution transfer Rand index:",rand2,"\n")

order1 <- c("OPC","Oligo","Astro","Endo","SMC","PC","VLMC","Immune","Micro",
    "L2/3 IT","L4 IT","L5 IT","L5 ET","L5/6 NP","L6 IT","L6 IT Car3","L6b","L6 CT",
    "Lamp5","Lamp5 Lhx6","Vip","Pax6","Sncg","Sst Chodl","Chandelier","Pvalb","Sst")

## Average each named prediction score over the original Azimuth groups.
## Use present labels so test subsets do not require every reference cell type.
mean_predictions <- function(results, label_order) {
    score_columns <- paste0("prediction.score.",make.names(label_order))
	missing_columns <- setdiff(score_columns, colnames(results))
	if (length(missing_columns)) {
	    stop("Missing expected prediction-score columns: ",
	         paste(missing_columns, collapse=", "))
	}
    score_columns <- score_columns[score_columns %in% colnames(results)]
    
	scores <- results[,score_columns,drop=FALSE]
    if (!all(vapply(scores,is.numeric,logical(1))) || anyNA(scores) ||
        any(!is.finite(as.matrix(scores)))) {
        stop("Prediction scores must be finite numeric values.")
    }

    reference_labels <- mdata$azimuth
    pred <- rowsum(as.matrix(scores), group=reference_labels, reorder=FALSE)
    pred <- pred/as.numeric(table(factor(reference_labels, levels=rownames(pred))))
    row_order <- c(intersect(order1, rownames(pred)), setdiff(rownames(pred),order1))
    pred[row_order,,drop=FALSE]
}
pred1 <- mean_predictions(az.results, order1)
pred2 <- mean_predictions(lr.results, c("Oligo","Astro","Micro.Vasc","L2","L3","L4","L5","L6","Inhb"))


# SAVE BOTH VALIDATION HEATMAPS IN ONE PDF #

## Construct silently to prevent an implicit Rplots.pdf or overlapping pages.
heatmap_colors <- colorRampPalette(c("white",RColorBrewer::brewer.pal(n=5,"Purples")[2:5]))(100)
phm1 <- pheatmap(pred1, color=heatmap_colors, breaks=seq(0,1,length.out=101),
    cluster_rows=FALSE, cluster_cols=FALSE, angle_col=90, fontsize=7, silent=TRUE,
    main=paste("BD snRNA-seq transfer Rand index:",round(rand1,4)))
phm2 <- pheatmap(pred2, color=heatmap_colors, breaks=seq(0,1,length.out=101),
    cluster_rows=FALSE, cluster_cols=FALSE, angle_col=90, fontsize=7, silent=TRUE,
    main=paste("BD snRNA-seq transfer Rand index:",round(rand2,4)))

pdf(file="label-transfer_BD-transfer-validation.pdf",height=4,width=4)
grid::grid.newpage()
grid::grid.draw(phm1$gtable)
grid::grid.newpage()
grid::grid.draw(phm2$gtable)
dev.off()

cat("\nReproducibility information:\n\n")
print(sessioninfo::session_info(info = c("platform", "packages", "external")))
