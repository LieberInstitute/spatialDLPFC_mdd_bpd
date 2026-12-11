args <- commandArgs(trailingOnly=TRUE)
if (length(args) != 4L) {
    stop("Usage: Rscript 06_SZBD-bipolar_label-transfer.R <processed_bipolar_rdata> <processed_control_rdata> <anchors_rdata> <filtered_observations>")
}
suppressPackageStartupMessages({
    library(Seurat)
})
set.seed(123)

# LOAD PROCESSED DATA #

load(args[[1L]]) # Load query bipolar dataset
load(args[[2L]]) # Load reference control dataset
load(args[[3L]]) # Load anchors and the anchor_genes mode used to generate them
stopifnot(exists("anchors",inherits=FALSE),
          exists("anchor_genes",inherits=FALSE), anchor_genes %in% c("svg","seurat_default"))

## Use anchors to transfer labels.
cat("\nTransfer labels (azimuth)...\n")
print(format(Sys.time()))

bd_query <- TransferData(anchorset = anchors, refdata = seu_con$azimuth,
        weight.reduction = seu_bd[["pca"]], 
        dims = 1:30, k.weight=50)

write.csv(bd_query, paste0("results_label-transfer_ref-control_query-bipolar_", gsub("_", "-", anchor_genes), "_azimuth.csv"), row.names=T)


cat("\nTransfer labels (seurat_low.res)...\n")
print(format(Sys.time()))

bd_query <- TransferData(anchorset = anchors, refdata = seu_con$seurat_low.res,
        weight.reduction = seu_bd[["pca"]],
        dims = 1:30, k.weight=50)

write.csv(bd_query, paste0("results_label-transfer_ref-control_query-bipolar_", gsub("_", "-", anchor_genes), "_low-res.csv"), row.names=T)

# ADD CONTROL CLUSTER LABELS AND BIPOLAR TRANSFER LABELS TO NUCLEUS METADATA #

mdata <- read.csv(args[[4L]],check.names=FALSE)
control_labels <- setNames(as.character(seu_con$seurat_low.res),colnames(seu_con))
bipolar_labels <- setNames(as.character(bd_query$predicted.id),rownames(bd_query))
labels <- c(control_labels,bipolar_labels)
stopifnot("key" %in% colnames(mdata), !anyDuplicated(mdata$key),
          !anyDuplicated(names(labels)), setequal(mdata$key,names(labels)), !anyNA(labels))

## Match nucleus keys; do not depend on cohort or result row ordering.
label_column <- paste0("seurat_low.res_", gsub("_", ".", anchor_genes, fixed=TRUE))
mdata[[label_column]] <- unname(labels[match(mdata$key,names(labels))])
mdata[[paste0(label_column,"_source")]] <- ifelse(mdata$key %in% names(control_labels),
    "louvain_clustering","control_to_bipolar_transfer")
write.csv(mdata,"SZBDMultiseq_control-BD_filtered_observations.csv",row.names=FALSE)

cat("\nReproducibility information:\n\n")
print(sessioninfo::session_info(info = c("platform", "packages", "external")))
