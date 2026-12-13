args <- commandArgs(trailingOnly=TRUE)
if (length(args) != 3L) {
    stop("Usage: Rscript 09_MBv_evaluate_label-transfer.R <cluster_coldata> <transfer_results> <anchor_genes>")
}
anchor_genes <- args[[3L]]
if (!anchor_genes %in% c("svg","seurat_default")) stop("anchor_genes must be svg or seurat_default.")


# LOAD CLUSTER ANNOTATIONS AND MBV LABEL-TRANSFER RESULTS #

clus.df <- read.csv(args[[1L]],row.names=1,check.names=FALSE)
mbv.results <- read.csv(args[[2L]],row.names=1,check.names=FALSE)

stopifnot(all(c("key","remove_spots") %in% colnames(clus.df)),
          !anyNA(clus.df$key), !anyDuplicated(clus.df$key),
          is.logical(clus.df$remove_spots), !anyNA(clus.df$remove_spots),
          "predicted.id" %in% colnames(mbv.results),
          !anyNA(mbv.results$predicted.id), !anyDuplicated(rownames(mbv.results)),
          "domain_sp" %in% colnames(clus.df),
          "prediction.score.max" %in% colnames(mbv.results),
          is.numeric(mbv.results$prediction.score.max),
          all(is.finite(mbv.results$prediction.score.max)))


# ADD TRANSFERRED LABELS BY SPOT KEY, PRESERVING ALL CLUSTER TABLE ROWS #

expected_keys <- clus.df$key[!clus.df$remove_spots]
if (!setequal(rownames(mbv.results),expected_keys)) {
    stop("MBv label-transfer results must match the QC-retained spot keys exactly; colData_clusters.csv was not updated.")
}
spot_index <- match(clus.df$key,rownames(mbv.results))
clus.df$seurat_low.res <- mbv.results$predicted.id[spot_index]
## QC-excluded spots retain NA labels.

## Check out new labels vs PRECAST labels
clus.df$domain_sp <- factor(clus.df$domain_sp, levels=c("L1","L2","L3.4","L5","L6","WM",
        "dropped.Mng", "dropped.GABA", "dropped.lowUMI"))
table(clus.df[,c("domain_sp","seurat_low.res")], useNA="ifany") # NAs are QC excluded spots

clus.df$domain_ct = factor(clus.df$seurat_low.res,
    levels=c("Micro.Vasc","Astro",
            "L2","L3",
            "L4","Inhb",
            "L5","L6",'Oligo'),
    labels=c("M.V","Ast",
            "L2.3","L2.3",
            "L4","Inb",
            "L5","L6","Olg"))
stopifnot(!anyNA(clus.df$domain_ct[!clus.df$remove_spots]))

table(clus.df[,c("domain_sp","domain_ct")])

# COMPARE GENERATED AND PUBLISHED DOMAIN-CT LABELS BEFORE SAVING #

stopifnot(all(c("key", "sample_id") %in% colnames(clus.df)),
          !anyNA(clus.df$key), !anyDuplicated(clus.df$key))
tmp_dir <- tempfile("geodom", tmpdir=tempdir())
dir.create(tmp_dir, showWarnings=FALSE)
obs_path <- file.path(tmp_dir, "GSE333974_MBv_n119_observations.csv.gz")
geo_url <- paste0("https://ftp.ncbi.nlm.nih.gov/geo/series/GSE333nnn/GSE333974/suppl/",
                  "GSE333974_MBv_n119_observations.csv.gz")
if (download.file(geo_url, obs_path, mode="wb") != 0L) {
    stop("GEO download failed: ", geo_url)
}
pub.domain <- read.csv(obs_path, row.names=1, check.names=FALSE)
stopifnot(all(c("key", "sample_id", "domain_ct") %in% colnames(pub.domain)))

## Match the QC comparison's sample subsetting and spot-key alignment.
pub.domain <- pub.domain[pub.domain$sample_id %in% unique(clus.df$sample_id), , drop=FALSE]
if (anyNA(pub.domain$key) || anyDuplicated(pub.domain$key)) {
    stop("Published Domain-CT metadata contains missing or duplicate spot keys.")
}
published_index <- match(clus.df$key, pub.domain$key)
if (anyNA(published_index)) {
    stop(sum(is.na(published_index)),
         " generated spots are absent from the published Domain-CT metadata; colData_clusters.csv was not updated.")
}
pub.domain <- pub.domain[published_index, , drop=FALSE]
if (!identical(as.character(clus.df$sample_id), as.character(pub.domain$sample_id))) {
    stop("Generated and published sample IDs differ after spot-key alignment; colData_clusters.csv was not updated.")
}

generated_labels <- as.character(clus.df$domain_ct)
published_labels <- as.character(pub.domain$domain_ct)

## Translate legacy published names to current annotation names.
published_labels[published_labels %in% "L2/3"] <- "L2.3"
published_labels[published_labels %in% "M/V"] <- "M.V"

## Implement mode-aware matching so that SVG results must match but seurat_default results don't have to.
same <- (is.na(generated_labels) & is.na(published_labels)) |
    (!is.na(generated_labels) & !is.na(published_labels) & generated_labels == published_labels)
different <- !same
print(table(generated_domain_ct=generated_labels, published_domain_ct=published_labels,
            useNA="ifany"))
message(sum(different), " spots differ between generated and published Domain-CT labels.")
if (any(different) && anchor_genes == "svg") {
    stop("Domain-CT labels do not match the published dataset for ", sum(different),
         " spots across ", length(unique(clus.df$sample_id[different])),
         " samples. Example spot keys: ",
         paste(head(clus.df$key[different], 5L), collapse=", "),
         ". colData_clusters.csv was not updated.")
} else if (any(different)) {
    warning("anchor_genes=seurat_default: ",sum(different),
            " spots differ from published Domain-CT labels. Keeping the generated labels for this alternative-feature analysis.",
            call.=FALSE)
} else {
    message("All ", nrow(clus.df), " Domain-CT labels match the published dataset (including missing values).")
}

write.csv(clus.df,"colData_clusters.csv",row.names=TRUE)
cat("\nUpdated colData_clusters.csv with MBv label transfer and domain_ct.\n")
