args <- commandArgs(trailingOnly=TRUE)
if (length(args) != 1L) {
    stop("Usage: Rscript 07_update-domain-sp.R <cluster_coldata>")
}
clus.df <- read.csv(args[[1L]],row.names=1,check.names=FALSE)
stopifnot("smoothed_k9_n1663_f" %in% colnames(clus.df))


# CREATE DOMAIN-SP AND VALIDATE AGAINST THE PUBLISHED LABELS #

clus.df$domain_sp <- ifelse(clus.df[["smoothed_k9_n1663_f"]] %in% c("GABA", "low UMI", "Mng"),
    paste0("dropped.", gsub(" ", "", clus.df[["smoothed_k9_n1663_f"]])),
    clus.df[["smoothed_k9_n1663_f"]])


# COMPARE GENERATED AND PUBLISHED DOMAIN-SP LABELS BEFORE SAVING #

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
stopifnot(all(c("key", "sample_id", "domain_sp") %in% colnames(pub.domain)))

## Match the QC comparison's sample subsetting and spot-key alignment.
pub.domain <- pub.domain[pub.domain$sample_id %in% unique(clus.df$sample_id), , drop=FALSE]
if (anyNA(pub.domain$key) || anyDuplicated(pub.domain$key)) {
    stop("Published Domain-SP metadata contains missing or duplicate spot keys.")
}
published_index <- match(clus.df$key, pub.domain$key)
if (anyNA(published_index)) {
    stop(sum(is.na(published_index)),
         " generated spots are absent from the published Domain-SP metadata; colData_clusters.csv was not updated.")
}
pub.domain <- pub.domain[published_index, , drop=FALSE]
if (!identical(as.character(clus.df$sample_id), as.character(pub.domain$sample_id))) {
    stop("Generated and published sample IDs differ after spot-key alignment; colData_clusters.csv was not updated.")
}

generated_labels <- as.character(clus.df$domain_sp)
published_labels <- as.character(pub.domain$domain_sp)
#### Translate legacy published names to current annotation names.
published_labels[published_labels %in% "dropped.Vasc"] <- "dropped.Mng"
published_labels[published_labels %in% "L3/4"] <- "L3.4"
same <- (is.na(generated_labels) & is.na(published_labels)) |
    (!is.na(generated_labels) & !is.na(published_labels) & generated_labels == published_labels)
different <- !same
print(table(generated_domain_sp=generated_labels, published_domain_sp=published_labels,
            useNA="ifany"))
message(sum(different), " spots differ between generated and published Domain-SP labels.")
if (any(different)) {
    stop("Domain-SP labels do not match the published dataset for ", sum(different),
         " spots across ", length(unique(clus.df$sample_id[different])),
         " samples. Example spot keys: ",
         paste(head(clus.df$key[different], 5L), collapse=", "),
         ". colData_clusters.csv was not updated.")
}
message("All ", nrow(clus.df), " Domain-SP labels match the published dataset (including missing values).")
write.csv(clus.df, "colData_clusters.csv", row.names=TRUE)
cat("Saved updated colData to: colData_clusters.csv\n")
