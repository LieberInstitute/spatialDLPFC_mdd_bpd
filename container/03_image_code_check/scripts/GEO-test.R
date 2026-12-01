suppressPackageStartupMessages({
  library(GEOquery)
})

args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 1L) {
  stop("Usage: Rscript spe.R <output_dir>")
}
output_dir <- args[[1L]]
if (!dir.exists(output_dir)) {
  stop("Output directory does not exist: ", output_dir)
}

tmp_dir <- tempfile("geoquery-", tmpdir = tempdir())
if (!dir.create(tmp_dir)) {
  stop("Could not create temporary GEO download directory: ", tmp_dir)
}




# EXTRACT DONOR DATA FROM GEO MATRIX #

## Use direct URLs for the two platform-specific series matrices.
options(timeout = 300)
geo_url <- "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE333nnn/GSE333974"
download_geo_file <- function(subdir, filename) {
  url <- paste(geo_url, subdir, filename, sep = "/")
  destination <- file.path(tmp_dir, filename)
  if (download.file(url, destination, mode = "wb") != 0L) {
    stop("GEO download failed: ", url)
  }
  destination
}

series_matrices <- c("GSE333974-GPL24676_series_matrix.txt.gz",
                     "GSE333974-GPL34281_series_matrix.txt.gz")
metadata_columns <- c("supplementary_file_9", "instrument_model", "description",
                      "age:ch1", "agent:ch1", "batch:ch1", "Sex:ch1")
pd <- lapply(series_matrices, function(filename) {
  series_matrix <- download_geo_file("matrix", filename)
  metadata <- pData(getGEO(filename = series_matrix, getGPL = FALSE))
  metadata[,metadata_columns, drop=FALSE]
})
pd <- do.call(rbind, pd)

# Preserve GSM accession ordering before selecting the requested sample subset.
pd <- pd[order(rownames(pd)),,drop=FALSE]
colnames(pd) <- c("supplementary_file_9", "instrument_model", "RIN",
                  "age", "dx", "batch", "sex")
pd$RIN <- as.numeric(substr(pd$RIN, start=5, stop=7)) # RIN was rounded to 2 sigfig (0's were dropped)
pd$age <- as.numeric(pd$age)
pd$sex <- ifelse(pd$sex=="Male", "M", "F")


## Expand GSM name into component metadata.
sample_str <- sub("_matrix[.]mtx[.]gz$", "", basename(pd$supplementary_file_9))
pd$supplementary_file_9 <- NULL
rownames(pd) <- sample_str

sdata = do.call(rbind.data.frame, strsplit(sample_str, "_"))

sdata = data.frame("GEO_sample"=sdata[,1], "MBv_sample"=paste(sdata[,2], sdata[,3], sep="_"),
  "check_dx"=sdata[,4], "check_sex"=sdata[,5], # include hard-coded dx and sex from GSM sample title name as sanity check below
  "brnum"=sapply(strsplit(sdata[,6], "-"), function(x) x[[1]]),
  "slide"=substr(sdata[,6], start=8, stop=20), "array"=sdata[,7])
sdata$sample_id = paste(sdata$slide, sdata$array, sep="_")


## complete and save donor data
donor.data = cbind(pd, sdata)
stopifnot(identical(donor.data$dx, donor.data$check_dx),
  identical(donor.data$sex, donor.data$check_sex))

write.csv(donor.data[,c("sample_id","brnum","MBv_sample",
  "dx","sex","age","RIN",
  "batch","slide",
  "instrument_model", # keep in donor data csv because corresponds to the 2 platform-specific series matrices
  "GEO_sample")], file.path(output_dir, "GEO_donor_data.csv"), row.names=TRUE)

unlink(tmp_dir, recursive = TRUE)

cat("\n*** TEST END ***\n")
sessioninfo::session_info()
