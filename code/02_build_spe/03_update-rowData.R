args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 5L) {
  stop("Usage: Rscript 03_update-rowData.R <timeout> <assay_h5> <staged_gtf_or_empty> <donor_csv> <original_gtf_or_empty>")
}
maxseconds <- args[[1L]]
h5Path <- args[[2L]]
reference_gtf <- if (nzchar(args[[3L]])) args[[3L]] else NA_character_
donor_file <- args[[4L]]
original_gtf <- args[[5L]]

fname = basename(h5Path)
h5_prefix = gsub("assays.h5$", "", fname)

suppressPackageStartupMessages({
	library(GEOquery)
	library(SpatialExperiment)
	library(HDF5Array)
  library(rtracklayer)
})

spe <- loadHDF5SummarizedExperiment(dir = ".", prefix = h5_prefix)

# IDENTIFY THE COUNT-MATRIX AND ANNOTATION GENOME ASSEMBLIES #

donor.data <- read.csv(donor_file, row.names=1, check.names=FALSE)
stopifnot(all(c("sample_id","genome_assembly") %in% colnames(donor.data)),
          !anyDuplicated(donor.data$sample_id))
sample_index <- match(unique(as.character(spe$sample_id)), donor.data$sample_id)
if (anyNA(sample_index)) stop("SPE samples are missing from the GEO donor data CSV.")
counts_assembly <- unique(trimws(as.character(donor.data$genome_assembly[sample_index])))
if (anyNA(counts_assembly) || any(!nzchar(counts_assembly))) {
  stop("Genome assembly is missing for one or more SPE samples in the GEO donor data CSV.")
}

## Treat aliases and patch releases as the same assembly for mismatch warnings.
normalize_assembly <- function(assembly) {
  assembly <- tolower(sub("[.]p[0-9]+$", "", assembly, ignore.case=TRUE))
  aliases <- c(hg38="grch38", hg19="grch37", mm10="grcm38", mm39="grcm39")
  matched <- match(assembly,names(aliases))
  assembly[!is.na(matched)] <- unname(aliases[matched[!is.na(matched)]])
  assembly
}

gtf_genome_assembly <- function(path, original_path) {
  ## GENCODE/Ensembl headers usually declare genome-build or genome-version.
  ## Read only leading comments, including compressed GTFs, before importing genes.
  con <- if (grepl("[.]gz$",path,ignore.case=TRUE)) gzfile(path,"rt") else file(path,"rt")
  on.exit(close(con))
  header <- character()
  repeat {
    line <- readLines(con,n=1L,warn=FALSE)
    if (!length(line) || (!startsWith(line,"#") && nzchar(line))) break
    header <- c(header,line)
  }
  declared <- grep("^#!?[[:space:]]*(genome[-_ ](build|version)|assembly)([[:space:]:=]|$)",
                   header,value=TRUE,ignore.case=TRUE)
  known_pattern <- "(?i)(GRCh[0-9]+(?:[.]p[0-9]+)?|GRCm[0-9]+(?:[.]p[0-9]+)?|hg[0-9]+|mm[0-9]+|(?:T2T[-_])?CHM13(?:v[0-9.]+)?)"
  extract_known <- function(text) {
    matches <- regmatches(text,gregexpr(known_pattern,text,perl=TRUE))
    unique(unlist(matches,use.names=FALSE))
  }
  candidates <- extract_known(declared)
  if (!length(candidates) && length(declared)) {
    candidates <- unique(sub("^#!?[[:space:]]*(genome[-_ ](build|version)|assembly)[[:space:]:=]+([^[:space:];]+).*",
                             "\\3",declared,ignore.case=TRUE))
  }
  if (!length(candidates)) candidates <- extract_known(header)
  if (!length(candidates)) candidates <- extract_known(c(original_path,path))
  if (!length(candidates) || length(unique(normalize_assembly(candidates))) != 1L) {
    warning("Could not identify an unambiguous genome assembly from the GTF header or path: ",
            original_path, ". Recording rowData_genome_assembly as 'unknown assembly'.",call.=FALSE)
    return("unknown assembly")
  }
  candidates[[1L]]
}

## GEO feature fallback uses the assembly associated with the count matrices.
rowdata_assembly <- counts_assembly
rowdata_source <- "GSE333974"

# functions and setup for pulling in rowData from GEO
options(timeout = maxseconds) # increase timeout limit to 5 min for downloading large files
tmp_dir <- tempfile("geoq", tmpdir = tempdir())
dir.create(tmp_dir, showWarnings = FALSE)

geo_url <- "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE333nnn/GSE333974"
download_geo_file <- function(subdir, filename) {
  url <- paste(geo_url, subdir, filename, sep = "/")
  destination <- file.path(tmp_dir, filename)
  if (download.file(url, destination, mode = "wb") != 0L) {
    stop("GEO download failed: ", url)
  }
  destination
}

rowdata_from_GEO <- function(spe) {
  features_path <- download_geo_file("suppl", "GSE333974_MBv_n119_features.csv.gz")
  fdata = read.csv(features_path, row.names=1)
  stopifnot(identical(rownames(spe), rownames(fdata)))
  rowData(spe) = as(fdata[,1:6], "DataFrame")
  return(spe)
}



# UPDATE ROWDATA FROM GTF, ELSE FROM GEO #

if (!is.na(reference_gtf)) {
  
  # spatialLIBD code: https://github.com/LieberInstitute/spatialLIBD/blob/devel/R/read10xVisiumWrapper.R#L105

  if(file.exists(reference_gtf)) {
    rowdata_assembly <- gtf_genome_assembly(reference_gtf, original_gtf)
    rowdata_source <- original_gtf
    if (rowdata_assembly != "unknown assembly" &&
        any(normalize_assembly(counts_assembly) != normalize_assembly(rowdata_assembly))) {
      warning("GTF genome assembly (",rowdata_assembly,
              ") differs from the Space Ranger count-matrix genome assembly (",
              paste(counts_assembly,collapse=", "),
              "). Updating rowData does not change the alignment or count matrices.",call.=FALSE)
    }
    gtf <- rtracklayer::import(reference_gtf)
    gtf <- gtf[gtf$type == "gene"]
    names(gtf) <- gtf$gene_id

    ## Match the genes
    message("Adding gene information from ", reference_gtf)
    match_genes <- match(rownames(spe), gtf$gene_id)

    if (all(is.na(match_genes))) {
    
        ## Protect against scenario where one set has GENCODE IDs and the other one has ENSEMBL IDs.
        warning("Gene IDs did not match. This typically happens when you are not using the same GTF file as the one that was used by SpaceRanger. For example, one file uses GENCODE IDs and the other one ENSEMBL IDs. read10xVisiumWrapper() will try to convert them to ENSEMBL IDs.", call. = FALSE)
        match_genes <- match(gsub("\\..*", "", rownames(spe)), gsub("\\..*", "", gtf$gene_id))
    
    }

    if (any(is.na(match_genes))) {
        
        warning("Dropping ", sum(is.na(match_genes)), " out of ", length(match_genes), " genes for which we don't have information on the reference GTF file. This typically happens when you are not using the same GTF file as the one that was used by SpaceRanger.", call. = FALSE)
        ## Drop the few genes for which we don't have information
        spe <- spe[!is.na(match_genes), ]
        match_genes <- match_genes[!is.na(match_genes)]
    
    }

    ## Keep only some columns from the gtf
    gtf_cols <- c("source", "type", "gene_id", "gene_version", "gene_name", "gene_type")
    mcols(gtf) <- mcols(gtf)[, gtf_cols[gtf_cols %in% colnames(mcols(gtf))]]

    ## Add the gene info to our SPE object
    rowRanges(spe) <- gtf[match_genes]

  } else {
    
    warning("Provided GTF file does not exist: ", reference_gtf,
            ". Using the provided GSE333974 feature data instead.", call. = FALSE)
    spe <- rowdata_from_GEO(spe)
  
  }
    
} else {

    warning("No reference GTF file provided. Using the provided GSE333974 feature data instead.", call. = FALSE)
    spe <- rowdata_from_GEO(spe)

}

metadata(spe)$counts_genome_assembly <- counts_assembly
metadata(spe)$rowData_genome_assembly <- rowdata_assembly
metadata(spe)$rowData_source <- rowdata_source
message("Count-matrix assembly: ",paste(counts_assembly,collapse=", "),
        "; rowData assembly: ",paste(rowdata_assembly,collapse=", "))
quickResaveHDF5SummarizedExperiment(spe)

cat("\nReproducibility information:\n\n")
print(sessioninfo::session_info(info = c("platform", "packages", "external")))
