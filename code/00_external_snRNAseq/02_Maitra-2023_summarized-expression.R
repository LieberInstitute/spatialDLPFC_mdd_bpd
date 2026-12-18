# Standalone preparation of Maitra (2023) expression summaries; not invoked by Nextflow.
args <- commandArgs(trailingOnly=TRUE)
if (length(args)!=4L) {
    stop("Usage: Rscript 02_Maitra-2023_summarized-expression.R <input_dir> <mbv_features_csv> <output_dir> <aggregation_functions>")
}
input_dir <- args[[1L]]
features_file <- args[[2L]]
output_dir <- args[[3L]]

suppressPackageStartupMessages({
    library(SingleCellExperiment)
    library(scuttle)
    library(Matrix)
})
set.seed(123)
source(args[[4L]])
if (!dir.exists(output_dir)) dir.create(output_dir,recursive=TRUE)

## check for supp files with fetch_files = FALSE, then get with fetch_files = TRUE
## GEOquery::getGEOSuppFiles("GSE213982", fetch_files = FALSE)
## or download directly from https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE213982

# here we are loading files previously fetched that way
cat(format(Sys.time()), "Load Maitra counts and metadata\n")
mtx = as(Matrix::readMM(file.path(input_dir,"GSE213982_combined_counts_matrix.mtx.gz")),"CsparseMatrix")
obs = read.csv(file.path(input_dir,"GSE213982_combined_counts_matrix_cells_columns.csv.gz"))
stopifnot(nrow(obs)==ncol(mtx), "x" %in% colnames(obs))

# merge with metadata
cdata = as.data.frame(do.call(rbind, lapply(strsplit(obs$x, "\\."), function(x) x[1:3])))
colnames(cdata) <- c("Sample", "barcode", "CellType")
cdata$key = paste(gsub("-","_", cdata$barcode), cdata$Sample, sep="_")
rownames(cdata) <- cdata$key
colnames(mtx) <- cdata$key

## Need to have previously downloaded supplemental tables from Maitra 2023: https://www.nature.com/articles/s41467-023-38530-5#Sec48
## Save ST1 of xslx to an independent csv, deleting the empty/title rows above the table and the summary rows below the table
mdata = read.csv(file.path(input_dir,"Maitra-2023_ST1-sample-metadata.csv"),fileEncoding="UTF-8-BOM")
stopifnot(all(c("Sample","Condition","Sex","Chemistry") %in% colnames(mdata)),
          !anyDuplicated(mdata$Sample), !anyDuplicated(cdata$key))
sample_index <- match(cdata$Sample,mdata$Sample)
if (anyNA(sample_index)) stop("Some nuclei have no matching sample metadata.")
cdata = cbind(cdata,mdata[sample_index,setdiff(colnames(mdata),"Sample"),drop=FALSE])
stopifnot(identical(colnames(mtx), cdata$key))
rownames(cdata) <- cdata$key

cdata$sample_id <- cdata$Sample
cdata$dx <- factor(cdata$Condition,levels=c("Control","Case"),labels=c("NTC","MDD"))
cdata$sex <- as.character(cdata$Sex)
cdata$sex[tolower(cdata$sex) %in% c("female","f")] <- "F"
cdata$sex[tolower(cdata$sex) %in% c("male","m")] <- "M"
cdata$sex <- factor(cdata$sex,levels=c("F","M"))

stopifnot(!anyNA(cdata$dx), !anyNA(cdata$sex))
metadata_columns <- c("dx","sex",setdiff(colnames(mdata), c("Condition","Sex")))

# feature data
var = read.csv(file.path(input_dir,"GSE213982_combined_counts_matrix_genes_rows.csv.gz"))

## use mbv rowData to match ENSEMBL to SYMBOL
mbv.var = read.csv(features_file, row.names=1,check.names=FALSE)
stopifnot(all(c("gene_id","gene_name") %in% colnames(mbv.var)), "x" %in% colnames(var))
## Remove mitochondrial genes, which are absent from the Maitra matrix.
mbv.var = mbv.var[!grepl("^MT-",mbv.var$gene_name),,drop=FALSE]
## Positional Ensembl mapping is valid only when the full symbol sequence agrees.
## Maitra uses numeric suffixes to distinguish duplicated symbols.
if (nrow(mbv.var)!=nrow(mtx) || nrow(var)!=nrow(mtx) ||
    !identical(as.character(var$x),make.unique(as.character(mbv.var$gene_name)))) {
    stop("Maitra gene order does not match the MBv reference symbols (including duplicate suffixes).")
}
stopifnot(!anyNA(mbv.var$gene_id), !anyDuplicated(mbv.var$gene_id))
rownames(mtx) <- mbv.var$gene_id
var = mbv.var[,1:6,drop=FALSE]
rownames(var) <- var$gene_id
var$n_nuclei = Matrix::rowSums(mtx>0)

## Convert to SingleCellExperiment for simpler pseudobulk aggregation.
sce <- SingleCellExperiment(assays=list(counts=mtx),
                            rowData=var, colData=cdata[,metadata_columns])
cat("Input dimensions:",dim(sce),"\n")

sce = sce[rowData(sce)$n_nuclei>50,]
cat("After retaining genes detected in >50 nuclei:",dim(sce),"\n")

cat(format(Sys.time()), "Compute library factors and normalize counts\n")
sce <- computeLibraryFactors(sce)
sce <- logNormCounts(sce)

ids1 <- S4Vectors::DataFrame(cdata[,c("sample_id"),drop=FALSE])
ids2 <- S4Vectors::DataFrame(cdata[,c("CellType"),drop=FALSE])
ids2$CellType = factor(ids2$CellType, levels=c("Mic","End","Ast","ExN","InN","Oli","OPC","Mix"))
stopifnot(!anyNA(ids2$CellType))
ids3 <- S4Vectors::DataFrame(cdata[,c("Sex","Chemistry"),drop=FALSE])

cat(format(Sys.time()),"Aggregate logcounts by:", paste(colnames(ids1), collapse=", "),"\n")
se_summ <- aggregateSCE(sce, ids1)
cat("\nTotal nuclei aggregated:", sum(se_summ$nobs),"\n")
print(dim(se_summ))
print(colSums(!is.na(colData(se_summ))))
save(se_summ,file=file.path(output_dir,"sce_Maitra_summarized_sample.Rdata"))

cat(format(Sys.time()),"Aggregate logcounts by:", paste(colnames(ids2), collapse=", "),"\n")
se_summ <- aggregateSCE(sce, ids2)
cat("\nTotal nuclei aggregated:", sum(se_summ$nobs),"\n")
print(dim(se_summ))
print(colSums(!is.na(colData(se_summ))))
save(se_summ,file=file.path(output_dir,"sce_Maitra_summarized_cell-type.Rdata"))

cat(format(Sys.time()),"Aggregate logcounts by:", paste(colnames(ids3), collapse=", "),"\n")
se_summ <- aggregateSCE(sce, ids3)
cat("\nTotal nuclei aggregated:", sum(se_summ$nobs),"\n")
print(dim(se_summ))
print(colSums(!is.na(colData(se_summ))))
save(se_summ,file=file.path(output_dir,"sce_Maitra_summarized_sex-chemistry.Rdata"))

cat("\nReproducibility information:\n\n")
print(sessioninfo::session_info(info = c("platform", "packages", "external")))
