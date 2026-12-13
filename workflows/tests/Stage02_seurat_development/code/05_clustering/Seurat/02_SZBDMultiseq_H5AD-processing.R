args <- commandArgs(trailingOnly=TRUE)
if (length(args) != 2L) {
    stop("Usage: Rscript 02_SZBDMultiseq_H5AD-processing.R <reference_h5ad> <cohort_metadata>")
}
stopifnot(file.exists(args[[1L]]), file.exists(args[[2L]]))
suppressPackageStartupMessages({
    library(zellkonverter)
    library(SingleCellExperiment)
    library(HDF5Array)
    library(rhdf5)
    library(Matrix)
    library(Seurat)
})
set.seed(123)
cat(format(Sys.time()), "Importing SZBDMulti-Seq reference\n")


# LOAD H5AD METADATA AND RAW COUNTS WITHOUT PYTHON #

sce <- readH5AD(args[[1L]], reader="R", use_hdf5=TRUE, verbose=TRUE)
raw_counts <- H5SparseMatrix(args[[1L]], group="/raw/X")
raw_gene_index <- h5readAttributes(args[[1L]], "/raw/var")[["_index"]]
var_gene_index <- h5readAttributes(args[[1L]], "/var")[["_index"]]
cell_index <- h5readAttributes(args[[1L]], "/obs")[["_index"]]
raw_genes <- as.character(h5read(args[[1L]], paste0("/raw/var/", raw_gene_index)))
var_genes <- as.character(h5read(args[[1L]], paste0("/var/", var_gene_index)))
cell_ids <- as.character(h5read(args[[1L]], paste0("/obs/", cell_index)))
stopifnot(identical(dim(raw_counts), dim(sce)),
          identical(raw_genes, var_genes), identical(raw_genes, rownames(sce)),
          identical(cell_ids, colnames(sce)),
          identical(as.character(h5read(args[[1L]], "/raw/var/featureid")),
                    as.character(h5read(args[[1L]], "/var/featureid"))),
          !anyNA(raw_genes), !anyDuplicated(raw_genes),
          !anyNA(cell_ids), !anyDuplicated(cell_ids),
          "n_cells" %in% colnames(rowData(sce)))

## Keep feature metadata from var: raw/var does not contain n_cells.
cell_metadata <- as.data.frame(colData(sce))
feature_metadata <- as.data.frame(rowData(sce))
## Drop transformed X and unused imported metadata before realizing raw counts.
rm(sce)
gc()
dimnames(raw_counts) <- list(raw_genes, cell_ids)
cat(format(Sys.time()), "Realizing raw counts as a sparse matrix for Seurat\n")
sparse_counts <- as(raw_counts, "dgCMatrix")
seu <- CreateSeuratObject(counts=sparse_counts, meta.data=cell_metadata)
## Match Seurat's underscore-to-dash replacement exactly as in the original.
rownames(feature_metadata) <- gsub("_", "-", rownames(feature_metadata))
stopifnot(identical(rownames(feature_metadata), rownames(seu)))
seu[["RNA"]] <- AddMetaData(object=seu[["RNA"]], metadata=feature_metadata)
rm(raw_counts, sparse_counts, cell_metadata, feature_metadata)
gc()


# ADD COHORT METADATA AND PRESERVE HISTORICAL QC FILTERS #

mdata <- read.csv(args[[2L]], sep='\t', check.names=FALSE)
mdata = mdata[mdata$Cohort=='SZBDMulti-Seq',]
colnames(mdata)[2] = "individualID"

s.mdata = seu@meta.data
s.mdata$key = rownames(s.mdata)

## Preserve the historical merge keys, but reject incomplete/ambiguous joins.
new.mdata = merge(s.mdata, mdata, sort=F)
if (anyDuplicated(new.mdata$key) || !setequal(new.mdata$key, s.mdata$key)) {
    stop("Cohort metadata must match every nucleus exactly once.")
}
rownames(new.mdata) <- new.mdata$key

new.mdata = new.mdata[rownames(s.mdata),]

## Extract batch info from channel
new.mdata$Channel = unlist(lapply(strsplit(as.character(new.mdata$Channel), "_"), function(x) x[[1]]))
l1 = list(paste0("D19-", 7396:7403),
paste0("D19-", 6771:6778),
paste0("D19-", 5859:5866),
paste0("D19-", 7388:7395),
paste0("D19-", 7380:7387),
paste0("D19-", 6779:6786),
paste0("D19-", 4295:4302),
paste0("D19-", 7404:7411)
)
batch_encode = unlist(lapply(1:length(l1), function(x) rep(paste0("batch",x), length(l1[[x]]))))
channel_encode = unlist(l1)
new.mdata$batch = factor(new.mdata$Channel, levels=channel_encode, labels=batch_encode)
#### The historical positional selection moved the newly appended batch column.
#### Preserve that layout by name without assuming a fixed metadata column count.
new.mdata <- new.mdata[,append(setdiff(colnames(new.mdata), "batch"), "batch", after=7L),drop=FALSE]

## Combine metadata
colSums(is.na(new.mdata))
stopifnot(identical(rownames(seu@meta.data), rownames(new.mdata)))
stopifnot(identical(seu@meta.data$nCount_RNA, new.mdata$nCount_RNA))

seu@meta.data <- new.mdata

## Remove SZ
seu <- seu[,seu$Disorder %in% c("control","Bipolar Disorder")]
dim(seu) # 34291 312828


## Add gene_name to row metadata
seu[["RNA"]]@meta.data$featurekey = rownames(seu)

## Add azimuth groupings
seu$azimuth_broad <- factor(as.character(seu$azimuth),
                                levels=c("Endo","PC","SMC","VLMC",
                                         "Immune","Micro",
                                         "Astro",
                                         "L2/3 IT", "L4 IT",
                                         "L5 IT", "L5 ET", "L5/6 NP",
                                         "L6 IT","L6 IT Car3","L6 CT","L6b",
                                         "Oligo","OPC",
                                         "Sncg","Pax6","Vip",
                                         "Lamp5","Lamp5 Lhx6",
                                         "Sst","Sst Chodl","Pvalb",
                                         "Chandelier"),
                                labels=c("Vasc","Vasc","Vasc","Vasc",
                                         "Micro","Micro",
                                         "Astro",
                                         "L2/3","L4",
                                         "L5","L5","L5",
                                         "L6","L6","L6","L6",
                                         "Oligo","Oligo",
                                         "CGE CNR1","CGE CNR1","CGE CNR1",
                                         "CGE LAMP5","CGE LAMP5",
                                         "MGE SST", "MGE SST", "MGE PV",
                                         "MGE PV")
)
seu$azimuth_super.broad <- factor(as.character(seu$azimuth),
                                levels=c("Endo","PC","SMC","VLMC",
                                         "Immune","Micro",
                                         "Astro",
                                         "L2/3 IT", "L4 IT",
                                         "L5 IT", "L5 ET", "L5/6 NP",
                                         "L6 IT","L6 IT Car3","L6 CT","L6b",
                                         "Oligo","OPC",
                                         "Sncg","Pax6","Vip",
                                         "Lamp5","Lamp5 Lhx6",
                                         "Sst","Sst Chodl","Pvalb",
                                         "Chandelier"),
                                labels=c("Vasc","Vasc","Vasc","Vasc",
                                         "Micro","Micro",
                                         "Astro",
                                         "ExcN","ExcN",
                                         "ExcN","ExcN","ExcN",
                                         "ExcN","ExcN","ExcN","ExcN",
                                         "Oligo","Oligo",
                                         "InhN","InhN","InhN",
                                         "InhN","InhN",
                                         "InhN", "InhN", "InhN",
                                         "InhN")
)

## Save objects
write.csv(seu@meta.data, "SZBDMultiseq_control-BD_unfiltered_observations.csv", row.names=F)
write.csv(seu[["RNA"]]@meta.data, "SZBDMultiseq_control-BD_unfiltered_features.csv", row.names=F)



# PERFORM DONOR-LEVEL QC #

## Numeric ages only
seu <- seu[,seu$Age_death!="89+"]
seu@meta.data$Age_death = as.numeric(seu@meta.data$Age_death)
dim(seu) # 34291 303771

## More than 1500 nuclei per sample
sort(table(seu$individualID))
#### Replicating original pipeline exactly, including mistaken inclusion of BD24 due to typo
seu <- seu[, !seu$individualID %in% c("CON14","CON24","BPD24","BD3")]
dim(seu) # 34291 301136

## Filter to only genes with >100 nuclei according to initial metadata (match historical processing)
seu = seu[seu[["RNA"]]@meta.data$n_cells>100,]
dim(seu) # 29887 301136

## Recompute nCount_RNA and nFeature_RNA after filtering
rna_counts <- GetAssayData(seu, assay="RNA", layer="counts")
seu$nCount_RNA <- Matrix::colSums(rna_counts)
seu$nFeature_RNA <- Matrix::colSums(rna_counts > 0)
seu[["RNA"]]@meta.data$n_cells_filtered <- Matrix::rowSums(rna_counts > 0)
rm(rna_counts)

## Save nuclei and gene filters
saveRDS(seu, "seurat_SZBDMultiseq_qc-filtered.rda")
write.csv(seu@meta.data, "SZBDMultiseq_control-BD_filtered_observations.csv", row.names=F)
write.csv(seu[["RNA"]]@meta.data, "SZBDMultiseq_control-BD_filtered_features.csv", row.names=F)



# SPLIT OBJECTS IN PREPARATION FOR CELL-TYPE PROJECTION #

seu_con = seu[,seu$Disorder=="control"]
dim(seu_con) # 29887 169536
save(seu_con, file="seurat_SZBDMultiseq_qc-filtered_control.Rdata")


seu_bd = seu[,seu$Disorder=="Bipolar Disorder"]
dim(seu_bd) # 29887 131600
save(seu_bd, file="seurat_SZBDMultiseq_qc-filtered_bipolar.Rdata")

cat("\nReproducibility information:\n\n")
print(sessioninfo::session_info(info = c("platform", "packages", "external")))
