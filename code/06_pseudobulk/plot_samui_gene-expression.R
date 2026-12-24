# Standalone gene-expression spot plots for the 24 Samui example samples.
args <- commandArgs(trailingOnly=TRUE)
if (length(args)!=3L) {
    stop("Usage: Rscript plot_samui_gene-expression.R <assay_h5> <color_palettes> <output_pdf>")
}
h5_prefix <- sub("assays\\.h5$","",basename(args[[1L]]))
output_pdf <- args[[3L]]
## Prevent an implicit graphics device from creating an empty Rplots.pdf.
options(device=function(...) grDevices::pdf(file=NULL,...))

suppressPackageStartupMessages({
    library(SpatialExperiment)
    library(HDF5Array)
    library(ggplot2)
    library(escheR)
    library(ggrastr)
    library(gridExtra)
})
set.seed(123)

spe <- loadHDF5SummarizedExperiment(dir=dirname(args[[1L]]),prefix=h5_prefix)
cpList <- readRDS(args[[2L]])

# ORIGINAL ORDER OF THE 24 SAMUI EXAMPLE SAMPLES #

samui.samples = c("308-D1", "329-A1", "342-B1", "332-B1", #NTC M
                 "342-A1", "332-A1", "327-C1", "329-B1", #NTC F
                 "382-C1", "309-D1", "352-A1", "329-C1", #MDD M
                 "382-D1", "352-B1", "309-C1", "380-B1", #MDD F
                 "382-A1", "352-C1", "342-D1", "327-B1", #BD M
                 "382-B1", "308-A1", "309-A1", "327-A1") #BD F
samui.samples = paste0("V13B23-",gsub("-","_",samui.samples))
missing.samples <- setdiff(samui.samples,unique(spe$sample_id))
if (length(missing.samples)) stop("Missing Samui example samples: ",paste(missing.samples,collapse=", "))
spe_sub <- spe[,spe$sample_id %in% samui.samples]

# IDENTIFY MARKER GENES IN THE REQUESTED PLOTTING ORDER #

dlpfc.genes = c("CLDN5","CX3CR1","AQP4","HPCAL1","COL5A2","RORB","GAD1","PCP4","MOBP")
gene.names <- as.character(rowData(spe_sub)$gene_name)
if (any(vapply(dlpfc.genes,function(x) sum(gene.names==x,na.rm=TRUE)!=1L,logical(1)))) {
    stop("Each requested marker must match exactly one gene in rowData(spe).")
}
dlpfc.ids <- setNames(rownames(spe_sub)[match(dlpfc.genes,gene.names)],dlpfc.genes)

## Keep unlabeled spots visible in the ground layer.
levels(spe_sub$domain_sp) <- union(levels(spe_sub$domain_sp),"dropped")
spe_sub$domain_sp[is.na(spe_sub$domain_sp)] <- "dropped"
ground.palette <- c(cpList$smoothed.light,"dropped"="grey")

# ONE GENE PER PAGE; SHARED EXPRESSION SCALE ACROSS ALL 24 SAMPLES #

if (!dir.exists(dirname(output_pdf))) dir.create(dirname(output_pdf),recursive=TRUE)
pdf(file=output_pdf,width=9,height=12)
tryCatch({
    for (gene in dlpfc.genes) {
        cat(format(Sys.time()),"Plot gene:",gene,"\n")
        expression <- as.numeric(logcounts(spe_sub)[dlpfc.ids[[gene]],])
        if (any(!is.finite(expression))) stop("Non-finite logcounts for ",gene)
        max.val <- max(expression)
        ## An all-zero gene remains zero rather than producing NaNs.
        spe_sub$expression_scaled <- if (max.val>0) expression/max.val else expression
        plist <- lapply(samui.samples,function(sample) {
            tmp <- spe_sub[,spe_sub$sample_id==sample]
            p <- make_escheR(tmp) |>
                add_ground(var="domain_sp",stroke=.3,point_size=.5) |>
                add_fill(var="expression_scaled",point_size=.5)
            p <- p+
                scale_color_manual(values=ground.palette,guide="none")+
                scale_fill_gradient(limits=c(0,1),low="white",high="black",guide="none")+
                labs(subtitle=paste(unique(tmp$dx),unique(tmp$sex),sample))+
                theme(plot.subtitle=element_text(size=9))
            rasterize(p,dpi=200)
        })
        page <- arrangeGrob(grobs=plist,nrow=6,ncol=4,top=gene)
        grid::grid.newpage()
        grid::grid.draw(page)
    }
},finally=dev.off())

cat("\nReproducibility information:\n\n")
print(sessioninfo::session_info(info = c("platform", "packages", "external")))
