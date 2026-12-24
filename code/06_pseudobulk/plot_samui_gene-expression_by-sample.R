# Standalone gene-expression spot plots: six sample rows and four gene columns.
args <- commandArgs(trailingOnly=TRUE)
if (length(args)!=3L) {
    stop("Usage: Rscript plot_samui_gene-expression_by-sample.R <assay_h5> <color_palettes> <output_pdf>")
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

# SIX EXAMPLE SAMPLES IN ROW ORDER #

example.samples = c("308-D1", #NTC M
                 "332-A1", #NTC F
                 "309-D1", #MDD M
                 "382-D1", #MDD F
                 "382-A1", #BD M
                 "382-B1") #BD F
example.samples = paste0("V13B23-",gsub("-","_",example.samples))
missing.samples <- setdiff(example.samples,unique(spe$sample_id))
if (length(missing.samples)) stop("Missing Samui example samples: ",paste(missing.samples,collapse=", "))
spe_sub <- spe[,spe$sample_id %in% example.samples]

# IDENTIFY MARKER GENES IN THE REQUESTED PLOTTING ORDER #

## Edit this vector to choose and order the gene columns.
dlpfc.genes = c("CNDP1","CLDN11","SPP1","SGK1",
    "EDN1","VEGFA","IFITM3","CEBPD",
    "SST","CORT","RASD1","MAPK3")
if (!length(dlpfc.genes) || anyNA(dlpfc.genes) || anyDuplicated(dlpfc.genes)) {
    stop("Provide a nonempty vector of unique gene names.")
}
gene.names <- as.character(rowData(spe_sub)$gene_name)
if (any(vapply(dlpfc.genes,function(x) sum(gene.names==x,na.rm=TRUE)!=1L,logical(1)))) {
    stop("Each requested marker must match exactly one gene in rowData(spe).")
}
dlpfc.ids <- setNames(rownames(spe_sub)[match(dlpfc.genes,gene.names)],dlpfc.genes)

## Keep unlabeled spots visible in the ground layer.
levels(spe_sub$domain_sp) <- union(levels(spe_sub$domain_sp),"dropped")
spe_sub$domain_sp[is.na(spe_sub$domain_sp)] <- "dropped"
ground.palette <- c(cpList$smoothed.light,"dropped"="grey")

# FOUR GENES PER PAGE; SHARED LOGCOUNTS LIMITS ACROSS ALL SIX SAMPLES #

if (!dir.exists(dirname(output_pdf))) dir.create(dirname(output_pdf),recursive=TRUE)
pdf(file=output_pdf,width=9,height=12)
tryCatch({
    legendList <- setNames(vector("list",length(dlpfc.genes)),dlpfc.genes)
    example.plot <- NULL
    legend.rows <- ceiling(length(dlpfc.genes)/4)
    gene.pages <- split(dlpfc.genes,ceiling(seq_along(dlpfc.genes)/4))
    for (page.genes in gene.pages) {
        ## Keep four columns, including blank panels on the last page.
        plist <- lapply(seq_len(24),function(i) grid::nullGrob())
        for (j in seq_along(page.genes)) {
            gene <- page.genes[[j]]
            cat(format(Sys.time()),"Plot gene:",gene,"\n")
            expression <- as.numeric(logcounts(spe_sub)[dlpfc.ids[[gene]],])
            if (any(!is.finite(expression))) stop("Non-finite logcounts for ",gene)
            max.val <- ceiling(max(expression)*10)/10
            ## Give all-zero genes a nonzero scale range.
            if (max.val==0) max.val <- .1
            spe_sub$expression_logcounts <- expression
            for (i in seq_along(example.samples)) {
                sample <- example.samples[[i]]
                tmp <- spe_sub[,spe_sub$sample_id==sample]
                p <- make_escheR(tmp) |>
                    add_ground(var="domain_sp",stroke=.3,point_size=.5) |>
                    add_fill(var="expression_logcounts",point_size=.5)
                p <- p+
                    scale_color_manual(values=ground.palette,guide="none")+
                    scale_fill_gradient(limits=c(0,max.val),low="white",high="black",guide="none")+
                    labs(subtitle=paste(unique(tmp$dx),unique(tmp$sex),sample))+
                    theme(plot.subtitle=element_text(size=9))
                plist[[(i-1L)*4L+j]] <- rasterize(p,dpi=200)
                if (i==1L) {
                    if (is.null(example.plot)) example.plot <- rasterize(p+labs(title=gene),dpi=200)
                    ## Retain a vector legend for every gene, with its actual logcounts range.
                    legend.plot <- p+
                        guides(fill=guide_colorbar(title=paste0(gene,"\nlogcounts"),
                            barwidth=grid::unit(7,"mm"),
                            barheight=grid::unit(min(45,180/legend.rows),"mm")))+
                        theme(legend.position="right",legend.title=element_text(size=14),
                            legend.text=element_text(size=12))
                    legend.grob <- ggplotGrob(legend.plot)
                    legend.index <- which(grepl("^guide-box",legend.grob$layout$name) &
                        !vapply(legend.grob$grobs,inherits,logical(1),"zeroGrob"))
                    legendList[[gene]] <- legend.grob$grobs[[legend.index[[1L]]]]
                }
            }
        }
        headers <- c(page.genes,rep("",4-length(page.genes)))
        page <- arrangeGrob(grobs=plist,nrow=6,ncol=4,
            top=grid::textGrob(headers,x=grid::unit((seq_len(4)-.5)/4,"npc")))
        grid::grid.newpage()
        grid::grid.draw(page)
    }

    # FINAL PAGE: ONE SMALL EXAMPLE IMAGE AND ALL GENE-SPECIFIC LEGENDS #

    example.grob <- arrangeGrob(example.plot,grid::nullGrob(),ncol=2,widths=c(1,3))
    legends.grob <- arrangeGrob(grobs=legendList,ncol=4,nrow=legend.rows)
    page <- arrangeGrob(example.grob,legends.grob,ncol=1,heights=c(2,10),
        top="Gene expression legends (logcounts)")
    grid::grid.newpage()
    grid::grid.draw(page)
},finally=dev.off())

cat("\nReproducibility information:\n\n")
print(sessioninfo::session_info(info = c("platform", "packages", "external")))
