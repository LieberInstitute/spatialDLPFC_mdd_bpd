args <- commandArgs(trailingOnly=TRUE)
if (length(args)!=4L) {
    stop("Usage: Rscript 03_subset-normalize-QC_pseudobulk.R <normalized_pseudobulk> <output_dir> <plots_dir> <color_palettes>")
}
output_dir <- args[[2L]]
plots_dir <- args[[3L]]
options(device=function(...) grDevices::pdf(file=NULL,...))

suppressPackageStartupMessages({
    library(SingleCellExperiment)
    library(edgeR)
    library(scater)
    library(dplyr)
    library(ggplot2)
    library(gridExtra)
})
load(args[[1L]])
assign(".Random.seed",RNG.seed,envir=.GlobalEnv)
cpList <- readRDS(args[[4L]])
stopifnot(all(c("sample_id","domain_sp","domain_ct","dx","sex","nobs","sum","detected") %in% colnames(colData(se_pseudo))),
          is.logical(rowData(se_pseudo)$SVG),!anyNA(rowData(se_pseudo)$SVG))


# SELECT AST AND INB INTERSECTIONS, EXCLUDING INB IN WM #

n_before <- ncol(se_pseudo)
keep <- se_pseudo$domain_ct %in% c("Ast","Inb") &
    !(se_pseudo$domain_ct %in% "Inb" & se_pseudo$domain_sp %in% "WM") &
    !is.na(se_pseudo$domain_sp)
print(table(domain_ct=se_pseudo$domain_ct,domain_sp=se_pseudo$domain_sp,keep=keep))
se_pseudo <- se_pseudo[,keep]
if (ncol(se_pseudo)<3L) stop("Fewer than three pseudobulk groups remain.")
se_pseudo$domain_ct <- factor(se_pseudo$domain_ct,levels=c("Ast","Inb"))
se_pseudo$domain_sp <- droplevels(se_pseudo$domain_sp)
metadata(se_pseudo)$pseudobulk$selection <- list(
    domain_ct=c("Ast","Inb"),excluded_intersection=c(domain_ct="Inb",domain_sp="WM"),
    n_before=n_before,n_after=ncol(se_pseudo),
    gene_filter="inherited; no additional gene or detected-gene filtering",
    pca="shared across retained Ast and Inb intersections"
)
cat("\nPseudobulk groups retained:",ncol(se_pseudo),"of",n_before,"\n")


# RENORMALIZE AND RECOMPUTE SHARED PCA WITHOUT REFILTERING GENES #

## Existing QC metrics describe these same count columns; retain their original gene universe.
if (any(colSums(counts(se_pseudo))==0)) stop("A retained pseudobulk has an empty counts library.")
tmp <- calcNormFactors(se_pseudo)
x <- cpm(tmp,log=TRUE,prior.count=2)
stopifnot(all(is.finite(x)))
dimnames(x) <- dimnames(se_pseudo)
logcounts(se_pseudo) <- x

svg_ids <- rownames(se_pseudo)[rowData(se_pseudo)$SVG]
n_pcs <- min(50L,length(svg_ids)-1L,ncol(se_pseudo)-1L)
if (n_pcs<2L) stop("At least three SVGs and pseudobulk groups are needed for PCA.")
se_pseudo <- runPCA(se_pseudo,subset_row=svg_ids,exprs_values="logcounts",name="PCA_1663",ncomponents=n_pcs)
RNG.seed <- .Random.seed

if (!dir.exists(output_dir)) dir.create(output_dir,recursive=TRUE)
if (!dir.exists(plots_dir)) dir.create(plots_dir,recursive=TRUE)
output_prefix <- sub("_norm\\.Rdata$","_Ast-Inb-no-Inb-WM",basename(args[[1L]]))
save(se_pseudo,RNG.seed,file=file.path(output_dir,paste0(output_prefix,"_norm.Rdata")))


# QC BY SPATIAL DOMAIN WITHIN EACH CELL-TYPE DOMAIN #

cdata <- as.data.frame(colData(se_pseudo))
sp.pal <- cpList$smoothed.bright
p1 <- ggplot(cdata,aes(x=domain_sp,y=nobs,color=domain_sp))+
    ggbeeswarm::geom_quasirandom(size=.5)+scale_y_log10()+
    scale_color_manual(values=sp.pal)+facet_wrap(vars(domain_ct),nrow=1)+
    labs(x="",y="Number of spots",title="Contributing spots")+
    theme_bw()+theme(legend.position="none")
p2 <- ggplot(cdata,aes(x=domain_sp,y=sum,color=domain_sp))+
    ggbeeswarm::geom_quasirandom(size=.5)+scale_y_log10()+
    scale_color_manual(values=sp.pal)+facet_wrap(vars(domain_ct),nrow=1)+
    labs(x="",y="Total UMI",title="Library size")+
    theme_bw()+theme(legend.position="none")
p3 <- ggplot(cdata,aes(x=domain_sp,y=detected,color=domain_sp))+
    ggbeeswarm::geom_quasirandom(size=.5)+
    scale_color_manual(values=sp.pal)+facet_wrap(vars(domain_ct),nrow=1)+
    labs(x="Domain-SP",y="Detected genes",title="Detected genes")+
    theme_bw()+theme(legend.position="none")
pdf(file.path(plots_dir,paste0(output_prefix,"_QC.pdf")),width=8,height=9)
grid.arrange(p1,p2,p3,ncol=1)
dev.off()


# SHARED PCA: DOMAIN STRUCTURE AND LIBRARY COMPLEXITY #

pc.df <- cbind(cdata,as.data.frame(reducedDim(se_pseudo,"PCA_1663")))
colnames(pc.df)[(ncol(cdata)+1L):ncol(pc.df)] <- paste0("PC",seq_len(n_pcs))
p1 <- ggplot(pc.df,aes(x=PC1,y=PC2,color=domain_sp))+
    geom_point(size=.7)+scale_color_manual(values=sp.pal)+
    labs(title="Domain-SP",color="Domain-SP")+theme_bw()
p2 <- ggplot(pc.df,aes(x=PC1,y=PC2,color=domain_ct))+
    geom_point(size=.7)+scale_color_manual(values=cpList$transfer.bright)+
    labs(title="Domain-CT",color="Domain-CT")+theme_bw()
p3 <- ggplot(pc.df,aes(x=PC1,y=PC2,color=detected))+
    geom_point(size=.7)+scale_color_viridis_c()+
    labs(title="Detected genes",color="Detected genes")+theme_bw()
p4 <- ggplot(pc.df,aes(x=PC1,y=PC2,color=nobs))+
    geom_point(size=.7)+scale_color_viridis_c(trans="log10")+
    labs(title="Contributing spots",color="Number of spots")+theme_bw()
exp.vars <- intersect(c("domain_sp","domain_ct","sample_id","dx","sex","age","slide","batch","sum","detected","nobs"),colnames(cdata))
exp.vars <- exp.vars[vapply(cdata[,exp.vars,drop=FALSE],function(x) length(unique(x))>1L,logical(1))]
p5 <- plotExplanatoryPCs(se_pseudo,dimred="PCA_1663",npcs_to_plot=min(10L,n_pcs),variables=exp.vars)+
    theme_bw()+theme(legend.position="bottom")
pdf(file.path(plots_dir,paste0(output_prefix,"_PCA.pdf")),width=8,height=8)
grid.arrange(p1,p2,p3,p4,ncol=2)
print(p1+facet_wrap(vars(domain_ct),nrow=1)+labs(title="Same shared PCA, separated by Domain-CT"))
print(ggplot(pc.df,aes(x=PC1,y=PC2,shape=sex,color=dx))+
    geom_point(size=.7)+scale_color_manual(values=cpList$dx.pal)+
    facet_wrap(vars(domain_ct),nrow=1)+labs(title="Diagnosis and sex",color="Diagnosis")+theme_bw())
print(ggplot(pc.df,aes(x=detected,y=PC1,color=domain_sp))+
    geom_point(size=.7)+scale_color_manual(values=sp.pal)+facet_wrap(vars(domain_ct),nrow=1)+
    labs(title="PC1 versus detected genes",x="Detected genes")+theme_bw())
print(p5)
dev.off()


# QUANTIFY QC ASSOCIATIONS GLOBALLY AND WITHIN EACH DOMAIN-CT #

pc.cor <- bind_rows(lapply(c("Ast + Inb","Ast","Inb"),function(group) {
    tmp <- if (group=="Ast + Inb") pc.df else filter(pc.df,domain_ct==group)
    bind_rows(lapply(seq_len(min(10L,n_pcs)),function(pc) {
        bind_rows(lapply(c("detected","nobs","sum"),function(metric) {
            x <- tmp[[paste0("PC",pc)]]; y <- tmp[[metric]]
            varying <- length(x)>1L && length(unique(x))>1L && length(unique(y))>1L
            data.frame(domain_ct=group,PC=paste0("PC",pc),metric=metric,n_pseudobulks=nrow(tmp),
                spearman=if (varying) suppressWarnings(cor(x,y,method="spearman")) else NA_real_)
        }))
    }))
}))
write.csv(pc.cor,file.path(plots_dir,paste0(output_prefix,"_PC-QC_correlations.csv")),row.names=FALSE)
cat("\nPC1 QC associations:\n")
print(filter(pc.cor,PC=="PC1"))

cat("\nReproducibility information:\n\n")
print(sessioninfo::session_info(info = c("platform", "packages", "external")))
