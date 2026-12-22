suppressPackageStartupMessages({
	library(dplyr)
	library(ggplot2)
	library(gridExtra)
})
set.seed(123)
cpList <- readRDS("plots/colorPalettes.rds")

# load for plottings
mdd.df = prs.df = read.csv(paste0("raw-data/PRS/PRS_","MDD",".csv"))
bd.df = prs.df = read.csv(paste0("raw-data/PRS/PRS_","Bipolar",".csv"))
stopifnot(identical(mdd.df$IID, bd.df$IID))

demo = read.csv("raw-data/sample_info/n119_demographics.csv", row.names=1)

# plot prsMDD
tmp = cbind("IID"=mdd.df[,1], as.data.frame(scale(mdd.df[,2:5])))
prs.df = left_join(tmp, demo, by=c("IID"="brnum")) %>%
  mutate(sex=factor(sex, levels=c("F","M")),
         dx=factor(dx, levels=c("NTC","MDD","BD"))) %>%
  tidyr::pivot_longer(colnames(tmp)[2:5], names_to="cutoff", values_to="PRS_scaled")


p1 <- ggplot(prs.df, aes(x=dx, y=PRS_scaled))+
    geom_boxplot(outliers=F)+
  ggbeeswarm::geom_quasirandom(aes(shape=sex, color=dx), size=.5)+
  facet_grid(cols=vars(cutoff))+
  ylim(-4,4)+scale_color_manual(values=cpList$dx.pal, guide="none")+
  scale_shape_manual(values=c(19,1))+
  theme_minimal()+labs(x="", y="PRS (z-score)", title="GWAS-MDD")+
  theme(panel.grid.major.x=element_blank(), panel.grid.minor=element_blank(), text=element_text(size=6))


ggsave(file="plots/00_cohort_demographics-PRS/prsMDD_boxplots.pdf", p1,
	width=5.5, height=1.5)


# plot prsBPD
tmp = cbind("IID"=bd.df[,1], as.data.frame(scale(bd.df[,2:5])))
prs.df = left_join(tmp, demo, by=c("IID"="brnum")) %>%
  mutate(sex=factor(sex, levels=c("F","M")),
         dx=factor(dx, levels=c("NTC","MDD","BD"))) %>%
  tidyr::pivot_longer(colnames(tmp)[2:5], names_to="cutoff", values_to="PRS_scaled")

p2 <- ggplot(prs.df, aes(x=dx, y=PRS_scaled))+
  geom_boxplot(outliers=F)+
  ggbeeswarm::geom_quasirandom(aes(shape=sex, color=dx), size=.5)+
  facet_grid(cols=vars(cutoff))+
  ylim(-4,4)+scale_color_manual(values=cpList$dx.pal, guide="none")+
  scale_shape_manual(values=c(19,1))+
  theme_minimal()+labs(x="", y="PRS (z-score)", title="GWAS-BD")+
  theme(panel.grid.major.x=element_blank(), panel.grid.minor=element_blank(), text=element_text(size=6))

ggsave(file="plots/00_cohort_demographics-PRS/prsBD_boxplots.pdf", p2,
  width=5.5, height=1.5)

cat("\nReproducibility information:\n\n")
print(sessioninfo::session_info(info = c("platform", "packages", "external")))
