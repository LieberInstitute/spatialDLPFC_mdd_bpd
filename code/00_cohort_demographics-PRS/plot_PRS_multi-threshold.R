suppressPackageStartupMessages({
	library(dplyr)
	library(ggplot2)
	library(gridExtra)
})
set.seed(123)
cpList <- readRDS("plots/colorPalettes.rds")

source("code/00_cohort_demographics-PRS/PRS_functions.R")

# load lists of PRS model results
prsMDD = readRDS("processed-data/00_cohort_demographics-PRS/glm-binomial_MDD-PRS_predicting-dxMDD-dxBD-dxAny.rda")

prsBD = readRDS("processed-data/00_cohort_demographics-PRS/glm-binomial_BD-PRS_predicting-dxMDD-dxBD-dxAny.rda")

# confidence interval tables
mdd.out = do.call(rbind, lapply(names(prsMDD), function(x) {
  df1 = getConfInt(prsMDD[[x]])
  df1$cutoff = x
  return(df1)
}))

bd.out = do.call(rbind, lapply(names(prsBD), function(x) {
  df1 = getConfInt(prsBD[[x]])
  df1$cutoff = x
  return(df1)
}))

all.out = bind_rows(mutate(mdd.out, disorder="MDD"),
          mutate(bd.out, disorder="BD"))

# p value tables
all.p = bind_rows(mutate(meltPvalDF(prsMDD), disorder="MDD"),
                  mutate(meltPvalDF(prsBD), disorder="BD"))

# merge for plotting
all.df = full_join(all.out, all.p, by=c("dx","cutoff","disorder")) %>%
  mutate(disorder=factor(disorder, levels=c("MDD","BD"), labels=c("prsMDD","prsBD")),
         dx=factor(dx, levels=rev(c("dxMDD","dxBD","dxAny"))))

p1 <- ggplot(all.df, aes(x=OR, y=dx))+
  geom_linerange(aes(xmin=CI05, xmax=CI95, group=cutoff, color=adj_p<.05), position=position_dodge(width=.2))+
  scale_color_manual(values=c("FALSE"="grey30", "TRUE"="red"))+
  geom_point(aes(fill=cutoff), position=position_dodge(width=.2), shape=21)+
  scale_fill_manual(values=RColorBrewer::brewer.pal(n=5, "PuBu")[2:5])+
  facet_wrap(vars(disorder), scales="free_y", ncol=1)+
  geom_vline(aes(xintercept=1))+
  theme_bw()+theme(text=element_text(size=6))

ggsave(file="plots/00_cohort_demographics-PRS/dx-PRS-model_multi-threshold-results.pdf",
       p1, height=5, width=3)

cat("\nReproducibility information:\n\n")
print(sessioninfo::session_info(info = c("platform", "packages", "external")))
