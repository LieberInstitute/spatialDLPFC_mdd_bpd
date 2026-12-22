suppressPackageStartupMessages({
	library(dplyr)
	library(ggplot2)
})
set.seed(123)
cpList <- readRDS("plots/colorPalettes.rds")

# load model results
riskList <- readRDS("processed-data/00_cohort_demographics-PRS/glm-binomial_BD-PRS_predicting-dxMDD-dxBD-dxAny.rda")

# load PRS values
bd.df = prs.df = read.csv(paste0("raw-data/PRS/PRS_","Bipolar",".csv"))
bd.df$prsBD = scale(bd.df[,"p.cutoff.1e.07"])

demo = read.csv("raw-data/sample_info/n119_demographics.csv", row.names=1)
demo$dx = factor(demo$dx, levels=c("NTC","MDD","BD"))
cdata = left_join(demo, as.data.frame(bd.df[,c("IID","prsBD")]), by=c("brnum"="IID"))

# make PRS DFrame long for plotting with facets
cdata2 = bind_rows(filter(cdata, dx %in% c("NTC","MDD")) %>% mutate(predictor="dxMDD"),
                   filter(cdata, dx %in% c("NTC","BD")) %>% mutate(predictor="dxBD"),
                   mutate(cdata, predictor="dxAny")) %>%
  mutate(predictor=factor(predictor, levels=c("dxMDD","dxBD","dxAny"),
                          labels=c("NTC+MDD\n(n=79)","NTC+BD\n(n=80)","NTC+DX (MDD or BD)\n(n=119)")))

# pull out single significant model
rlist = riskList[["p.cutoff.1e.07"]]
pvals = sapply(rlist, function(y) {
  signif(coef(summary(y))["PRS_scaled", "Pr(>|z|)"], 2)
})
p.df = data.frame("predictor"=factor(names(pvals), levels=c("dxMDD","dxBD","dxAny"),
    labels=c("NTC+MDD\n(n=79)","NTC+BD\n(n=80)","NTC+DX (MDD or BD)\n(n=119)")), 
  "pval"=paste("p =",pvals))

# fitted values
tmp = do.call(rbind, lapply(rlist, function(y) {
  tmp = data.frame("brnum"=y$data$brnum, "dx2"=y$data$dx, "fitted"=y$fitted.values)
  tmp$dx2 = droplevels(factor(tmp$dx2, levels=c("NTC","MDD","BD","DX")))
  tmp$predictor = factor(paste(levels(tmp$dx2), collapse=" "), levels=c("NTC MDD","NTC BD","NTC DX"),
    labels=c("NTC+MDD\n(n=79)","NTC+BD\n(n=80)","NTC+DX (MDD or BD)\n(n=119)"))
  return(tmp)
})) 
df1 = left_join(cdata2, tmp)

p1 <- ggplot(df1, aes(x=prsBD, y=fitted))+
  geom_point(aes(color=dx2), size=.5)+scale_color_manual(values=c(cpList$dx.pal,"DX"="black"))+
  geom_text(data=p.df, aes(x=-3, y=0, label=pval), hjust=0, vjust=0, size=2)+
  geom_hline(aes(yintercept=.5), lty=2)+ylim(0,1)+xlim(-4,4)+
  facet_wrap(vars(predictor))+
  labs(x="p.cutoff.1e.07 (z-score)", y="predicted diagnosis")+
  theme_bw()+theme(text=element_text(size=6), legend.key.size=unit(6,"pt"),
                    panel.grid.minor=element_blank(), legend.position="bottom")

ggsave(file="plots/00_cohort_demographics-PRS/dx-PRS-model_prsBD-p1e-07.pdf",
	p1, width=6, height=2.5)

cat("\nReproducibility information:\n\n")
print(sessioninfo::session_info(info = c("platform", "packages", "external")))
