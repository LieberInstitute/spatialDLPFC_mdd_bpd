#setwd('/dcs04/lieber/marmaypag/spatialDLPFC_mdd_bpd_LIBD4100/spatialDLPFC_mdd_bpd')
suppressPackageStartupMessages({
  library(dplyr)
  library(ggplot2)
  library(gridExtra)
})
set.seed(123)

cpList <- readRDS("plots/colorPalettes.rds")
demo = read.csv("raw-data/sample_info/n119_demographics.csv", row.names=1)

demo$dx_sex = factor(paste(demo$dx, demo$sex), levels=c("NTC F","NTC M","MDD F","MDD M","BD F","BD M"),
                       labels=c("NTC\nF","NTC\nM","MDD\nF","MDD\nM","BD\nF","BD\nM"))

# age gets saved separately for Figure 1 
p1 <- ggplot(demo, aes(x=dx_sex, y=age, color=condition))+
  ggbeeswarm::geom_beeswarm(cex=3)+scale_color_manual(values=cpList$dx.pal)+
  geom_boxplot(outliers=F, color="black", fill="transparent", width=.7)+
  ylim(0,75)+labs(title="Age (donor)", x="", y="years")+
  theme_minimal()+theme(legend.position="none", panel.grid.minor=element_blank())

ggsave(file="plots/00_cohort_demographics-PRS/cohort_age.pdf", 
	p1, height=3, width=3)


# rest of demographics get saved for covariate supplemental figure
p1 <- ggplot(demo, aes(x=dx_sex, y=RIN, color=dx))+
  ggbeeswarm::geom_quasirandom(size=.5)+scale_color_manual(values=cpList$dx.pal)+
  geom_boxplot(outliers=F, color="black", fill="transparent", width=.7)+
  scale_y_continuous(limits=c(0,10), breaks=c(0,2,4,6,8,10))+
  labs(title="RIN", x="", y="RIN")+
  theme_minimal()+theme(legend.position="none", panel.grid.minor=element_blank(), text=element_text(size=6))

p2 <- ggplot(demo, aes(x=dx_sex, y=BMI, color=dx))+
  ggbeeswarm::geom_quasirandom(size=.5)+scale_color_manual(values=cpList$dx.pal)+
  geom_boxplot(outliers=F, color="black", fill="transparent", width=.7)+
  ylim(0,80)+
  labs(y="kg/m2", x="", title="BMI")+
  theme_minimal()+theme(legend.position="none", panel.grid.minor=element_blank(), text=element_text(size=6))

p3 <- ggplot(demo, aes(x=dx_sex, y=PMI, color=dx))+
  ggbeeswarm::geom_quasirandom(size=.5)+scale_color_manual(values=cpList$dx.pal)+
  geom_boxplot(outliers=F, color="black", fill="transparent", width=.7)+
  ylim(0,60)+
  labs(y="hours", x="", title="PMI")+
  theme_minimal()+theme(legend.position="none", panel.grid.minor=element_blank(), text=element_text(size=6))


demo2 = group_by(demo, dx_sex) %>% add_tally(name="n_subjects") %>%
  group_by(dx_sex, dx, n_subjects, Smoking) %>% tally(name="n_smokers") %>%
  filter(Smoking=="Yes") %>% mutate(prop_smokers = n_smokers/n_subjects)

p4 <- ggplot(demo2, aes(x=dx_sex, y=n_smokers, fill=dx))+
  geom_bar(stat="identity", position="dodge", width=.8)+
  scale_fill_manual(values=cpList$dx.pal)+
  ylim(0,20)+
  labs(y="# of subjects w/ history", x="", title="Smoking")+
  theme_minimal()+theme(legend.position="none", panel.grid.minor=element_blank(), text=element_text(size=6))


ggsave(file="plots/00_cohort_demographics-PRS/cohort_RIN-BMI-PMI-smoking.pdf", 
	arrangeGrob(grobs=list(p1, p2, p3, p4), ncol=4), height=1.5, width=4.5)

cat("\nReproducibility information:\n\n")
print(sessioninfo::session_info(info = c("platform", "packages", "external")))
