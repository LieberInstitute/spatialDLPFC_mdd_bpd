options(device=function(...) grDevices::pdf(file=NULL,...))
suppressPackageStartupMessages({
  library(dplyr)
  library(ggplot2)
  library(gridExtra)
})
set.seed(123)

pdir = "/dcs04/lieber/marmaypag/spatialDLPFC_mdd_bpd_LIBD4100/MBv_revision_rebuild/"
cpList <- readRDS(file.path(pdir, "plots/colorPalettes.rds"))

cdata = read.csv(file.path(pdir, "processed-data/Stage02_QC-annotation/colData_clusters.csv"), row.names=1)
cdata = cdata[!cdata$remove_spots,]
cdata$dropped = cdata$domain_sp %in% c("dropped.GABA","dropped.Mng","dropped.lowUMI")

# EXPLORE DROPPED SPOTS #

## Spots dropped due to low UMI cluster assignment
tmp1 = mutate(cdata, lowUMI= as.factor(domain_sp=="dropped.lowUMI")) %>%
  group_by(sample_id, dx, sex, domain_ct, lowUMI, .drop=F) %>% tally(name="nobs") %>%
  group_by(sample_id, dx, sex, domain_ct) %>% 
  mutate(nobs_ct=sum(nobs)) %>% filter(lowUMI=="TRUE") %>% 
  mutate(prop_lowUMI= nobs/nobs_ct, dx=factor(dx, levels=c("NTC","MDD","BD")),
         domain_ct= factor(domain_ct, levels=c("M.V","Ast","L2.3","L4","Inb","L5","L6","Olg")))

p1 <- ggplot(tmp1, aes(x=dx, y=prop_lowUMI))+
  ggbeeswarm::geom_quasirandom(size=.5)+ylim(0,1)+
  facet_grid(cols=vars(domain_ct))+
  labs(title="Prop. of domain-CT dropped b/c low UMI domain-SP (per-sample)")+
  theme_bw()+theme(text=element_text(size=8))

## Spots dropped b/c small cluster remained after smoothing
tmp2 = mutate(cdata, dropped= as.factor(domain_sp %in% c("dropped.GABA","dropped.Mng"))) %>%
  group_by(sample_id, dx, sex, domain_ct, dropped, .drop=F) %>% tally(name="nobs") %>%
  group_by(sample_id, dx, sex, domain_ct) %>% 
  mutate(nobs_ct=sum(nobs)) %>% filter(dropped=="TRUE") %>% 
  mutate(prop_dropped= nobs/nobs_ct, dx=factor(dx, levels=c("NTC","MDD","BD")),
         domain_ct= factor(domain_ct, levels=c("M.V","Ast","L2.3","L4","Inb","L5","L6","Olg")))

p2 <- ggplot(tmp2, aes(x=dx, y=prop_dropped))+
  ggbeeswarm::geom_quasirandom(size=.5)+ylim(0,1)+
  facet_grid(cols=vars(domain_ct))+
  labs(title="Prop. of domain-CT dropped b/c GABA or Mng domain-SP (per-sample)")+
  theme_bw()+theme(text=element_text(size=8))



# PROP OF TOTAL DOMAIN-CT SPOTS #

tmp3 = group_by(cdata, sample_id, domain_ct) %>% mutate(nobs_ct=n()) %>% 
  filter(!dropped) %>%
  group_by(sample_id, dx, sex, domain_ct, nobs_ct, domain_sp) %>% tally(name="nobs") %>% 
  mutate(prop_obs=nobs/nobs_ct,
         dx=factor(dx, levels=c("NTC","MDD","BD")), sex=factor(sex, levels=c("F","M")),
         domain_ct= factor(domain_ct, levels=c("M.V","Ast","L2.3","L4","Inb","L5","L6","Olg")))

p3 <- ggplot(tmp3, aes(x=dx, y=prop_obs, color=domain_sp))+
  ggbeeswarm::geom_quasirandom(size=.5)+ylim(0,1)+
  scale_color_manual(values=cpList$smoothed.bright)+
  facet_grid(cols=vars(domain_ct))+
  labs(title="Domain-CT by domain-SP (dropped excluded)")+
  theme_bw()+theme(legend.position="none", text=element_text(size=8))



# PROP OF AST AND INB SPOTS #
ast1 <- filter(cdata, domain_ct=="Ast", !dropped) %>% 
  mutate(domain_sp= factor(domain_sp, levels=c("L1","L2","L3.4","L5","L6","WM"))) %>%
  group_by(sample_id, dx, sex, domain_ct, domain_sp, .drop=F) %>% tally(name="nobs") %>%
  mutate(dx=factor(dx, levels=c("NTC","MDD","BD")), sex= factor(sex, levels=c("F","M"))) %>%
  group_by(sample_id, domain_ct) %>% mutate(nobs_ast=sum(nobs)) %>%
  ungroup() %>% mutate(prop_ast=nobs/nobs_ast)

p4 <- ggplot(ast1, aes(x=dx, y=prop_ast, color=domain_sp))+
  ggbeeswarm::geom_quasirandom(size=.5)+ylim(0,1)+
  scale_color_manual(values=cpList$smoothed.bright)+
  facet_grid(cols=vars(domain_sp))+
  labs(title="Ast-CT spots only (dropped removed)")+
  theme_bw()+theme(legend.position="none", text=element_text(size=8))

inb1 <- filter(cdata, domain_ct=="Inb", !dropped) %>% 
  mutate(domain_sp= factor(domain_sp, levels=c("L1","L2","L3.4","L5","L6","WM"))) %>%
  group_by(sample_id, dx, sex, domain_ct, domain_sp, .drop=F) %>% tally(name="nobs") %>%
  mutate(dx=factor(dx, levels=c("NTC","MDD","BD")), sex= factor(sex, levels=c("F","M"))) %>%
  group_by(sample_id, domain_ct) %>% mutate(nobs_inb=sum(nobs)) %>%
  ungroup() %>% mutate(prop_inb=nobs/nobs_inb)

p5 <- ggplot(inb1, aes(x=dx, y=prop_inb, color=domain_sp))+
  ggbeeswarm::geom_quasirandom(size=.5)+ylim(0,1)+
  scale_color_manual(values=cpList$smoothed.bright)+
  facet_grid(cols=vars(domain_sp))+
  labs(title="Inb-CT spots only (dropped removed)")+
  theme_bw()+theme(legend.position="none", text=element_text(size=8))

# script has not been run yet
ggsave(file="plots/06_pseudobulk/domain-SP-CT/explore_domain-CT-SP_intersections.pdf",
    grid.arrange(p1, p2, p3, p4, p5, ncol=1),
    width=6, height=9
)

cat("\nReproducibility information:\n\n")
print(sessioninfo::session_info(info = c("platform", "packages", "external")))
