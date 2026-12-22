suppressPackageStartupMessages({
	library(dplyr)
	library(ggplot2)
	library(gridExtra)
})
set.seed(123)

source("code/00_cohort_demographics-PRS/PRS_modeling.R")

# load for plottings
mdd.df = read.csv(paste0("raw-data/PRS/PRS_","MDD",".csv"))
bd.df = read.csv(paste0("raw-data/PRS/PRS_","Bipolar",".csv"))
stopifnot(identical(mdd.df$IID, bd.df$IID))

demo = read.csv("raw-data/sample_info/n119_demographics.csv", row.names=1)

cat("\nTop thresholded PRS correlations...\n")
round(cor(mdd.df[,2:5], bd.df[,2:5]), 3)

# logistic regression model for prsMDD
prsMDD = prs_wrapper("MDD")
saveRDS(prsMDD, "processed-data/00_cohort_demographics-PRS/glm-binomial_MDD-PRS_predicting-dxMDD-dxBD-dxAny.rda")
pmtx = sapply(prsMDD, getPval)
cat("\nprsMDD...\n")
print(round(pmtx,3))
t(round(apply(pmtx, MARGIN=1, FUN=p.adjust, method="BH"),3))


# logistic regression model for prsBPD
prsBD = prs_wrapper("Bipolar")
saveRDS(prsBD, "processed-data/00_cohort_demographics-PRS/glm-binomial_BD-PRS_predicting-dxMDD-dxBD-dxAny.rda")
pmtx = sapply(prsBD, getPval)
cat("\nprsBD...\n")
print(round(pmtx,3))
t(round(apply(pmtx, MARGIN=1, FUN=p.adjust, method="BH"),3))


cat("\nReproducibility information:\n\n")
print(sessioninfo::session_info(info = c("platform", "packages", "external")))
