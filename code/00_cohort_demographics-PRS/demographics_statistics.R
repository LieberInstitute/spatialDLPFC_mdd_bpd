set.seed(123)

demo = read.csv("raw-data/sample_info/n119_demographics.csv", row.names=1)

sink("processed-data/00_cohort_demographics-PRS/cohort_demographics.txt", append=FALSE, split=TRUE)

#chisq
cat("\n\nChi-squared of dx on smoking status...\n")
M = table(demo[,c("dx","Smoking")])
(Xsq <- chisq.test(M))

#lm
cat("\n\nLinear regression of dx*sex on donor covars...")
cat("\n>>> Age...\n")
m1 = lm(age ~ dx*sex, data=demo)
summary(m1)

cat("\n>>> BMI...\n")
m2 = lm(BMI ~ dx*sex, data=demo)
summary(m2)

cat("\n>>> RIN...\n")
m3 = lm(RIN ~ dx*sex, data=demo)
summary(m3)

cat("\n>>> PMI...\n")
m4 = lm(PMI ~ dx*sex, data=demo)
summary(m4)

# colinearity of continuous demographics
cat("\nCorrelation of donor-level variables...\n")
cor1 = cor(demo[,c("age","RIN","BMI")])
cor1[cor1==1] = NA

print(signif(cor1, digits=3))

sink() # turn off demographics report 