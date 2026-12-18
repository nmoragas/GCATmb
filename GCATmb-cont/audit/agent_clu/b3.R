suppressMessages({library(nnet); library(car); library(dplyr)})
P <- "/mnt/nas-0/hydra/ubs/shared/projects/microbiome/GCATmb/"
d <- readRDS(paste0(P,"6_clusters/data_sample_cluster.rds"))
f <- d[, c("Cluster_aju","bmi","Studies","Digestive_disease_rv24","HTA_rv24","phyA_mets_week_rv","diet_score_weighted","smoking_habit_rv","med_category")]
f$Cluster_aju <- factor(f$Cluster_aju, levels=c("High diversity","Intermediate diversity","Low diversity"))
f$bmi <- factor(f$bmi, levels=c("Normal / Underweight","Overweight","Obese"))
f$smoking_habit_rv <- factor(f$smoking_habit_rv, levels=c("non smoker","ex-smoker","smoker"))
f$med_category <- factor(f$med_category, levels=c("No medication","Non-antibiotic medication","Antibiotics"))
f$Studies_trend <- as.numeric(factor(f$Studies, levels=c("Without / Primary studies","Secondary / Professional studies","University studies")))
f$phyA_mets_week_rv <- f$phyA_mets_week_rv/sd(f$phyA_mets_week_rv); f$diet_score_weighted <- f$diet_score_weighted/sd(f$diet_score_weighted)
vars <- c("bmi","Digestive_disease_rv24","HTA_rv24","phyA_mets_week_rv","smoking_habit_rv","diet_score_weighted","med_category","Studies_trend")
m <- multinom(as.formula(paste("Cluster_aju ~", paste(vars, collapse="+"))), data=f, trace=FALSE)
print(Anova(m, type="II"))
g <- function(c1,c2){ df <- f[f$Cluster_aju %in% c(c1,c2),]; df$y <- as.integer(df$Cluster_aju==c2)
 mm <- glm(as.formula(paste("y ~", paste(vars, collapse="+"))), data=df, family=binomial)
 ci <- suppressMessages(exp(confint(mm))); data.frame(OR=round(exp(coef(mm)),2), lo=round(ci[,1],2), hi=round(ci[,2],2), p=signif(summary(mm)$coef[,4],2))[-1,]}
cat("\nHD(ref) vs LD\n"); print(g("High diversity","Low diversity"))
cat("\nHD(ref) vs ID\n"); print(g("High diversity","Intermediate diversity"))
cat("\nLD(ref) vs ID (outcome=ID)\n"); print(g("Low diversity","Intermediate diversity"))
# wald-based CIs (confint.default) for comparison of antibiotics
# check whether physical activity sd scaling uses all
