suppressMessages({library(phyloseq); library(vegan); library(readxl)})
P <- "/mnt/nas-0/hydra/ubs/shared/projects/microbiome/GCATmb/"
d <- readRDS(paste0(P,"6_clusters/data_sample_cluster.rds"))
ra <- readRDS(paste0(P,"4_diversity_analysis/0_data_transformation/0_rarefaction/ps_rarefied_GCAT_BEC_specie.rds"))
ab <- as(otu_table(ra),"matrix"); if (taxa_are_rows(ra)) ab <- t(ab)
f <- d; f$shannon <- diversity(ab,"shannon"); f$chao1 <- apply(round(ab),1,function(x){s1<-sum(x==1);s2<-sum(x==2);sum(x>0)+ if(s2>0) s1^2/(2*s2) else s1*(s1-1)/2})
f$bmi <- factor(f$bmi, levels=c("Normal / Underweight","Overweight","Obese")); f$smoking_habit_rv <- factor(f$smoking_habit_rv, levels=c("non smoker","ex-smoker","smoker"))
f$med_category <- factor(f$med_category, levels=c("No medication","Non-antibiotic medication","Antibiotics"))
f$Studies_trend <- as.numeric(factor(f$Studies, levels=c("Without / Primary studies","Secondary / Professional studies","University studies")))
f$phyA_mets_week_rv <- f$phyA_mets_week_rv/sd(f$phyA_mets_week_rv); f$diet_score_weighted <- f$diet_score_weighted/sd(f$diet_score_weighted)
vv <- c("bmi","Studies_trend","Digestive_disease_rv24","HTA_rv24","phyA_mets_week_rv","smoking_habit_rv","diet_score_weighted","med_category")
for (cl in levels(f$Cluster_aju)) for (ix in c("shannon","chao1")) { df <- f[f$Cluster_aju==cl,]; m <- lm(as.formula(paste(ix,"~",paste(vv,collapse="+"))), df); s <- step(m, trace=0)
 cat(cl, ix, "R2full", round(summary(m)$r.squared,3), "R2step", round(summary(s)$r.squared,3), "vars:", attr(terms(s),"term.labels"), "\n")}
fl <- "/mnt/nas-0/hydra/ubs/shared/projects/microbiome/GCATmb/article/1_descriptive/Tables_GCATmb_v6.xlsx"
for (sh in c("Supplementary Table 7","Supplementary Table 8","Supplementary Table 9")) {x <- suppressMessages(read_excel(fl, sh, col_names=FALSE)); cat("\n==",sh,"\n"); print(as.data.frame(x)[1:min(30,nrow(x)),1:min(8,ncol(x))])}
