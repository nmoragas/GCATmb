P <- "/mnt/nas-0/hydra/ubs/shared/projects/microbiome/GCATmb/"
s <- readRDS(paste0(P,"4_diversity_analysis/covariates_diversity_all.rds")); d <- readRDS(paste0(P,"6_clusters/data_sample_cluster.rds")); h <- readRDS(paste0(P,"5_healthy_mb/heatlhy_score.rds"))
cat(dim(s), identical(rownames(s), rownames(d)), "\n")
dg <- ifelse(s$Helicobacter_rv24=="Yes" | s$IBD=="Yes" | s$adenoma_polyp_rv24=="Yes", "Yes", NA)
print(table(score_def=dg, table2_def=d$Digestive_disease_rv24, useNA="ifany"))
print(table(s$Digestive_disease_rv24, d$Digestive_disease_rv24, useNA="ifany"))
for (v in c("Colitis_rv24","Chron_rv24","Helicobacter_rv24","adenoma_polyp_rv24","IBD")) {cat(v,"\n"); print(table(d[[v]], d$Digestive_disease_rv24, useNA="ifany"))}
# NA counts in score inputs (non-imputed?)
vv <- c("bmi","Alcohol_consumption","smoking_habit_rv","HTA_rv24","phyA_mets_week_rv","Hypercholesterolemia_rv24","Diabetes_rv24","Cardiobascular_disease_rv24","Autoimmune_diseases_rv24","Respiratory_diseases_rv24","cancer_rv24","diet_score_weighted")
print(sapply(vv, function(v) c(NA_s=sum(is.na(s[[v]])), diff_vs_cluster=sum(as.character(s[[v]])!=as.character(d[[v]]), na.rm=T))))
print(table(s$Alcohol_consumption, useNA="ifany"))
# recompute
sc <- with(s, 2*(Cardiobascular_disease_rv24 %in% "Yes") + 2*(dg %in% "Yes") + 2*(Diabetes_rv24 %in% "Yes") + 2*(Autoimmune_diseases_rv24 %in% "Yes") + 2*(Respiratory_diseases_rv24 %in% "Yes") +
  2*((Fibroadenoma_rv24 %in% "Yes")|(Breast_cyst_rv %in% "Yes")|(Breast_other %in% "Yes")) + 3*(cancer_rv24 %in% "Yes") + (HTA_rv24 %in% "Yes") + (Hypercholesterolemia_rv24 %in% "Yes") +
  0.5*(bmi %in% "Overweight") + (bmi %in% "Obese") + ifelse(phyA_mets_week_rv<=40,1,ifelse(phyA_mets_week_rv<=65,0.5,0)) +
  0.5*(Alcohol_consumption %in% "Former") + (Alcohol_consumption %in% "Current") + (smoking_habit_rv %in% "smoker") + 0.5*(smoking_habit_rv %in% "ex-smoker"))
q <- quantile(s$diet_score_weighted, c(.25,.5), na.rm=T); sc <- sc + ifelse(s$diet_score_weighted<=q[1],1,ifelse(s$diet_score_weighted<=q[2],0.5,0))
cat("max abs diff recomputed vs saved:", max(abs(sc - h$unheatlhy_score), na.rm=T), " n diff:", sum(abs(sc-h$unheatlhy_score)>1e-9, na.rm=T), "\n")
print(colnames(h)); print(table(s$bmi, useNA="ifany"))
