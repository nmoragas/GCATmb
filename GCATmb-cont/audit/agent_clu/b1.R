P <- "/mnt/nas-0/hydra/ubs/shared/projects/microbiome/GCATmb/6_clusters/"
d <- readRDS(paste0(P,"data_sample_cluster.rds"))
cat(dim(d),"\n"); print(colnames(d))
v <- c("Sex", "Age","Cluster_aju","bmi","Studies","Exposome_urbanization","Ethnicity","Cardiobascular_disease_rv24","Digestive_disease_rv24","Diabetes_rv24","Autoimmune_diseases_rv24","Respiratory_diseases_rv24","cancer_rv24","HTA_rv24","Hypercholesterolemia_rv24","phyA_mets_week_rv","Sedentarisme_laborable_tiempo_fw","diet_score_weighted","Alcohol_consumption","smoking_habit_rv","Breast_disease_rv24","antibiotics","last_week_prebiotic","last_week_probiotic","med_category")
for (x in v) { cat("\n##", x, class(d[[x]]), "NA=", sum(is.na(d[[x]])), "\n"); if (is.numeric(d[[x]])) print(tapply(d[[x]], d$Cluster_aju, function(z) round(c(mean=mean(z,na.rm=T), sd=sd(z,na.rm=T), med=median(z,na.rm=T), q1=quantile(z,.25,na.rm=T), q3=quantile(z,.75,na.rm=T)),2))) else print(table(d[[x]], d$Cluster_aju, useNA="ifany")) }
print(table(d$med_category, d$antibiotics))
grep("med|antib|_imp|imput", colnames(d), value=TRUE, ignore.case=TRUE)
