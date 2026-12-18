suppressMessages(library(phyloseq))
P <- "/mnt/nas-0/hydra/ubs/shared/projects/microbiome/GCATmb/"
ps <- readRDS(paste0(P,"1_preprocessing/6_post_kraken/GCAT_phyloseqobject_BEC_net.rds"))
sd <- data.frame(sample_data(ps)); cat(dim(sd), "\n"); print(colnames(sd))
tb <- function(v){ t <- table(sd[[v]], useNA="ifany"); print(cbind(n=t, pct=round(100*t/nrow(sd),1))) }
for (v in c("Sex","Exposome_urbanization","Province","Studies","Ethnicity","bmi","smoking_habit_rv","Alcohol_consumption","alcohol_epic_habit","HTA_rv24","Hypercholesterolemia_rv24","Diabetes_rv24","Stroke_rv24","Angina_rv24","Heart_attack_rv24","Cardiobascular_disease_rv24","Helicobacter_rv24","IBD","adenoma_polyp_rv24","CRC_rv24","Digestive_disease_rv24","Rinitis_rv24","EPOC_rv24","Asma_rv24","Respiratory_diseases_rv24","cancer_rv24","Psoriasis_rv24","Arthritis_rv24","Autoimmune_diseases_rv24","autoimmune_other_fw24","Lupus_fw24","med_category","antibiotics","any_drugs","last_week_probiotic","last_week_prebiotic","PC_rv24")) { if (v %in% colnames(sd)) {cat("--",v,"\n"); tb(v)} else cat("MISSING", v, "\n") }
cat("Age:"); print(summary(sd$Age)); cat("sd age", sd(sd$Age),"\n")
for (v in c("phyA_mets_week_rv","Sedentarisme_laborable_tiempo_fw","diet_score_weighted")) { x <- as.numeric(sd[[v]]); cat(v, " median", median(x,na.rm=T), " IQR", IQR(x,na.rm=T), " Q1-Q3", quantile(x,c(.25,.75),na.rm=T), " NA", sum(is.na(x)), "\n") }
w <- sd[sd$Sex=="Female",]; cat("nwomen", nrow(w), "\n")
cat("menarche mean/sd", mean(as.numeric(w$Age_st_menarche),na.rm=T), sd(as.numeric(w$Age_st_menarche),na.rm=T), "\n")
for (v in c("Oral_contraceptive_rv","Hormone_replacement_therapy_rv","Fibroadenoma_rv24","Breast_cyst_rv24","Breast_cyst_rv","Breast_other","BC_rv24","Breast_disease_rv24")) if (v %in% colnames(w)) {cat("--W",v,"\n"); t<-table(w[[v]],useNA="ifany"); print(cbind(t, round(100*t/nrow(w),1)))}
m <- sd[sd$Sex=="Male",]; t<-table(m$PC_rv24,useNA="ifany"); print(cbind(t, round(100*t/nrow(m),1)))
saveRDS(sd, "sd.rds")
