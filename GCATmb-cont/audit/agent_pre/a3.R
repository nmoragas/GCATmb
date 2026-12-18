P <- "/mnt/nas-0/hydra/ubs/shared/projects/microbiome/GCATmb/0_metadata_preprocessing/"
na <- readRDS(paste0(P,"metadata_GCATmb_NA.rds")); im <- readRDS(paste0(P,"metadata_GCATmb_imputed.rds")); pre <- readRDS(paste0(P,"metadata_GCATmb.rds"))
sd <- readRDS("sd.rds")
cat(dim(na), dim(pre), dim(im), "\n")
keep <- as.character(im$id_icobiobanc) %in% rownames(sd)
cat("in final:", sum(keep), "\n")
v <- c("bmi","Alcohol_consumption","alcohol_epic_habit","smoking_habit_rv","Ethnicity","Sedentarisme_laborable_tiempo_fw","antibiotics","any_drugs","last_week_prebiotic","last_week_probiotic","diet_score_weighted","med_category","Age_st_menarche","Age_st_menopause_rv","Hormone_replacement_therapy_rv","phyA_mets_week_rv","Studies")
pre2 <- pre[match(im$id_icobiobanc, pre$id_icobiobanc),]
r <- t(sapply(v, function(x) c(NA1300=sum(is.na(pre2[[x]])), NA1292=sum(is.na(pre2[[x]][keep])), pct1292=round(100*mean(is.na(pre2[[x]][keep])),2), NAafter=sum(is.na(im[[x]][keep])))))
print(r)
cat("all NA counts in pre (1292 subset) >0:\n"); z <- colSums(is.na(pre2[keep,])); print(z[z>0])
cat("Studies levels pre:\n"); print(table(pre2$Studies[keep], useNA="ifany"))
cat("diet_data_quality vs NA diet:\n"); print(table(pre2$diet_data_quality[keep], is.na(pre2$diet_score_weighted[keep]), useNA="ifany"))
# 1300-level tables
for (x in c("Province","bmi","cancer_rv24","Respiratory_diseases_rv24","Rinitis_rv24","Asma_rv24","med_category","last_week_probiotic")) {cat("--1300",x,"\n"); print(table(im[[x]],useNA="ifany"))}
cat("HRT/BC women 1300:\n"); w<-im[im$Sex=="Female",]; print(table(w$Hormone_replacement_therapy_rv)); print(table(w$BC_rv24))
# NA->No conversions
for (x in c("AINES_bl","Med_bl","Chron_rv24","Autoimmune_diseases_rv24","Respiratory_diseases_rv24","Breast_disease_rv24","Lupus_fw24","autoimmune_other_fw24")) cat(x, "NA before conv (NA.rds, 1292):", sum(is.na(na[[x]][as.character(na$id_icobiobanc) %in% rownames(sd)])), "\n")
# compare imputed final vs ps sample data
sdi <- im[match(rownames(sd), im$id_icobiobanc),]
for (x in intersect(colnames(sd), colnames(sdi))) { a<-as.character(sd[[x]]); b<-as.character(sdi[[x]]); d<-sum(!((a==b)|(is.na(a)&is.na(b))), na.rm=T)+sum(xor(is.na(a),is.na(b))); if(d>0) cat("diff", x, d, "\n") }
