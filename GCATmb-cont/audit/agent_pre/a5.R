P <- "/mnt/nas-0/hydra/ubs/shared/projects/microbiome/GCATmb/"
m <- readRDS(paste0(P,"0_metadata_preprocessing/metadata_SCD_2024_ps.rds")); cat(dim(m),"\n"); print(colnames(m)[1:6]); print(str(m[,3:4]))
i1 <- read.table(paste0(P,"1_preprocessing/1r_enviament_2024_02_19/primer_enviement_mostres_seq_ID.txt")); i1$V1 <- gsub("B","",gsub("C","",i1$V1))
i2 <- read.table(paste0(P,"1_preprocessing/2n_enviament_2024-04-15/segon_enviement_mostres_seq_ID.txt")); i2$V2 <- gsub("B_1.fq.gz","",i2$V2)
cat(nrow(i1), nrow(i2), "\n"); print(head(i1,3)); print(head(i2,3))
b <- rbind(data.frame(id=i1$V1,batch="b1"), data.frame(id=i2$V2,batch="b2"))
cat("dup ids:", sum(duplicated(b$id)), "\n")
sd <- readRDS("sd.rds"); sd$batch <- b$batch[match(rownames(sd), b$id)]; print(table(sd$batch, useNA="ifany"))
for (v in c("Sex","Studies","Province","Exposome_urbanization","antibiotics","med_category","smoking_habit_rv","bmi","Ethnicity","Digestive_disease_rv24")) { t<-table(sd[[v]], sd$batch); cat(v, "chisq p=", signif(suppressWarnings(chisq.test(t))$p.value,3), "\n") }
for (v in c("Age","diet_score_weighted","phyA_mets_week_rv")) cat(v, "wilcox p=", signif(wilcox.test(as.numeric(sd[[v]])~sd$batch)$p.value,3), "\n")
fd <- as.Date(sd$fecal_date); print(tapply(fd, sd$batch, function(x) format(range(x,na.rm=T))))
