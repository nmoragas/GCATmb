suppressMessages({library(MASS); library(phyloseq); library(vegan); library(dplyr)})
P <- "/mnt/nas-0/hydra/ubs/shared/projects/microbiome/GCATmb/"
d <- readRDS(paste0(P,"6_clusters/data_sample_cluster.rds"))
f <- data.frame(Cluster_aju=factor(d$Cluster_aju, levels=c("High diversity","Intermediate diversity","Low diversity")))
f$smoking_num <- c("non smoker"=-1,"ex-smoker"=0.5,"smoker"=1)[as.character(d$smoking_habit_rv)]
f$bmi_num <- c("Normal / Underweight"=-1,"Overweight"=0.5,"Obese"=1)[as.character(d$bmi)]
f$med_num <- c("No medication"=-1,"Non-antibiotic medication"=0.5,"Antibiotics"=1)[as.character(d$med_category)]
f$digestive_num <- ifelse(d$Digestive_disease_rv24=="Yes",1,-1); f$hta_num <- ifelse(d$HTA_rv24=="Yes",1,-1)
f$Studies_trend <- scale(as.numeric(factor(d$Studies, levels=c("Without / Primary studies","Secondary / Professional studies","University studies"))))[,1]
f$phyA <- scale(d$phyA_mets_week_rv)[,1]; f$diet <- scale(d$diet_score_weighted)[,1]
l <- lda(Cluster_aju ~ ., data=f); cat("orig between-group prop:", round(l$svd^2/sum(l$svd^2)*100,1), "\n")
pr <- predict(l); rot <- varimax(l$scaling); sr <- pr$x %*% rot$rotmat
v <- apply(sr,2,var); cat("rotated total-variance prop:", round(v/sum(v)*100,1), "\n")
# between-group share of rotated axes
bg <- apply(sr,2,function(z) summary(aov(z~f$Cluster_aju))[[1]][1,2]); cat("rotated between-SS prop:", round(bg/sum(bg)*100,1),"\n")
print(round(l$scaling %*% rot$rotmat,3)); print(aggregate(sr, list(f$Cluster_aju), mean))
cat("accuracy:", mean(pr$class==f$Cluster_aju), " CV acc:", mean(lda(Cluster_aju ~ ., data=f, CV=TRUE)$class==f$Cluster_aju), " majority:", max(table(f$Cluster_aju))/nrow(f), "\n")
print(table(pr$class, f$Cluster_aju))
ra <- readRDS(paste0(P,"4_diversity_analysis/0_data_transformation/0_rarefaction/ps_rarefied_GCAT_BEC_specie.rds"))
cat("rarefied nsamples", nsamples(ra), "identical order:", identical(sample_names(ra), rownames(d)), "\n")
