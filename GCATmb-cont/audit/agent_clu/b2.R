P <- "/mnt/nas-0/hydra/ubs/shared/projects/microbiome/GCATmb/"
d <- readRDS(paste0(P,"6_clusters/data_sample_cluster.rds"))
h <- readRDS(paste0(P,"5_healthy_mb/heatlhy_score.rds")); g <- readRDS(paste0(P,"6_clusters/GMHI_score_inGCAT.rds")); cc <- readRDS(paste0(P,"5_healthy_mb/cci_results.rds"))
cat(identical(rownames(d),rownames(h)), identical(rownames(d),rownames(g)), identical(rownames(d),rownames(cc)),"\n")
d$unheatlhy_score <- h$unheatlhy_score; d$GMHI_score <- g$GMHI; d$chalson_score <- cc$SCORE_FINAL
v <- c("Sex", "Age","bmi","Studies","Exposome_urbanization","Ethnicity","Cardiobascular_disease_rv24","Digestive_disease_rv24","Diabetes_rv24","Autoimmune_diseases_rv24","Respiratory_diseases_rv24","cancer_rv24","HTA_rv24","Hypercholesterolemia_rv24","phyA_mets_week_rv","Sedentarisme_laborable_tiempo_fw","diet_score_weighted","Alcohol_consumption","smoking_habit_rv","Breast_disease_rv24","antibiotics","last_week_prebiotic","last_week_probiotic","med_category","unheatlhy_score","GMHI_score","chalson_score")
p <- sapply(v, function(x) { z <- d[[x]]; if (is.numeric(z) && length(unique(z))>2) kruskal.test(z ~ d$Cluster_aju)$p.value else suppressWarnings(chisq.test(table(z, d$Cluster_aju))$p.value) })
res <- data.frame(p=signif(p,3), q=signif(p.adjust(p,"fdr"),3), q_noCCI=c(signif(p.adjust(p[v!="chalson_score"],"fdr"),3),NA))
print(res)
for (x in c("unheatlhy_score","GMHI_score")) print(tapply(d[[x]], d$Cluster_aju, function(z) round(c(mean(z),sd(z)),2)))
cat("Unhealthy pairwise wilcox:\n"); print(pairwise.wilcox.test(d$unheatlhy_score, d$Cluster_aju, p.adjust.method="BH"))
print(pairwise.wilcox.test(d$GMHI_score, d$Cluster_aju, p.adjust.method="BH"))
# physical activity: ANOVA vs KW
print(summary(aov(phyA_mets_week_rv ~ Cluster_aju, d)))
print(pairwise.wilcox.test(d$phyA_mets_week_rv, d$Cluster_aju, p.adjust.method="BH"))
# breast disease women only
w <- d$Sex=="Female"; print(table(d$Breast_disease_rv24[w], d$Cluster_aju[w])); print(table(d$Breast_disease_rv24, d$Sex))
