suppressMessages({library(phyloseq); library(vegan)})
P <- "/mnt/nas-0/hydra/ubs/shared/projects/microbiome/GCATmb/4_diversity_analysis/"
c3 <- readRDS(paste0(P,"covariates3.rds")); clr <- readRDS(paste0(P,"0_data_transformation/clr_species_BEC.rds"))
cat("order identical clr vs covariates3:", identical(rownames(clr), rownames(c3)), "\n")
rr <- readRDS(paste0(P,"0_data_transformation/0_rarefaction/ps_rarefied_GCAT_BEC_specie.rds"))
ab <- t(as(otu_table(rr),"matrix")); cat("rare vs cov order:", identical(rownames(ab), rownames(c3)), "\n")
sh <- diversity(ab, "shannon"); ch <- apply(round(ab),1,function(x){x<-x[x>0]; sum(x>0)+sum(x==1)^2/(2*sum(x==2))})
for (v in c("med_category","smoking_habit_rv","Alcohol_consumption","Exposome_urbanization","Ethnicity")) {
  f <- factor(c3[[v]]); cat("==",v," levels:", levels(f), "\n")
  a <- lm(sh~f); b <- lm(ch~f)
  print(round(summary(a)$coefficients[-1,c(1,4)],5)); cat(" global F p shannon", signif(anova(a)$`Pr(>F)`[1],3), " chao", signif(anova(b)$`Pr(>F)`[1],3), "\n")
  print(round(summary(b)$coefficients[-1,c(1,4)],5))
}
