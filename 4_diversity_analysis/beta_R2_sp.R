setwd("/mnt/hydra/ubs/shared/projects/microbiome/GCATmb/4_diversity_analysis")

library(phyloseq)
library(zCompositions)
library(compositions)
library(vegan)
library(microbiome)
library(ggplot2)
library(ggrepel)
library(tibble)



if (!dir.exists("~/Rlibs")) dir.create("~/Rlibs", recursive = TRUE)
.libPaths("~/Rlibs")


BiocManager::install("RVAideMemoire")
library(RVAideMemoire)



data_dir <- "/mnt/hydra/ubs/shared/projects/microbiome/GCATmb/4_diversity_analysis/0_data_transformation/0_rarefaction/"


##########################
#       load data
##########################

## a modificar segons interes:
abund_rare<-readRDS(paste0(data_dir,"ps_rarefied_GCAT_BEC_specie.rds"))
clr_abund<-readRDS("0_data_transformation/clr_species_BEC.rds")
covariates2 <- readRDS("covariates3.rds")




##########################
# DATA PREPARATION
##########################


## Exposome_urbanization cities vs rural
covariates2$Exposome_urbanization <- as.character(covariates2$Exposome_urbanization)
covariates2$Exposome_urbanization <- factor(covariates2$Exposome_urbanization, levels = c("Cities", "Rural_areas" ,"Semidense_area" ) )


## Ethnicity (fer per a "Hispanic/Latin" vs  "White/Caucasian")
covariates2$Ethnicity <- factor(covariates2$Ethnicity, levels = c("White/Caucasian", "Hispanic/Latin", "Other") )


## Smoking_status (current vs never) - ok
covariates2$smoking_habit_rv <- factor(covariates2$smoking_habit_rv, levels = c("smoker","non smoker", "ex-smoker" ) )


## Alcohol_consumption (current vs never) - ok
covariates2$Alcohol_consumption <- factor(covariates2$Alcohol_consumption, levels = c("Current", "never or < 1/month", "Former") )





#####################################################################
#         VARIANCE (R2): beta diversity - variables
#####################################################################

#Objectiu: calcular: amount of variance explained by each clinical variable in the Bray–Curtis beta-diversity measure based on PERMANOVA models.


# BETA DIVERSITY - heatmap


# 1 - calcul beta diversity - eucleadean distance 
clr_dist <- vegan::vegdist(clr_abund, method = "euclidean") 


## BETA DIVERSITY

matrix_permanova <- data_frame()

for (var_name in colnames(covariates2)) {
  # Crear el dataframe temporal amb la variable actual
  
  res_adonis<-adonis2(clr_dist ~ covariates2[[var_name]] ,p.adjust.m = "fdr",permutations=9999, parallel = 20, na.action=na.omit) 
  # res_perma <- pairwise.perm.manova(clr_dist, covariates2$Smoking_status,nperm=1000, p.method = "fdr")
  
  matrix_permanova <- rbind(matrix_permanova,data.frame(
    Variable = var_name,
    R2_adonis = data.frame(R2= res_adonis$R2[1]),
    p_values_adonis = data.frame(p_values = res_adonis$`Pr(>F)`[1])
    
  ))
  
  
}




saveRDS(matrix_permanova, "result_beta_R2_BEC_sp_comuns2.rds")



