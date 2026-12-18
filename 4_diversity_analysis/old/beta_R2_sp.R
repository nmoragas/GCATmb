setwd("/mnt/hydra/ubs/shared/projects/microbiome/GCATmb/4_diversity_analysis")

library(phyloseq)
library(zCompositions)
library(compositions)
library(vegan)
library(microbiome)
library(ggplot2)
library(ggrepel)
library(tibble)

BiocManager::install("RVAideMemoire")
library(RVAideMemoire)



data_dir <- "/mnt/hydra/ubs/shared/projects/microbiome/GCATmb/4_diversity_analysis/0_data_transformation/0_rarefaction/"


##########################
#       load data
##########################

## a modificar segons interes:
abund_rare<-readRDS(paste0(data_dir,"ps_rarefied_GCAT_BEC_specie.rds"))
clr_abund<-readRDS("0_data_transformation/clr_species_BEC.rds")





##########################
# DATA PREPARATION
##########################


# VARIABLES
covariates <- data.frame(sample_data(abund_rare))



covariates2 <- covariates[,c(2,3,5,6,8,13:18, 20:34, 36:51)]


# Convert columns to character and replace NA with "No" in one go
columns_to_modify <- c("Digestive_disease", "normal_breast", "Fibroadenoma", 
                       "Breast_cyst", "Breast_other", "Breast_disease", 
                       "PC", "Autoimmune_diseases", "Respiratory_diseases")

covariates2[columns_to_modify] <- lapply(covariates2[columns_to_modify], function(x) {
  x <- as.character(x)  # Convert to character
  x[is.na(x)] <- "No"   # Replace NAs with "No"
  return(x)
})


# modificar dades:
## a fer per separat
## Studies (basic, vs, Higher )
covariates2$Studies <- as.character(covariates2$Studies)
covariates2$Studies[covariates2$Studies == "Primary studies"] <- "Basic_education"
covariates2$Studies[covariates2$Studies == "Secondary studies"] <- "Basic_education"
covariates2$Studies[covariates2$Studies == "Sixth Form"] <- "Intermediate_education"
covariates2$Studies[covariates2$Studies == "Professional education"] <- "Intermediate_education"
covariates2$Studies <- factor(covariates2$Studies, levels = c("Basic_education", "Higher education",  "Intermediate_education") )

## Exposome_urbanization cities vs rural
covariates2$Exposome_urbanization <- as.character(covariates2$Exposome_urbanization)
covariates2$Exposome_urbanization <- factor(covariates2$Exposome_urbanization, levels = c("Cities", "Rural_areas" ,"Semidense_area" ) )


## Ethnicity (fer per a "Hispanic/Latin" vs  "White/Caucasian")
covariates2$Ethnicity <- factor(covariates2$Ethnicity, levels = c("White/Caucasian", "Hispanic/Latin", "Black", "Other") )


## Smoking_status (current vs never) - ok
covariates2$Smoking_status <- factor(covariates2$Smoking_status, levels = c("Current","Never", "Former" ) )


## Alcohol_consumption (current vs never) - ok
covariates2$Alcohol_consumption <- factor(covariates2$Alcohol_consumption, levels = c("Current", "never or < 1/month", "Former") )

## Mediterranean_diet (High - Low)
covariates2$Mediterranean_diet <- factor(covariates2$Mediterranean_diet, levels = c("High", "Low", "Medium") )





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




saveRDS(matrix_permanova, "result_beta_R2_BEC_sp.rds")



