setwd("/mnt/hydra/ubs/shared/projects/microbiome/GCATmb/4_diversity_analysis")

library(phyloseq)
library(zCompositions)
library(compositions)
library(vegan)
library(microbiome)
library(ggplot2)
library(ggrepel)



data_dir <- "/mnt/hydra/ubs/shared/projects/microbiome/GCATmb/4_diversity_analysis/0_data_transformation/0_rarefaction/"


##########################
#       load data
##########################

## a modificar segons interes:

# abund_rare<-readRDS(paste0(data_dir,"ps_rarefied_GCAT_phylum.rds"))
# abund_rare<-readRDS(paste0(data_dir,"ps_rarefied_GCAT_family.rds"))
abund_rare<-readRDS(paste0(data_dir,"ps_rarefied_GCAT_genus.rds"))
# abund_rare<-readRDS(paste0(data_dir,"ps_rarefied_GCAT_specie.rds"))


#clr_abund<- readRDS("0_data_transformation/clr_phylum.rds")
# clr_abund<-readRDS("0_data_transformation/clr_family.rds")
clr_abund<-readRDS("0_data_transformation/clr_genus.rds")
# clr_abund<-readRDS("0_data_transformation/clr_species.rds")





##########################
# Preparació covariables
##########################
covariates <- data.frame(sample_data(abund_rare))

## TENSION ARTERIAL

tensioarterial <- read.table("/mnt/typhon/data/GCAT/GCAT_Freeze_September2022/bl/ta_nivell1.csv", sep=";", header = T)  
tensioarterial$entity_id <-gsub("^=E","E", tensioarterial$entity_id)

table(tensioarterial$entity_id %in% covariates$entity_id)
tensioarterial <- tensioarterial[tensioarterial$entity_id %in% covariates$entity_id,]

## ordenar
identical(tensioarterial$entity_id , covariates$entity_id)
tensioarterial <- tensioarterial[match(covariates$entity_id, tensioarterial$entity_id),]


rownames(tensioarterial) <- rownames(covariates)

table(tensioarterial$hypertension)
table(is.na(tensioarterial$hypertension))




# VARIABLES PREPARATION

covariates_binaries <- covariates[c(2,13,14,20:32, 36:51)]


# no=0, yes=1 / male=0 - Female=1

covariates_binaries$adenoma_polyp <- as.character(covariates_binaries$adenoma_polyp)
covariates_binaries$adenoma_polyp[covariates_binaries$adenoma_polyp == "no"] <- "No"
covariates_binaries$adenoma_polyp[covariates_binaries$adenoma_polyp == "yes"] <- "Yes"



covariates_binaries$cancer <- as.character(covariates_binaries$cancer)
covariates_binaries$cancer[covariates_binaries$cancer == "no"] <- "No"
covariates_binaries$cancer[covariates_binaries$cancer == "yes"] <- "Yes"


covariates_binaries$Sex <- as.character(covariates_binaries$Sex)
covariates_binaries$Sex[covariates_binaries$Sex == "Female"] <- 1
covariates_binaries$Sex[covariates_binaries$Sex == "Male"] <- 0



# no=0, yes=1 / male=0 - Female=1
covariates_binaries[] <- lapply(covariates_binaries, function(x) ifelse(x == "No", 0, x))
covariates_binaries <- as.data.frame(lapply(covariates_binaries, type.convert, as.is = TRUE))
covariates_binaries[] <- lapply(covariates_binaries, function(x) ifelse(x == "Yes", 1, x))
covariates_binaries <- as.data.frame(lapply(covariates_binaries, type.convert, as.is = TRUE))
covariates_binaries[] <- lapply(covariates_binaries, function(x) ifelse(is.na(x), 0, x))
covariates_binaries <- as.data.frame(lapply(covariates_binaries, type.convert, as.is = TRUE))

covariates_binaries$hypertension <- tensioarterial$hypertension





################################
#      alpha/beta DIVERSITY - binary variables
################################




# LOOP CALCUL

# Inicialitzar un dataframe buit per emmagatzemar els resultats
result_table <- data.frame()

# Obtenir la matriu d'abundàncies i calcular els índexs 




## ALPHA DIVERSITY
abund <- t(otu_table(abund_rare))
shannon_index <- diversity(abund, index = "shannon")
chao1_index <- apply(round(abund), 1, fossil::chao1)



## BETA DIVERSITY
#calcul beta diversity - eucleadean distance


clr_dist <- vegan::vegdist(clr_abund, method = "euclidean") 
#K_abund  <- Linear(clr_abund,cos.norm = F)



# Bucle per cada variable de covariates
for (var_name in colnames(covariates_binaries)) {
  # Crear el dataframe temporal amb la variable actual
  data <- data.frame(var = covariates_binaries[[var_name]], shannon = shannon_index, Chao = chao1_index)
  
  
  
  # ALPHA DIVERSITY  
  # Wilcoxon test per Shannon
  wilcox_result_shan <- wilcox.test(shannon ~ var, data)
  p_value_shannon <- wilcox_result_shan$p.value
  
  # Wilcoxon test per Chao1
  wilcox_result_chao <- wilcox.test(Chao ~ var, data)
  p_value_chao <- wilcox_result_chao$p.value
  
  
  # BETA DIVERSITY
  # permanova <- pairwise.perm.manova(clr_dist, covariates_binaries[[var_name]],nperm=1000, p.method = "fdr")
  # pairwise.adonis(euclidean_dist_specie, factors = meta_data$AgeGroup, p.adjust.m = "bonferroni")
  # p_value_permanova <- permanova$p.value
  
  res_adonis<-adonis2(clr_dist ~ factor(covariates_binaries[[var_name]]) ,p.adjust.m = "fdr",permutations=9999) 
  p.value_adonis <- res_adonis$`Pr(>F)`[1]
  
  
  
  
  # SPEARMAN CORRELATION  
  # Convertir la variable a numèrica
  data$var_numeric <- as.numeric(factor(data$var))
  
  # Calcular la correlació de Spearman per Shannon
  spearman_result <- cor.test(data$var_numeric, data$shannon, method = "spearman")
  correlation_spearman <- spearman_result$estimate
  p_value_spearman <- spearman_result$p.value
  
  
  # DF FINAL  
  # Afegir els resultats al dataframe final
  result_table <- rbind(result_table, data.frame(
    Variable = var_name,
    pvalue_shannon = p_value_shannon,
    pvalue_chao = p_value_chao,
    pvalue_adonis = p.value_adonis,
    correlation_spearman = correlation_spearman,
    p_value_spearman = p_value_spearman
  ))
}



saveRDS(result_table, "result_table_genus.rds")
#saveRDS(result_table, "result_table_XXX.rds")


