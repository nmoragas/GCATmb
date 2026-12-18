#------------------------------------------------#
#                                                #
#           BETA DIVERSITY                      # 
#                                                #
#------------------------------------------------#
library(zCompositions)
library(compositions)
library(vegan)
library(ecodist)
library(microbiome)
library(ggplot2)
library(ggrepel)
setwd("/mnt/hydra/ubs/shared/users/DavidBars/GCAT_metadata_inicial/phyloseq")

# Protocol Elies

ps_gcat_phylum<-readRDS("ps_gcat_phylum.rds")

ps_gcat_family<-readRDS("ps_gcat_family.rds")

ps_gcat_genus<-readRDS("ps_gcat_genus.rds")

ps_gcat_specie<-readRDS("GCAT_phyloseqobject.rds")


# Extracting otu_tables:

ph_gcat<-as.data.frame(otu_table(ps_gcat_phylum)) # We desire the samples as rows, not columns.
ph_gcat<-t(ph_gcat)

fam_gcat<-as.data.frame(otu_table(ps_gcat_family)) # We desire the samples as rows, not columns.
fam_gcat<-t(fam_gcat)

gen_gcat<-as.data.frame(otu_table(ps_gcat_genus)) # We desire the samples as rows, not columns.
gen_gcat<-t(gen_gcat)

sp_gcat<-as.data.frame(otu_table(ps_gcat_specie)) # We desire the samples as rows, not columns.
sp_gcat<-t(sp_gcat)

# Zero-imputation

zeros_phylum<-cmultRepl(ph_gcat, output = "p-counts",method = "SQ")

zeros_family<-cmultRepl(fam_gcat, output = "p-counts",method = "SQ",z.warning = 0.95)

zeros_genus<-cmultRepl(gen_gcat, output = "p-counts",method = "SQ",z.warning = 0.95)

zeros_specie<-cmultRepl(sp_gcat, output = "p-counts",method = "SQ",z.warning = 0.95)

# CLR calculation
set.seed(123)
clr_phylum<-compositions::clr(zeros_phylum)

clr_family<-compositions::clr(zeros_family)

clr_genus<-compositions::clr(zeros_genus)

clr_species<-compositions::clr(zeros_specie)

clr_phylum<-as.data.frame(clr_phylum)
clr_family<-as.data.frame(clr_family)
clr_genus<-as.data.frame(clr_genus)
clr_species<-as.data.frame(clr_species)
saveRDS(clr_phylum,"clr_phylum.rds")
saveRDS(clr_family,"clr_family.rds")
saveRDS(clr_genus,"clr_genus.rds")
saveRDS(clr_species,"clr_species.rds")


clr_phylum<- readRDS("clr_phylum.rds")
clr_family<-readRDS("clr_family.rds")
clr_genus<-readRDS("clr_genus.rds")
clr_species<-readRDS("clr_species.rds")



####################### PCA Phylum------- estic per aqui


euclidean_dist_phylum <- vegan::vegdist(clr_phylum, method = "euclidean")
euclidean_pca <- ecodist::pco(euclidean_dist_phylum)

euclidean_pca_df <- data.frame(pca1 = euclidean_pca$vectors[,1], 
                               pca2 = euclidean_pca$vectors[,2])

euclidean_distances <- data.frame(euclidean_pca$values)

euclidean_pca$values # eigenvalue for each component. This is a measure of the variance explained by each dimension.

eigenvalues<-euclidean_pca$values
sum(eigenvalues)

PCA1_varianceexplained<-round((eigenvalues[1]/sum(eigenvalues))*100,digits = 1)
PCA2_varianceexplained<-round((eigenvalues[2]/sum(eigenvalues))*100,digits=1)

# Incorporating metadata information

# Metadata
meta_data = microbiome::meta(ps_gcat_phylum) # Comando para extraer la metadata de un objeto phyloseq

# Adds the variable we later use for coloring to the data frame

euclidean_patient_status_pca_df <- cbind(euclidean_pca_df,
                                         Group = meta_data$AgeGroup)

euclidean_patient_status_pca_df <- cbind(euclidean_patient_status_pca_df,
                                         patient_id = rownames(meta_data))

# Creando el gráfico
custom_palette<-c("#7FFF00","#00bfff","#ff8c00")


euclidean_patient_status_plot <- ggplot(data = euclidean_patient_status_pca_df, 
                                        aes(x=pca1, y=pca2,
                                            color = Group, label=patient_id)) +
  geom_point(aes(colour = factor(Group)), size = 4) + 
  labs(x = "PCA1 (21.6%)",
       y = "PCA2 (12.2%)", color="Age range") + # customized here the legend title
 # geom_text_repel(data = euclidean_patient_status_pca_df , aes(pca1, pca2), size=3)+
  theme( strip.background =element_blank(), axis.text.x = element_text(angle = 0, vjust=1, hjust=0.5), panel.grid.major = element_blank(), panel.grid.minor = element_blank(), panel.background = element_blank(), axis.line = element_line(colour = "black"))+
  scale_colour_manual(values = custom_palette) 

euclidean_patient_status_plot

ggsave("PCA_gcat_phylum_groupage.jpeg", width = 8, height = 5.5, units = 'in', dpi = 300)


#### PCA Family


euclidean_dist_fam <- vegan::vegdist(clr_family, method = "euclidean")
euclidean_pca <- ecodist::pco(euclidean_dist_fam)

euclidean_pca_df <- data.frame(pca1 = euclidean_pca$vectors[,1], 
                               pca2 = euclidean_pca$vectors[,2])

euclidean_distances <- data.frame(euclidean_pca$values)

euclidean_pca$values # eigenvalue for each component. This is a measure of the variance explained by each dimension.

eigenvalues<-euclidean_pca$values
sum(eigenvalues)

PCA1_varianceexplained<-round((eigenvalues[1]/sum(eigenvalues))*100,digits = 1)
PCA2_varianceexplained<-round((eigenvalues[2]/sum(eigenvalues))*100,digits=1)


# Adds the variable we later use for coloring to the data frame

euclidean_patient_status_pca_df <- cbind(euclidean_pca_df,
                                         Group = meta_data$AgeGroup)

euclidean_patient_status_pca_df <- cbind(euclidean_patient_status_pca_df,
                                         patient_id = rownames(meta_data))

# Creando el gráfico
custom_palette<-c("#7FFF00","#00bfff","#ff8c00")


euclidean_patient_status_plot <- ggplot(data = euclidean_patient_status_pca_df, 
                                        aes(x=pca1, y=pca2,
                                            color = Group, label=patient_id)) +
  geom_point(aes(colour = factor(Group)), size = 4) + 
  labs(x = "PCA1 (8.4%)",
       y = "PCA2 (4%)", color="Age range") + # customized here the legend title
  # geom_text_repel(data = euclidean_patient_status_pca_df , aes(pca1, pca2), size=3)+
  theme( strip.background =element_blank(), axis.text.x = element_text(angle = 0, vjust=1, hjust=0.5), panel.grid.major = element_blank(), panel.grid.minor = element_blank(), panel.background = element_blank(), axis.line = element_line(colour = "black"))+
  scale_colour_manual(values = custom_palette) 

euclidean_patient_status_plot

ggsave("PCA_gcat_family_groupage.jpeg", width = 8, height = 5.5, units = 'in', dpi = 300)





#### PCA Genus


euclidean_dist_genus <- vegan::vegdist(clr_genus, method = "euclidean")
euclidean_pca <- ecodist::pco(euclidean_dist_genus)

euclidean_pca_df <- data.frame(pca1 = euclidean_pca$vectors[,1], 
                               pca2 = euclidean_pca$vectors[,2])

euclidean_distances <- data.frame(euclidean_pca$values)

euclidean_pca$values # eigenvalue for each component. This is a measure of the variance explained by each dimension.

eigenvalues<-euclidean_pca$values
sum(eigenvalues)

PCA1_varianceexplained<-round((eigenvalues[1]/sum(eigenvalues))*100,digits = 1)
PCA2_varianceexplained<-round((eigenvalues[2]/sum(eigenvalues))*100,digits=1)


# Adds the variable we later use for coloring to the data frame

euclidean_patient_status_pca_df <- cbind(euclidean_pca_df,
                                         Group = meta_data$AgeGroup)

euclidean_patient_status_pca_df <- cbind(euclidean_patient_status_pca_df,
                                         patient_id = rownames(meta_data))

# Creando el gráfico
custom_palette<-c("#7FFF00","#00bfff","#ff8c00")


euclidean_patient_status_plot <- ggplot(data = euclidean_patient_status_pca_df, 
                                        aes(x=pca1, y=pca2,
                                            color = Group, label=patient_id)) +
  geom_point(aes(colour = factor(Group)), size = 4) + 
  labs(x = "PCA1 (9.5%)",
       y = "PCA2 (4.3%)", color="Age range") + # customized here the legend title
  # geom_text_repel(data = euclidean_patient_status_pca_df , aes(pca1, pca2), size=3)+
  theme( strip.background =element_blank(), axis.text.x = element_text(angle = 0, vjust=1, hjust=0.5), panel.grid.major = element_blank(), panel.grid.minor = element_blank(), panel.background = element_blank(), axis.line = element_line(colour = "black"))+
  scale_colour_manual(values = custom_palette) 

euclidean_patient_status_plot

ggsave("PCA_gcat_genus_groupage.jpeg", width = 8, height = 5.5, units = 'in', dpi = 300)



#### PCA Specie


euclidean_dist_specie <- vegan::vegdist(clr_species, method = "euclidean")
euclidean_pca <- ecodist::pco(euclidean_dist_specie)

euclidean_pca_df <- data.frame(pca1 = euclidean_pca$vectors[,1], 
                               pca2 = euclidean_pca$vectors[,2])

euclidean_distances <- data.frame(euclidean_pca$values)

euclidean_pca$values # eigenvalue for each component. This is a measure of the variance explained by each dimension.

eigenvalues<-euclidean_pca$values
sum(eigenvalues)

PCA1_varianceexplained<-round((eigenvalues[1]/sum(eigenvalues))*100,digits = 1)
PCA2_varianceexplained<-round((eigenvalues[2]/sum(eigenvalues))*100,digits=1)


# Adds the variable we later use for coloring to the data frame

euclidean_patient_status_pca_df <- cbind(euclidean_pca_df,
                                         Group = meta_data$AgeGroup)

euclidean_patient_status_pca_df <- cbind(euclidean_patient_status_pca_df,
                                         patient_id = rownames(meta_data))

# Creando el gráfico
custom_palette<-c("#7FFF00","#00bfff","#ff8c00")


euclidean_patient_status_plot <- ggplot(data = euclidean_patient_status_pca_df, 
                                        aes(x=pca1, y=pca2,
                                            color = Group, label=patient_id)) +
  geom_point(aes(colour = factor(Group)), size = 4) + 
  labs(x = "PCA1 (7.6%)",
       y = "PCA2 (5.1%)", color="Age range") + # customized here the legend title
  # geom_text_repel(data = euclidean_patient_status_pca_df , aes(pca1, pca2), size=3)+
  theme( strip.background =element_blank(), axis.text.x = element_text(angle = 0, vjust=1, hjust=0.5), panel.grid.major = element_blank(), panel.grid.minor = element_blank(), panel.background = element_blank(), axis.line = element_line(colour = "black"))+
  scale_colour_manual(values = custom_palette) 

euclidean_patient_status_plot

ggsave("PCA_gcat_specie_groupage.jpeg", width = 8, height = 5.5, units = 'in', dpi = 300)



#######
# PERMANOVA

# Phylum
set.seed(123)

phyl_adonis<-adonis(euclidean_dist_phylum ~ AgeGroup, data=meta_data,permutations=1000)
phyl_adonis$aov.tab
# Permutation: free
# Number of permutations: 1000
# 
# Terms added sequentially (first to last)
# 
# Df SumsOfSqs MeanSqs F.Model      R2  Pr(>F)  
# AgeGroup     2       211 105.671  1.5796 0.00243 0.04296 *
#   Residuals 1297     86767  66.898         0.99757          
# Total     1299     86978                 1.00000          
# ---
#   Signif. codes:  0 ‘***’ 0.001 ‘**’ 0.01 ‘*’ 0.05 ‘.’ 0.1 ‘ ’ 1

# Therefore there are difference beetween the phylum between age groups
library(pairwiseAdonis)
pairwise.adonis(euclidean_dist_phylum, factors = meta_data$AgeGroup, p.adjust.m = "bonferroni")
# pairs Df SumsOfSqs  F.Model          R2 p.value p.adjusted sig
# 1 54-64 vs 65-73  1  82.30067 1.220380 0.001355646   0.256      0.768    
# 2 54-64 vs 43-53  1  87.39966 1.314253 0.001274348   0.196      0.588    
# 3 65-73 vs 43-53  1 165.50873 2.478360 0.003713020   0.007      0.021   .

beta_adonis_phylum <- betadisper(euclidean_dist_phylum, meta_data$AgeGroup, bias.adjust = TRUE)
permutest(beta_adonis_phylum, pairwise = TRUE, permutations = 1000)

# Permutation test for homogeneity of multivariate dispersions
# Permutation: free
# Number of permutations: 1000
# 
# Response: Distances
# Df Sum Sq Mean Sq      F N.Perm Pr(>F)
# Groups       2    5.4  2.7087 0.8266   1000 0.4106
# Residuals 1297 4250.2  3.2769                     
# 
# Pairwise comparisons:
#   (Observed p-value below diagonal, permuted p-value above diagonal)
# 43-53   54-64  65-73
# 43-53         0.37063 0.1988
# 54-64 0.36269         0.5604
# 65-73 0.22511 0.57810       

# Betadisper is not statistical significant, then the dispersions are the same, and then I can run PERMANOVA.
# Remember PERMANOVA assumes equal beta dispersion 

# Betadisper is like the levene test (test the homogeneity of variances)


# order: Betadisper not significant--> Permanova; betadisper significant-->ANOSIM (not assume equal group variances)



# Family
set.seed(123)

fam_adonis<-adonis(euclidean_dist_fam ~ AgeGroup, data=meta_data,permutations=1000)
fam_adonis$aov.tab
# Permutation: free
# Number of permutations: 1000
# 
# Terms added sequentially (first to last)
# 
# Df SumsOfSqs MeanSqs F.Model      R2   Pr(>F)    
# AgeGroup     2      3208  1604.2  1.6941 0.00261 0.000999 ***
#   Residuals 1297   1228131   946.9         0.99739             
# Total     1299   1231339                 1.00000             
# ---
#   Signif. codes:  0 ‘***’ 0.001 ‘**’ 0.01 ‘*’ 0.05 ‘.’ 0.1 ‘ ’ 1

# Therefore it seems there are difference beetween the families between age groups

pairwise.adonis(euclidean_dist_fam, factors = meta_data$AgeGroup, p.adjust.m = "bonferroni")
# pairs Df SumsOfSqs  F.Model          R2 p.value p.adjusted sig
# 1 54-64 vs 65-73  1  1432.149 1.507585 0.001674151   0.013      0.039   .
# 2 54-64 vs 43-53  1  1312.838 1.391193 0.001348851   0.038      0.114    
# 3 65-73 vs 43-53  1  2287.260 2.413345 0.003615968   0.001      0.003   *

beta_adonis_fam <- betadisper(euclidean_dist_fam, meta_data$AgeGroup, bias.adjust = TRUE)
permutest(beta_adonis_fam, pairwise = TRUE, permutations = 1000)

# Permutation test for homogeneity of multivariate dispersions
# Permutation: free
# Number of permutations: 1000
# 
# Response: Distances
# Df  Sum Sq Mean Sq      F N.Perm Pr(>F)
# Groups       2    15.5  7.7433 0.5446   1000 0.5744
# Residuals 1297 18441.3 14.2184                     
# 
# Pairwise comparisons:
#   (Observed p-value below diagonal, permuted p-value above diagonal)
# 43-53   54-64  65-73
# 43-53         0.66633 0.2857
# 54-64 0.66529         0.4386
# 65-73 0.30378 0.45385


# Genus
set.seed(123)

gen_adonis<-adonis(euclidean_dist_genus ~ AgeGroup, data=meta_data,permutations=1000)
gen_adonis$aov.tab
# Permutation: free
# Number of permutations: 1000
# 
# Terms added sequentially (first to last)
# 
# Df SumsOfSqs MeanSqs F.Model      R2   Pr(>F)    
# AgeGroup     2     17157  8578.3  1.7112 0.00263 0.000999 ***
#   Residuals 1297   6502055  5013.1         0.99737             
# Total     1299   6519212                 1.00000             
# ---
#   Signif. codes:  0 ‘***’ 0.001 ‘**’ 0.01 ‘*’ 0.05 ‘.’ 0.1 ‘ ’ 1

# Therefore it seems there are difference beetween the genus between age groups

pairwise.adonis(euclidean_dist_genus, factors = meta_data$AgeGroup, p.adjust.m = "bonferroni")
# pairs Df SumsOfSqs  F.Model          R2 p.value p.adjusted sig
# 1 54-64 vs 65-73  1  6845.074 1.360843 0.001511442   0.036      0.108    
# 2 54-64 vs 43-53  1  7877.934 1.578710 0.001530382   0.016      0.048   .
# 3 65-73 vs 43-53  1 12003.240 2.388220 0.003578456   0.001      0.003   *

beta_adonis_gen <- betadisper(euclidean_dist_genus, meta_data$AgeGroup, bias.adjust = TRUE)
permutest(beta_adonis_gen, pairwise = TRUE, permutations = 1000)

# 
# Permutation test for homogeneity of multivariate dispersions
# Permutation: free
# Number of permutations: 1000
# 
# Response: Distances
# Df Sum Sq Mean Sq      F N.Perm Pr(>F)
# Groups       2    133  66.560 1.4815   1000 0.2278
# Residuals 1297  58272  44.928                     
# 
# Pairwise comparisons:
#   (Observed p-value below diagonal, permuted p-value above diagonal)
# 43-53   54-64  65-73
# 43-53         0.62837 0.1169
# 54-64 0.64827         0.1598
# 65-73 0.10308 0.15728 



# Specie
set.seed(123)

sp_adonis<-adonis(euclidean_dist_specie ~ AgeGroup, data=meta_data,permutations=1000)
sp_adonis$aov.tab
# Permutation: free
# Number of permutations: 1000
# 
# Terms added sequentially (first to last)
# 
# Df SumsOfSqs MeanSqs F.Model      R2   Pr(>F)    
# AgeGroup     2     98779   49390  1.8541 0.00285 0.000999 ***
#   Residuals 1297  34549937   26638         0.99715             
# Total     1299  34648717                 1.00000             
# ---
#   Signif. codes:  0 ‘***’ 0.001 ‘**’ 0.01 ‘*’ 0.05 ‘.’ 0.1 ‘ ’ 1
# Therefore it seems there are difference beetween the species between age groups

pairwise.adonis(euclidean_dist_specie, factors = meta_data$AgeGroup, p.adjust.m = "bonferroni")
# pairs Df SumsOfSqs  F.Model          R2 p.value p.adjusted sig
# 1 54-64 vs 65-73  1  34660.13 1.295267 0.001438713   0.043      0.129    
# 2 54-64 vs 43-53  1  49869.57 1.881925 0.001823779   0.001      0.003   *
#   3 65-73 vs 43-53  1  68543.63 2.568080 0.003846918   0.001      0.003   *

beta_adonis_sp <- betadisper(euclidean_dist_specie, meta_data$AgeGroup, bias.adjust = TRUE)
permutest(beta_adonis_sp, pairwise = TRUE, permutations = 1000)

# 
# Permutation test for homogeneity of multivariate dispersions
# Permutation: free
# Number of permutations: 1000
# 
# Response: Distances
# Df Sum Sq Mean Sq      F N.Perm  Pr(>F)  
# Groups       2    982  491.25 2.8714   1000 0.05694 .
# Residuals 1297 221898  171.09                        
# ---
#   Signif. codes:  0 ‘***’ 0.001 ‘**’ 0.01 ‘*’ 0.05 ‘.’ 0.1 ‘ ’ 1
# 
# Pairwise comparisons:
#   (Observed p-value below diagonal, permuted p-value above diagonal)
# 43-53    54-64  65-73
# 43-53          0.379620 0.0210
# 54-64 0.388286          0.0689
# 65-73 0.021512 0.067682   






################################################################################
###########################  REDUNDANCY ANALYSIS (RDA)  ########################
################################################################################

# The numerical data in metadata must be logtransformed
# However only exists the Age as numerical, but I will remove for performing RDA
# analysis because we have the AgeGroup variable.

metadata_rda<-meta_data[,-3]

# REMEMBER: Constraints can be applied using both continuous and categorical variables, the 
# latter being converted to dummy variables. Llibre que tenim de Greenacre.

# En el nostre cas tot és categorical. 

metadata_dummy<-metadata_rda

# First of all I remove categorical variables that we are not interested in.

metadata_dummy<-metadata_dummy[,-c(1,6,8:11)]
metadata_dummy <- tibble::rownames_to_column(metadata_dummy, var = "sample_id")


library(fastDummies)

metadata_dummy<-dummy_cols(metadata_dummy, select_columns = "Sex")
metadata_dummy<-dummy_cols(metadata_dummy, select_columns = "AgeGroup")
metadata_dummy<-dummy_cols(metadata_dummy, select_columns = "BMI")
metadata_dummy<-dummy_cols(metadata_dummy, select_columns = "Studies")
metadata_dummy<-dummy_cols(metadata_dummy, select_columns = "Exposome_urbanization")

metadata_dummy<-dplyr::select(metadata_dummy,-c(2:6))

# The BMI, exists samples with NA that will take us problems. there are 5 samples.

# Vull eliminar les 5 mostres que tenen a la variable BMI_NA un valor de 1.

metadata_dummy<-metadata_dummy[metadata_dummy$BMI_NA !=1,]

# Remove BMI_NA variable:

metadata_dummy<-dplyr::select(metadata_dummy,-c(11))

rownames(metadata_dummy)<-metadata_dummy$sample_id
metadata_dummy<-metadata_dummy[,-1]

library(easyCODA) # llibre greenacre pag107

phylum<- as.data.frame(otu_table(ps_gcat_phylum))

phylum<-t(phylum)

set.seed(123)
x_no0<-cmultRepl(phylum, output = "p-counts",method="SQ")

# Establishing the sum constraint (Greenacre's book)

x_no0<- x_no0/apply(x_no0,1,sum)

head(rowSums(x_no0))



resultsRDA <- RDA(clr_data, cov=metadata_dummy)
# Error in one %*% t(rm) %*% Z : non-conformable arguments

# ChatGPT tells me that could be that metadata_dummy should be a dataframe with the same number of rows than CLR(x_no0).
#Això no es veritat perquè hem tret els 5 valors i aquí molt possiblement estarà el problema.

rows_to_remove<-setdiff(rownames(metadata_rda), rownames(metadata_dummy))

# [1] "-1907098863" "-351194580"  "-634809115"  "-682509298"  "390806968"

# Identify rows to keep
rows_to_keep <- setdiff(rownames(metadata_rda), rows_to_remove)


phylum<- as.data.frame(otu_table(ps_gcat_phylum))

phylum<-t(phylum)

phylum<-phylum[rows_to_keep,]

# Only mantains the Phylum

# Extract the first part of each column name
colnames(phylum) <- sub("^(.*?);.*$", "\\1", colnames(phylum))

set.seed(123)
x_no0<-cmultRepl(phylum, output = "p-counts",method="SQ")

x_no0<- x_no0/apply(x_no0,1,sum)

head(rowSums(x_no0))

resultsRDA <- RDA(CLR(x_no0), cov=metadata_dummy) # Funciona ara sí. era el problema del nombre de mostres

diagnosis <- as.numeric(factor(metadata_rda$AgeGroup))
diagnosis.names <-c("43-53", "54-64", "65-73")

colcat <-c("#68228B","#7FFF00","#00bfff")

jpeg("RDA_allspecies.jpeg", width = 8, height = 5.5, units = 'in', res = 300)
par(mar=c(3.5,3.3,2.5,2.5), font.lab=2, mgp=c(2,0.5,0), cex.axis=0.8)
PLOT.RDA(resultsRDA, map="symmetric", colrows = colcat[diagnosis] , colcats=colcat, rescale =1,
         indcat = 1:18, pchrows = rep(19, nrow(x_no0)), cexs = c(0.8,0.8,0.8), fonts = c(2,4,2))
           
legend("bottomright", legend = c("43-53","54-64", "65-73"), pch=19, col = colcat, text.col=colcat, text.font = 1)

dev.off()

#################################################################################################
#

####### FAMILY

library(easyCODA) # llibre greenacre pag107

family<- as.data.frame(otu_table(ps_gcat_family))

family<-t(family)
family<-family[rows_to_keep,]
set.seed(123)
x_no0<-cmultRepl(family, output = "p-counts",method="SQ", z.warning = 0.95)

# Establishing the sum constraint (Greenacre's book)

x_no0<- x_no0/apply(x_no0,1,sum)

head(rowSums(x_no0))



# Only mantains the Phylum

# Maintain only the family in colnames

library(stringr)

# Example column name
colnames_family <- colnames(family)

# Split the string by semicolons
split_strings <- str_split(colnames_family, ";")

# Extract the substring between the third and fourth semicolons
extracted_strings <- sapply(split_strings, function(x) x[4])

colnames(family)<-extracted_strings


resultsRDA <- RDA(CLR(x_no0), cov=metadata_dummy) # Funciona ara sí. era el problema del nombre de mostres

diagnosis <- as.numeric(factor(metadata_rda$AgeGroup))
diagnosis.names <-c("43-53", "54-64", "65-73")

colcat <-c("#68228B","#7FFF00","#00bfff")

jpeg("RDA_allfamilies.jpeg", width = 8, height = 5.5, units = 'in', res = 300)
par(mar=c(3.5,3.3,2.5,2.5), font.lab=2, mgp=c(2,0.5,0), cex.axis=0.8)
PLOT.RDA(resultsRDA, map="symmetric", colrows = colcat[diagnosis] , colcats=colcat, rescale =1,
         indcat = 1:18, pchrows = rep(19, nrow(x_no0)), cexs = c(0.8,0.8,0.8), fonts = c(2,4,2))

legend("bottomright", legend = c("43-53","54-64", "65-73"), pch=19, col = colcat, text.col=colcat, text.font = 1)

dev.off()



####### GENUS

library(easyCODA) # llibre greenacre pag107

genus<- as.data.frame(otu_table(ps_gcat_genus))

genus<-t(genus)
genus<-genus[rows_to_keep,]
set.seed(123)
x_no0<-cmultRepl(genus, output = "p-counts",method="SQ", z.warning = 0.95)

# Establishing the sum constraint (Greenacre's book)

x_no0<- x_no0/apply(x_no0,1,sum)

head(rowSums(x_no0))





# Maintain only the genus in colnames

library(stringr)

# Example column name
colnames_genus <- colnames(genus)

# Split the string by semicolons
split_strings <- str_split(colnames_genus, ";")

# Extract the substring between the third and fourth semicolons
extracted_strings <- sapply(split_strings, function(x) x[5])

colnames(genus)<-extracted_strings

###### ara ho vol per x_no0

colnames_genus <- colnames(x_no0)

split_strings <- str_split(colnames_genus, ";")

extracted_strings <- sapply(split_strings, function(x) x[5])

colnames(x_no0)<-extracted_strings

resultsRDA <- RDA(CLR(x_no0), cov=metadata_dummy) # Funciona ara sí. era el problema del nombre de mostres

diagnosis <- as.numeric(factor(metadata_rda$AgeGroup))
diagnosis.names <-c("43-53", "54-64", "65-73")

colcat <-c("#68228B","#7FFF00","#00bfff")

jpeg("RDA_allgenus.jpeg", width = 8, height = 5.5, units = 'in', res = 300)
par(mar=c(3.5,3.3,2.5,2.5), font.lab=2, mgp=c(2,0.5,0), cex.axis=0.8)
PLOT.RDA(resultsRDA, map="symmetric", colrows = colcat[diagnosis] , colcats=colcat, rescale =1,
         indcat = 1:18, pchrows = rep(19, nrow(x_no0)), cexs = c(0.8,0.8,0.8), fonts = c(2,4,2))

legend("bottomright", legend = c("43-53","54-64", "65-73"), pch=19, col = colcat, text.col=colcat, text.font = 1)

dev.off()



####### SPECIE

library(easyCODA) # llibre greenacre pag107

specie<- as.data.frame(otu_table(ps_gcat_specie))

specie<-t(specie)
specie<-specie[rows_to_keep,]
set.seed(123)
x_no0<-cmultRepl(specie, output = "p-counts",method="SQ", z.warning = 0.95)

# Establishing the sum constraint (Greenacre's book)

x_no0<- x_no0/apply(x_no0,1,sum)

head(rowSums(x_no0))





# Maintain only the specie in colnames

library(stringr)

# Example column name
colnames_specie <- colnames(specie)

# Split the string by semicolons
split_strings <- str_split(colnames_specie, ";")

# Extract the substring between the third and fourth semicolons
extracted_strings <- sapply(split_strings, function(x) x[6])

colnames(specie)<-extracted_strings

###### ara ho vol per x_no0

colnames_specie <- colnames(x_no0)

split_strings <- str_split(colnames_specie, ";")

extracted_strings <- sapply(split_strings, function(x) x[6])

colnames(x_no0)<-extracted_strings

resultsRDA <- RDA(CLR(x_no0), cov=metadata_dummy) # Funciona ara sí. era el problema del nombre de mostres

diagnosis <- as.numeric(factor(metadata_rda$AgeGroup))
diagnosis.names <-c("43-53", "54-64", "65-73")

colcat <-c("#68228B","#7FFF00","#00bfff")

jpeg("RDA_allspecie_def.jpeg", width = 8, height = 5.5, units = 'in', res = 300)
par(mar=c(3.5,3.3,2.5,2.5), font.lab=2, mgp=c(2,0.5,0), cex.axis=0.8)
PLOT.RDA(resultsRDA, map="symmetric", colrows = colcat[diagnosis] , colcats=colcat, rescale =1,
         indcat = 1:18, pchrows = rep(19, nrow(x_no0)), cexs = c(0.8,0.8,0.8), fonts = c(2,4,2))

legend("bottomright", legend = c("43-53","54-64", "65-73"), pch=19, col = colcat, text.col=colcat, text.font = 1)

dev.off()



###############################################################################
###############################################################################

# Mètode

# He llegit que capscale es ineficient en contraposició per rda() a aveure si ho pogués obtenir.
# capscale no em permet treballar amb nombres negatius.Hauria de fer un pseudocount que veig que se segueix fent.

# Prova en phylum:

clr_phylum<-clr_phylum[rows_to_keep,] # dim 1295

colnames_phylum <- colnames(clr_phylum)

split_strings <- str_split(colnames_phylum, ";")

extracted_strings <- sapply(split_strings, function(x) x[1])

colnames(clr_phylum)<-extracted_strings




clr_ph_RDA <- rda(clr_phylum ~ ., data = metadata_dummy)

step_forward <- ordistep(rda(clr_phylum ~ 1, data=metadata_dummy),scope=formula(clr_ph_RDA),direction="forward", pstep=1000)

step_forward$call


rda(formula = clr_phylum ~ BMI_2 + `Studies_No response` + Sex_Male + 
      `AgeGroup_43-53`, data = metadata_dummy)

clr_ph_RDA_choose<- rda(formula = clr_phylum ~ BMI_2 + `Studies_No response` + Sex_Male + 
                          `AgeGroup_43-53`, data = metadata_dummy)

summary<-summary(clr_ph_RDA_choose)

data<-summary$cont$importance

data
# Importance of components:
#   RDA1     RDA2     RDA3      RDA4     PC1    PC2     PC3     PC4     PC5     PC6     PC7     PC8     PC9
# Eigenvalue            0.358969 0.118935 0.085226 0.0336389 14.2160 8.1229 6.35157 5.59769 4.89540 4.42802 3.60638 3.24942 2.80028
# Proportion Explained  0.005361 0.001776 0.001273 0.0005023  0.2123 0.1213 0.09485 0.08359 0.07311 0.06613 0.05386 0.04853 0.04182
# Cumulative Proportion 0.005361 0.007137 0.008410 0.0089119  0.2212 0.3425 0.43736 0.52096 0.59406 0.66019 0.71404 0.76257 0.80439
# PC10    PC11    PC12    PC13    PC14    PC15    PC16    PC17     PC18     PC19    PC20
# Eigenvalue            2.31882 2.27064 1.71024 1.36652 1.33018 1.05886 1.00194 0.75185 0.650113 0.473591 0.16608
# Proportion Explained  0.03463 0.03391 0.02554 0.02041 0.01986 0.01581 0.01496 0.01123 0.009708 0.007072 0.00248
# Cumulative Proportion 0.83902 0.87292 0.89846 0.91887 0.93874 0.95455 0.96951 0.98074 0.990447 0.997520 1.00000
jpeg("vegan_dbRDA_clr_phylum.jpeg", width = 8, height = 5.5, units = 'in', res = 300)
plot(clr_ph_RDA_choose, display=c("sp","bp"), type="t", xlab="RDA1 (0.5%)", ylab="RDA2 (0.2%)")
dev.off()

#### SPECIE


clr_species<-clr_species[rows_to_keep,] # dim 1295

colnames_specie <- colnames(clr_species)

split_strings <- str_split(colnames_specie, ";")

extracted_strings <- sapply(split_strings, function(x) x[6])

colnames(clr_species)<-extracted_strings




clr_sp_RDA <- rda(clr_species ~ ., data = metadata_dummy)



step_forward <- ordistep(rda(clr_species ~ 1, data=metadata_dummy),scope=formula(clr_sp_RDA),direction="forward", pstep=1000)

step_forward$call

rda(formula = clr_species ~ Sex_Female + BMI_4 + `Studies_No response` + 
      `AgeGroup_43-53` + BMI_2, data = metadata_dummy)


clr_sp_RDA_choose<- rda(formula = clr_species ~ Sex_Female + BMI_4 + `Studies_No response` + 
                          `AgeGroup_43-53` + BMI_2, data = metadata_dummy)

summary<-summary(clr_sp_RDA_choose)

data<-summary$cont$importance

data



jpeg("vegan_dbRDA_clr_specie.jpeg", width = 8, height = 5.5, units = 'in', res = 300)
plot(clr_sp_RDA_choose, display=c("sp","bp"), type="t", xlab="RDA1 (0.37%)", ylab="RDA2 (0.34%)")
dev.off()
