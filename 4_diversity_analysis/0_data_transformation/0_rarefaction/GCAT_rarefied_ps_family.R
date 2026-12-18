setwd("/mnt/hydra/ubs/shared/projects/microbiome/GCATmb/4_diversity_analysis/0_data_transformation/0_rarefaction")
library(phyloseq)

#FAMILY


psdata3<-readRDS("/mnt/hydra/ubs/shared/projects/microbiome/GCATmb/1_preprocessing/6_post_kraken/4_tax_glom/ps_gcat_family.rds")



ps_family_raref = rarefy_even_depth(psdata3, rngseed=1, sample.size=min(sample_sums(psdata3)), replace=T) # cannot compute for huge samples F replace to False is strongly recommended



saveRDS(ps_family_raref,"ps_rarefied_GCAT_BEC_family.rds")
