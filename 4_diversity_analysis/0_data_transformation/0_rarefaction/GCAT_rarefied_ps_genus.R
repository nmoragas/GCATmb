setwd("/mnt/hydra/ubs/shared/projects/microbiome/GCATmb/4_diversity_analysis/0_data_transformation/0_rarefaction")
library(phyloseq)

#GENUS


psdata2<-readRDS("/mnt/hydra/ubs/shared/projects/microbiome/GCATmb/1_preprocessing/6_post_kraken/4_tax_glom/ps_gcat_genus.rds")



ps_genus_raref = rarefy_even_depth(psdata2, rngseed=1, sample.size=min(sample_sums(psdata2)), replace=T) # for the dimensions I cannot calculate False replace to False is strongly recommended



saveRDS(ps_genus_raref,"ps_rarefied_GCAT_BEC_genus.rds")


