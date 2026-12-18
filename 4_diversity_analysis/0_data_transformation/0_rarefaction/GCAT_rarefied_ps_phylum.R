setwd("/mnt/hydra/ubs/shared/projects/microbiome/GCATmb/4_diversity_analysis/0_data_transformation/0_rarefaction")
library(phyloseq)

#PHYLUM


psdata4<-readRDS("/mnt/hydra/ubs/shared/projects/microbiome/GCATmb/1_preprocessing/6_post_kraken/4_tax_glom/ps_gcat_phylum.rds")



ps_phylum_raref = rarefy_even_depth(psdata4, rngseed=1, sample.size=min(sample_sums(psdata4)), replace=T) # the function cannot work with the size of the phyloseq object


saveRDS(ps_phylum_raref,"ps_rarefied_GCAT_BEC_phylum.rds")
