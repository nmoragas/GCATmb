setwd("/mnt/hydra/ubs/shared/projects/microbiome/GCATmb/4_diversity_analysis/0_data_transformation/0_rarefaction")
library(phyloseq)

#GENUS


psdata1<-readRDS("/mnt/hydra/ubs/shared/projects/microbiome/GCATmb/1_preprocessing/6_post_kraken/GCAT_phyloseqobject_BEC_net.rds")



ps_specie_raref = rarefy_even_depth(psdata1, rngseed=1, sample.size=min(sample_sums(psdata1)), replace=T) #  we are forced to T to change. replace to False is strongly recommended



saveRDS(ps_specie_raref,"ps_rarefied_GCAT_BEC_specie.rds")


ps_specie_raref <- readRDS("ps_rarefied_GCAT_BEC_specie.rds")
