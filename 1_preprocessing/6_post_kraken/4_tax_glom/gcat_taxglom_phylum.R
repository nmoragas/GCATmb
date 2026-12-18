
setwd("/mnt/hydra/ubs/shared/projects/microbiome/GCATmb/1_preprocessing/6_post_kraken")
library(phyloseq)


ps_gcat<-readRDS("GCAT_phyloseqobject_BEC.rds")

ps_gcat_phylum<-tax_glom(ps_gcat,taxrank = "Phylum")

saveRDS(ps_gcat_phylum,"4_tax_glom/ps_gcat_phylum_BEC.rds")
