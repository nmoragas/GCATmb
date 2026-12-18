setwd("/mnt/hydra/ubs/shared/projects/microbiome/GCATmb/1_preprocessing/6_post_kraken")
library(phyloseq)


ps_gcat<-readRDS("GCAT_phyloseqobject_BEC.rds")

ps_gcat_family<-tax_glom(ps_gcat,taxrank = "Family")

saveRDS(ps_gcat_family,"4_tax_glom/ps_gcat_family_BEC.rds")
