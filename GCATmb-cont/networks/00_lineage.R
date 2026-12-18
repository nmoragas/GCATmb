# Full UHGG lineage (phylum -> species) for the 4,518 species in the core count table; the reanalysis map has no class/order.
suppressPackageStartupMessages(library(phyloseq))
ps <- readRDS("/mnt/nas-0/hydra/ubs/shared/projects/microbiome/GCATmb/1_preprocessing/6_post_kraken/GCAT_phyloseqobject_BEC_net.rds")
tt <- as.data.frame(as(tax_table(ps), "matrix"), stringsAsFactors = FALSE)
core <- readRDS("audit/out/02_core.rds")
m <- tt[match(colnames(core$otu), tt$Species), c("Phylum", "Class", "Order", "Family", "Genus", "Species")]
stopifnot(!anyNA(m$Species))
write.csv(m, "networks/out/00_lineage.csv", row.names = FALSE)
