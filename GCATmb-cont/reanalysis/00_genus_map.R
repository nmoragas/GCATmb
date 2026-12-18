# Species -> genus map from the UHGG lineage in the phyloseq tax_table. Replaces sub("_.*", "", species), which left the
# 1,186 unnamed UHGG genomes (MGYG...) as pseudo-genera and so mis-aggregated genus-level summaries.
suppressPackageStartupMessages(library(phyloseq))
ps <- readRDS("/mnt/nas-0/hydra/ubs/shared/projects/microbiome/GCATmb/1_preprocessing/6_post_kraken/GCAT_phyloseqobject_BEC_net.rds")
tt <- as.data.frame(as(tax_table(ps), "matrix"), stringsAsFactors = FALSE)
core <- readRDS("audit/out/02_core.rds"); sp <- colnames(core$otu)
m <- tt[match(sp, tt$Species), c("Phylum", "Family", "Genus", "Species")]
cat("species matched to lineage:", sum(!is.na(m$Genus)), "of", length(sp), "\n")
old <- sub("_.*", "", sp)
cat("genus differs from name prefix:", sum(old != m$Genus, na.rm = TRUE), "(MGYG:", sum(grepl("^MGYG", sp) & old != m$Genus, na.rm = TRUE), ")\n")
print(head(table(m$Genus[grepl("^MGYG", sp)])[order(-table(m$Genus[grepl("^MGYG", sp)]))], 15))
nm <- !grepl("^MGYG", sp) & old != m$Genus; if (any(nm, na.rm = TRUE)) print(head(data.frame(sp, old, m$Genus)[which(nm), ], 15))
m$Genus[is.na(m$Genus)] <- old[is.na(m$Genus)]
write.csv(data.frame(species = sp, m[, c("Phylum", "Family", "Genus")]), "reanalysis/out/00_genus_map.csv", row.names = FALSE)
