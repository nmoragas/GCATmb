suppressMessages(library(phyloseq))
P <- "/mnt/nas-0/hydra/ubs/shared/projects/microbiome/GCATmb/"
p13 <- readRDS(paste0(P,"1_preprocessing/6_post_kraken/GCAT_phyloseqobject_1300.rds"))
s <- sample_sums(p13); print(summary(s)); cat("nonint:", mean(abs(s-round(s))>1e-6), " ntaxa", ntaxa(p13), " nsamp", nsamples(p13), "\n")
print(head(otu_table(p13)[1:3,1:3]))
net <- readRDS(paste0(P,"1_preprocessing/6_post_kraken/GCAT_phyloseqobject_BEC_net.rds"))
s2 <- sample_sums(net); print(summary(s2)); cat("min net", min(s2), "\n")
raw <- read.table(paste0(P,"1_preprocessing/6_post_kraken/0_bracken_abundance_species_mpa_net.txt"), header=TRUE, sep="\t", check.names=FALSE)
r <- colSums(raw); cat("Raw bracken classified reads per sample:\n"); print(summary(r)); print(r[names(r)=="321140523"])
cat("raw <2M:", sum(r<2e6), "\n"); print(sort(r)[1:5])
cat("cor raw vs norm-1300:", cor(r[names(s)], s), "\n")
rr <- readRDS(paste0(P,"4_diversity_analysis/0_data_transformation/0_rarefaction/ps_rarefied_GCAT_BEC_specie.rds"))
cat("rarefied depth:", unique(sample_sums(rr)), " nsamp", nsamples(rr), " ntaxa", ntaxa(rr), "\n")
ot <- as(otu_table(rr),"matrix"); cat("rarefied integer?", all(ot==round(ot)), "\n")
cat("singletons per sample median:", median(colSums(ot==1)), " doubletons:", median(colSums(ot==2)), "\n")
# BEC net otu integer?
o2 <- as(otu_table(net),"matrix"); cat("net nonint frac:", mean(abs(o2-round(o2))>1e-9), "\n")
# raw species count
cat("raw nonzero taxa:", sum(rowSums(raw)>0), "\n")
