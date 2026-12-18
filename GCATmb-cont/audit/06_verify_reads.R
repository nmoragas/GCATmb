suppressPackageStartupMessages(library(phyloseq))
P <- "/mnt/nas-0/hydra/ubs/shared/projects/microbiome/GCATmb/1_preprocessing/6_post_kraken"
ps <- readRDS(file.path(P, "GCAT_phyloseqobject_1300.rds"))
s <- sample_sums(ps); cat("normalized sums: median", median(s), " range", range(s), "\n")
br <- read.delim(file.path(P, "0_bracken_abundance_species_mpa_net.txt"), check.names=FALSE)
num <- sapply(br, is.numeric); cs <- colSums(br[, num])
cat("bracken classified reads: n", length(cs), " median", median(cs), " range", range(cs), "\n")
low <- names(s)[which.min(s)]; cat("lowest normalized sample", low, " bracken reads:", cs[grep(low, names(cs), fixed=TRUE)], "\n")
