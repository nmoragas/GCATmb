# Results paragraph on sequencing depth and taxonomy (Supp Fig 2A-B, Fig 2A text).
# Fixes: (1) depth reported as real reads (raw read pairs and Bracken-classified reads), not genome-length-normalised sums;
# (2) genera/families/phyla counted among the 502 filtered species; (3) phylum means on the analysed N=1,292.
suppressMessages({library(phyloseq); library(ggplot2); library(patchwork)})
P <- "/mnt/nas-0/hydra/ubs/shared/projects/microbiome/GCATmb/1_preprocessing"
ps <- readRDS(file.path(P, "6_post_kraken/GCAT_phyloseqobject_BEC_net.rds"))
core <- readRDS("audit/out/02_core.rds")
tt <- as.data.frame(tax_table(ps)); otu <- core$otu
out <- list()
## depth
dep <- read.delim(file.path(P, "count_reads/raw_depth_results/per_sample_depth.tsv"))
dep$id <- gsub("[BC]$", "", dep$sample)
ps13 <- readRDS(file.path(P, "6_post_kraken/GCAT_phyloseqobject_1300.rds"))
br <- read.delim(file.path(P, "6_post_kraken/0_bracken_abundance_species_mpa_net.txt"), check.names = FALSE)
cs <- colSums(br[, sapply(br, is.numeric)])
s13 <- sample_sums(ps13)
excl <- names(s13)[which.min(s13)]
rp <- dep$read_pairs[match(rownames(otu), dep$id)]
out$depth <- rbind(
  "normalised sums (as reported), 1,300" = c(median = median(s13), min = min(s13), max = max(s13)),
  "raw read pairs, analysed 1,292" = c(median(rp, na.rm = TRUE), range(rp, na.rm = TRUE)),
  "Bracken-classified reads, all samples" = c(median(cs), range(cs)))
out$excluded <- c(sample = excl, normalised = s13[excl], bracken = cs[grep(excl, names(cs), fixed = TRUE)][1],
                  raw_pairs = dep$read_pairs[match(excl, dep$id)])
out$depth_n_matched <- sum(!is.na(rp))
## reads per species: normalised vs classified (Bracken table rows are species)
out$reads_per_species <- c(normalised_median = median(taxa_sums(ps)), bracken_median = median(rowSums(br[, sapply(br, is.numeric)])))
## taxonomy of the 502 filtered species
t5 <- tt[match(colnames(core$clr), tt$Species), ]
out$tax502 <- sapply(c("Genus", "Family", "Phylum"), function(r) length(unique(t5[[r]])))
out$tax_all <- sapply(c("Species", "Genus", "Family", "Phylum"), function(r) length(unique(tt[[r]])))
## mean relative abundance by rank (mean of per-sample proportions; pooled shown for comparison)
rel <- otu / rowSums(otu)
rk <- function(r) { m <- t(rowsum(t(rel), tt[[r]][match(colnames(otu), tt$Species)])); pooled <- rowSums(rowsum(t(otu), tt[[r]][match(colnames(otu), tt$Species)])) / sum(otu)
  data.frame(taxon = colnames(m), mean_pct = 100 * colMeans(m), pooled_pct = 100 * pooled[colnames(m)])[order(-colMeans(m)), ][1:10, ] }
out$phylum <- rk("Phylum"); out$family <- rk("Family"); out$genus <- rk("Genus")
saveRDS(out, "fixes/out/f03_taxonomy_reads.rds")
## corrected Supp Fig 2A: per-sample depth, real reads
dd <- data.frame(id = rownames(otu), raw = rp / 1e6, norm = sample_sums(ps)[rownames(otu)] / 1e6)
th <- theme_minimal(base_size = 11) + theme(panel.grid.minor = element_blank(), plot.title = element_text(face = "bold", size = 11))
a <- ggplot(dd, aes(raw)) + geom_histogram(bins = 40, fill = "#257de0", colour = "white") +
  labs(title = "Raw read pairs per sample (N=1,292)", x = "million read pairs", y = "samples") + th
b <- ggplot(dd, aes(raw, norm)) + geom_point(size = .6, alpha = .5) +
  labs(title = "Reported 'reads' are genome-length-normalised", x = "raw read pairs (M)", y = "normalised sum (M), as in v6") + th
ggsave("fixes/fig/SuppFig2A_depth_corrected.png", a + b, width = 10, height = 4, dpi = 150, bg = "white")
print(out)
