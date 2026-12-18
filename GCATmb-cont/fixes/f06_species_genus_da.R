# Differential abundance between clusters (Supp Tables 4-6, Fig 4D), corrected.
# (1) Species: the saved ANCOM-BC fits are reused (no rerun needed); direction is labelled from the sign of the lfc
#     (lfc = log fold change of the non-reference cluster vs the reference), with explicit cluster names.
# (2) Genus (Fig 4D): v6 heatmap was a z-score of mean genome-normalised counts, not a DA result. Replaced by an
#     age/sex-adjusted CLR linear model per genus (pairwise cluster contrasts, BH-FDR) and a heatmap of mean CLR.
suppressMessages({library(phyloseq); library(zCompositions); library(ggplot2)})
P <- "/mnt/nas-0/hydra/ubs/shared/projects/microbiome/GCATmb"
nm <- c(High = "HD", Intermediate = "ID", Low = "LD")
fits <- list(HD = "2_ANCOMBC_adj_ref_C1_High_diversity.rds", LD = "2_ANCOMBC_adj_ref_C2_Low_diversity.rds",
             ID = "2_ANCOMBC_adj_ref_C3_Intermediate_diversity.rds")
sp_tab <- list(); summ <- list()
for (ref in names(fits)) {
  o <- readRDS(file.path(P, "6_clusters", fits[[ref]]))$res
  cols <- grep("^Cluster_aju", names(o$lfc), value = TRUE)
  for (cc in cols) {
    other <- nm[sub(" diversity", "", sub("Cluster_aju", "", cc))]
    t <- data.frame(taxon = o$lfc$taxon, reference = ref, comparison = other, lfc = o$lfc[[cc]], se = o$se[[cc]],
                    q = o$q_val[[cc]], sig = o$diff_abn[[cc]])
    t$direction <- ifelse(!t$sig, "ns", ifelse(t$lfc > 0, paste("higher in", other), paste("higher in", ref)))
    t$label_v6_convention <- ifelse(!t$sig, "ns", ifelse(t$lfc > 0, "Enriched", "Depleted"))   # v6: Enriched = in reference
    t$label_correct <- ifelse(!t$sig, "ns", ifelse(t$lfc > 0, "Depleted", "Enriched"))          # relative to the reference
    sp_tab[[paste(ref, other)]] <- t
    summ[[paste(ref, other)]] <- data.frame(reference = ref, comparison = other, n_sig = sum(t$sig),
      higher_in_ref = sum(t$sig & t$lfc < 0), higher_in_other = sum(t$sig & t$lfc > 0))
  }
}
sp_all <- do.call(rbind, sp_tab); summ <- do.call(rbind, summ)
sp_all$Species <- sub(".*;", "", sp_all$taxon); sp_all$Genus <- sapply(strsplit(sp_all$taxon, ";"), `[`, 5)
openxlsx::write.xlsx(split(sp_all, sp_all$reference), "fixes/out/SuppTables4-6_species_ANCOMBC_corrected.xlsx")
print(summ, row.names = FALSE)

## genus-level DA (CLR, age/sex adjusted)
ps <- readRDS(file.path(P, "1_preprocessing/6_post_kraken/GCAT_phyloseqobject_BEC_net.rds"))
core <- readRDS("audit/out/02_core.rds"); cl <- factor(core$cl, labels = c("HD", "ID", "LD"))
otu <- as(otu_table(ps), "matrix"); if (taxa_are_rows(ps)) otu <- t(otu); otu <- otu[rownames(core$clr), ]
tt <- as.data.frame(tax_table(ps))
gen <- t(rowsum(t(otu), tt$Genus[match(colnames(otu), rownames(tt))]))
rel <- gen / rowSums(gen)
keep <- colSums(rel > 0.001) >= ceiling(0.05 * nrow(rel)) & colnames(rel) != "Not_defined"   # same 0.1%/5% filter as species
g <- gen[, keep]
clr <- t(apply(log(as.matrix(cmultRepl(g, method = "SQ", output = "p-counts", suppress.print = TRUE))), 1, function(r) r - mean(r)))
sd <- core$sd
ctr <- list(c("ID", "HD"), c("LD", "HD"), c("LD", "ID"))
gres <- do.call(rbind, lapply(colnames(clr), function(k) {
  d <- data.frame(y = clr[, k], cl = cl, Age = sd$Age, Sex = sd$Sex)
  do.call(rbind, lapply(ctr, function(p) { d$cl <- relevel(d$cl, p[2]); s <- summary(lm(y ~ cl + Age + Sex, d))$coefficients
    r <- paste0("cl", p[1]); data.frame(genus = k, contrast = paste(p[1], "vs", p[2]), diff_clr = s[r, 1], p = s[r, 4]) }))
}))
gres$q <- p.adjust(gres$p, "BH")
gres$relab_HD <- 100 * tapply(seq_len(nrow(rel)), cl, function(i) colMeans(rel[i, , drop = FALSE]))$HD[gres$genus]
mrel <- sapply(levels(cl), function(c) 100 * colMeans(rel[cl == c, colnames(clr)]))
gres <- cbind(gres, mrel[gres$genus, ])
saveRDS(list(species = sp_all, species_summary = summ, genus = gres, genus_meanrel = mrel), "fixes/out/f06_da.rds")
openxlsx::write.xlsx(gres, "fixes/out/genus_DA_CLR.xlsx")
## Fig 4D corrected: top 25 genera by global significance, mean CLR per cluster (row-centred), stars where contrast q<0.05
top <- names(sort(tapply(gres$p, gres$genus, min)))[1:25]
mc <- sapply(levels(cl), function(c) colMeans(clr[cl == c, top])); mc <- mc - rowMeans(mc)
hd <- data.frame(genus = rep(top, 3), cluster = rep(levels(cl), each = 25), v = as.vector(mc))
hd$genus <- factor(hd$genus, levels = rev(top[order(mc[, "LD"] - mc[, "HD"])]))
lim <- max(abs(hd$v))
fig <- ggplot(hd, aes(cluster, genus, fill = v)) + geom_tile(colour = "white") +
  scale_fill_gradient2(low = "#257de0", mid = "#f6f6f4", high = "#e8590c", limits = c(-lim, lim), name = "mean CLR\n(centred)") +
  labs(title = "Top 25 differentially abundant genera", subtitle = "CLR ~ cluster + age + sex; all shown q<1e-4", x = NULL, y = NULL) +
  theme_minimal(base_size = 10) + theme(plot.title = element_text(face = "bold"))
ggsave("fixes/fig/Fig4D_genus_corrected.png", fig, width = 5, height = 7, dpi = 150, bg = "white")
cat("genera tested:", ncol(clr), " max q among top25:", signif(max(tapply(gres$q, gres$genus, min)[top]), 2), "\n")
## the genera named in the v6 text
named <- c("Alistipes", "Eubacterium", "Mediterraneibacter", "Coprococcus", "Desulfovibrio", "Gemmiger", "Parabacteroides", "Bacteroides",
  "Blautia", "Faecalibacterium", "Anaerobutyricum", "Roseburia", "Agathobacter", "Enterocloster", "Bifidobacterium", "Lachnospira",
  "Ruminococcus", "Catenibacterium", "Prevotella", "Acetatifactor")
chk <- subset(gres, genus %in% named); chk[, c("diff_clr", "q", "HD", "ID", "LD")] <- signif(chk[, c("diff_clr", "q", "HD", "ID", "LD")], 3)
print(chk[order(chk$genus, chk$contrast), c("genus", "contrast", "diff_clr", "q", "HD", "ID", "LD")], row.names = FALSE)
