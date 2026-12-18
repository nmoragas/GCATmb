# Genus-level differential abundance between clusters (Fig 4D and the genus paragraph), replacing the v6 heatmap of
# mean genome-normalised values. Input: ConQuR-corrected integer counts aggregated by genus; same 0.1%/5% filter.
# LinDA (MicrobiomeStat) instead of ANCOM-BC: ANCOMBC cannot be installed here (CVXR/clarabel needs Rust). LinDA is
# also a bias-corrected log-ratio method; a plain CLR model (f06) is not used for direction because LD has fewer genera,
# which shifts every CLR value up and makes almost all genera look 'higher in LD'.
suppressMessages({library(MicrobiomeStat); library(ggplot2)})
P <- "/mnt/nas-0/hydra/ubs/shared/projects/microbiome/GCATmb"
core <- readRDS("audit/out/02_core.rds"); ids <- rownames(core$clr)
meta <- data.frame(cl = factor(core$cl, labels = c("HD", "ID", "LD")), Age = core$sd$Age, Sex = core$sd$Sex, row.names = ids)
x <- readRDS(file.path(P, "1_preprocessing/6_post_kraken/0.2_taxa_corrected_0.rds"))[, ids]
gen <- sub(".*\\|g__", "", sub("\\|s__.*", "", rownames(x)))
gen <- sub("_[A-Z]{1,2}$", "", gen)                           # GTDB suffixes merged as in the phyloseq taxonomy
g <- rowsum(x, gen); g <- g[rownames(g) != "", ]
rel <- sweep(g, 2, colSums(g), "/")
keep <- rowSums(rel > 0.001) >= ceiling(0.05 * ncol(g))
g <- g[keep, ]; cat("genera kept:", nrow(g), "\n")
fit <- function(ref) { m <- meta; m$cl <- relevel(m$cl, ref)
  linda(g, m, formula = "~ cl + Age + Sex", feature.dat.type = "count", verbose = FALSE)$output }
o1 <- fit("HD"); o2 <- fit("ID")
pick <- function(o, nm, ctr) data.frame(genus = rownames(o[[nm]]), contrast = ctr, log2FC = o[[nm]]$log2FoldChange,
                                        se = o[[nm]]$lfcSE, p = o[[nm]]$pvalue)
res <- rbind(pick(o1, "clID", "ID vs HD"), pick(o1, "clLD", "LD vs HD"), pick(o2, "clLD", "LD vs ID"))
res$q <- p.adjust(res$p, "BH")                                # one FDR over all genera x contrasts
mrel <- sapply(levels(meta$cl), function(c) 100 * rowMeans(rel[keep, meta$cl == c]))
res <- cbind(res, round(mrel[res$genus, ], 3))
res$direction <- ifelse(res$q >= 0.05, "ns", ifelse(res$log2FC > 0, paste("higher in", sub(" vs.*", "", res$contrast)),
                                                     paste("higher in", sub(".*vs ", "", res$contrast))))
saveRDS(list(res = res, meanrel = mrel), "fixes/out/f06b_genus_linda.rds")
openxlsx::write.xlsx(res, "fixes/out/genus_DA_LinDA.xlsx")
print(table(res$contrast, res$direction))
## Fig 4D corrected: the 20 genera named in the v6 text (largest-|FC| genera are uncultured CAG/UMGS lost in LD), log2FC per contrast
named <- c("Alistipes", "Eubacterium", "Mediterraneibacter", "Coprococcus", "Desulfovibrio", "Gemmiger", "Parabacteroides", "Bacteroides",
  "Blautia", "Faecalibacterium", "Anaerobutyricum", "Roseburia", "Agathobacter", "Enterocloster", "Bifidobacterium", "Lachnospira",
  "Ruminococcus", "Catenibacterium", "Prevotella", "Acetatifactor")
lh <- subset(res, contrast == "LD vs HD" & genus %in% named); top <- lh$genus
hd <- subset(res, genus %in% top); hd$genus <- factor(hd$genus, levels = top[order(lh$log2FC)])
hd$star <- ifelse(hd$q < 0.05, "*", ""); lim <- max(abs(hd$log2FC))
fig <- ggplot(hd, aes(contrast, genus, fill = log2FC)) + geom_tile(colour = "white", linewidth = 0.6) + geom_text(aes(label = star), size = 3) +
  scale_fill_gradient2(low = "#257de0", mid = "#f6f6f4", high = "#e8590c", limits = c(-lim, lim), name = "log2 FC\n(LinDA)") +
  labs(title = "Genera named in the v6 text", subtitle = "LinDA, ~ cluster + age + sex; >0 = higher in the first cluster; * BH q<0.05", x = NULL, y = NULL) +
  theme_minimal(base_size = 10) + theme(plot.title = element_text(face = "bold"), panel.grid = element_blank())
ggsave("fixes/fig/Fig4D_genus_corrected.png", fig, width = 5.5, height = 7, dpi = 150, bg = "white")
chk <- subset(res, genus %in% named & contrast == "LD vs HD")[, c("genus", "log2FC", "q", "HD", "ID", "LD", "direction")]
chk$log2FC <- round(chk$log2FC, 2); chk$q <- signif(chk$q, 2); print(chk, row.names = FALSE)
