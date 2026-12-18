# Figures for report section 4 (alternative groupings and continuous scores).
# Same theme/palette as 07_figures.R; cluster colours HD/ID/LD unchanged.
suppressPackageStartupMessages({library(ggplot2); library(patchwork)})
COL <- c(HD = "#257de0", ID = "#f47230", LD = "#00b894")
th <- theme_minimal(base_size = 12) + theme(panel.grid.minor = element_blank(),
  panel.grid.major = element_line(colour = "#ececec", linewidth = .3),
  axis.text = element_text(colour = "#666666"), plot.title = element_text(face = "bold", size = 12))
sv <- function(p, f, w = 9, h = 4.5) ggsave(file.path("audit/fig", f), p, width = w, height = h, dpi = 150, bg = "white")
inp <- readRDS("audit/out/09_inputs.rds")
lab <- factor(c("HD", "ID", "LD")[as.integer(inp$cl)], levels = c("HD", "ID", "LD"))

## F8 clusterability --------------------------------------------------------
if (file.exists("audit/out/10_clusterability.rds")) {
  cz <- readRDS("audit/out/10_clusterability.rds")
  pc <- data.frame(cz$pc12, cl = lab)
  # count scale so cluster curves add up to the grey total
  a <- ggplot(pc, aes(PC1, after_stat(count))) + geom_density(fill = "#e9e9e9", colour = "#191919") +
    geom_density(aes(colour = cl), linewidth = .6) + scale_colour_manual(values = COL) +
    labs(title = sprintf("PC1 is unimodal (dip p=%.2f)", cz$dip$p[1]), y = "samples (density x n)", colour = NULL) + th
  sim <- data.frame(ci = cz$sig_all_sim)
  b <- ggplot(sim, aes(ci)) + geom_histogram(bins = 30, fill = "#cfcfcf", colour = "white") +
    geom_vline(xintercept = cz$sig_all["CI"], linewidth = 1) +
    annotate("text", x = cz$sig_all["CI"], y = Inf, vjust = 1.5, hjust = -0.1, label = "GCATmb", size = 3.5) +
    labs(title = "SigClust: 2-means cluster index", x = "within/total SS (lower = more separated)", y = "Gaussian null") + th
  m <- cz$m3c
  # Monte Carlo p is floored at 1/26 with 25 null sets; the beta-fitted p is shown
  c3 <- ggplot(m, aes(K, -log10(BETA_P))) + geom_line() + geom_point(size = 2.5) +
    geom_hline(yintercept = -log10(0.05), linetype = 2, colour = "#999999") +
    labs(title = "M3C: PAC vs cluster-free null", subtitle = "beta-fitted p over 25 null datasets", x = "k", y = "-log10 p") + th
  d3 <- ggplot(m, aes(K, RCSI)) + geom_line() + geom_point(size = 2.5) +
    labs(title = "M3C: relative cluster stability (RCSI)", x = "k", y = "RCSI (higher = better)") + th
  sv((a | b) / (c3 | d3), "f8_clusterability.png", 10, 7)
}

## F9 DMM on counts -----------------------------------------------------------
if (file.exists("audit/out/11_dmm_counts.rds")) {
  dm <- readRDS("audit/out/11_dmm_counts.rds")
  fs <- aggregate(cbind(laplace, BIC) ~ k, dm$fitstat, min)
  a <- ggplot(fs, aes(k, laplace)) + geom_line() + geom_point(size = 2.5) +
    geom_point(data = fs[fs$k == dm$kbest, ], colour = "#f47230", size = 4) +
    labs(title = "DMM evidence (Laplace; lower better)", x = "k", y = NULL) + th
  pm <- data.frame(p = apply(dm$k3$post, 1, max), cl = lab)
  b <- ggplot(pm, aes(p)) + geom_histogram(bins = 30, fill = "#bdbdbd", colour = "white") +
    geom_vline(xintercept = .8, linetype = 2, colour = "#666666") +
    labs(title = sprintf("DMM k=3: max posterior (%.0f%% > 0.8)", 100 * dm$k3$conf80), x = "membership probability", y = "samples") + th
  tb <- as.data.frame(dm$k3$tab); names(tb) <- c("DMM", "published", "n")
  tb$published <- factor(c("HD", "ID", "LD")[as.integer(tb$published)], levels = c("HD", "ID", "LD"))
  cc <- ggplot(tb, aes(published, DMM, fill = n)) + geom_tile(colour = "white") + geom_text(aes(label = n), size = 3.5) +
    scale_fill_gradient(low = "#f6f6f4", high = "#257de0") +
    labs(title = sprintf("DMM k=3 vs published (ARI %.2f)", dm$k3$ari), x = "published cluster", y = "DMM component") + th + theme(legend.position = "none")
  sv(a | b | cc, "f9_dmm.png", 13, 4.2)
}

## F10 enterosignatures ------------------------------------------------------
es <- read.delim("audit/out/12_es_samples.tsv", row.names = 1, check.names = FALSE)[inp$ids, ]
esn <- c("ES_Bact", "ES_Firm", "ES_Prev", "ES_Bifi", "ES_Esch")
ESC <- c(ES_Bact = "#257de0", ES_Firm = "#8e8e8e", ES_Prev = "#f47230", ES_Bifi = "#9b59b6", ES_Esch = "#191919")
ord <- order(lab, es$ES_Prev - es$ES_Bact)
long <- data.frame(sample = rep(seq_along(ord), length(esn)), cl = rep(lab[ord], length(esn)),
                   es = factor(rep(esn, each = length(ord)), levels = esn), w = unlist(es[ord, esn]))
a <- ggplot(long, aes(sample, w, fill = es)) + geom_col(width = 1) + facet_grid(~cl, scales = "free_x", space = "free_x") +
  scale_fill_manual(values = ESC) + scale_x_continuous(breaks = NULL) +
  labs(title = "Enterosignature weights per sample, by published cluster", x = NULL, y = "relative weight", fill = NULL) + th
mx <- data.frame(max = apply(es[, esn], 1, max), cl = lab)
b <- ggplot(mx, aes(max, fill = cl)) + geom_histogram(bins = 30, colour = "white", position = "stack") +
  scale_fill_manual(values = COL) + geom_vline(xintercept = .5, linetype = 2, colour = "#666666") +
  labs(title = sprintf("Dominant ES weight (%.0f%% of samples > 0.5)", 100 * mean(mx$max > .5)), x = "max ES weight", y = "samples", fill = NULL) + th
if (file.exists("audit/out/12_bicv.tsv")) {
  bc <- read.delim("audit/out/12_bicv.tsv")
  bcs <- aggregate(cbind(r_squared, cosine_similarity) ~ rank, bc, mean)
  cc <- ggplot(bcs, aes(rank, r_squared)) + geom_line() + geom_point(size = 2.5) +
    labs(title = "De novo NMF: bi-cross-validation", x = "number of signatures", y = "held-out R2") + th
  sv(a / (b | cc), "f10_es.png", 11, 7.5)
} else sv(a / b, "f10_es.png", 11, 7.5)

## F11 scores ~ covariates heatmap --------------------------------------------
sc <- readRDS("audit/out/13_scores.rds")
co <- sc$coefs
co$term <- factor(co$term, levels = rev(unique(co$term)))
co$score <- factor(co$score, levels = names(sc$r2))
co$lab <- ifelse(co$fdr < .05, sprintf("%.2f", co$beta), "")
lim <- max(abs(co$beta))
h <- ggplot(co, aes(score, term, fill = beta)) + geom_tile(colour = "white") +
  geom_text(aes(label = lab), size = 3) +
  scale_fill_gradient2(low = "#257de0", mid = "#f6f6f4", high = "#e8590c", limits = c(-lim, lim)) +
  labs(title = "Score ~ all covariates jointly: standardised effect (SD of score)",
       subtitle = "numbers shown where FDR < 0.05; HC3 robust SE; n = 1292",
       x = NULL, y = NULL, fill = "beta") + th + theme(axis.text.x = element_text(angle = 35, hjust = 1))
r2 <- data.frame(score = factor(names(sc$r2), levels = names(sc$r2)), covariates = sc$r2, clusters = sc$r2_cluster[names(sc$r2)])
r2l <- rbind(data.frame(score = r2$score, what = "R2 explained by all covariates", v = r2$covariates),
             data.frame(score = r2$score, what = "R2 explained by the 3 clusters", v = r2$clusters))
r <- ggplot(r2l, aes(v, score)) + geom_col(fill = "#8e8e8e", width = .6) + facet_wrap(~what, scales = "free_x") +
  scale_y_discrete(limits = rev) + labs(title = "Variance of each score explained", x = "R2", y = NULL) + th
sv(h / r + plot_layout(heights = c(2.6, 1)), "f11_scores.png", 10, 11)

## F12 clusters vs scores: information about exposures --------------------------
cm <- sc$cmp
cm$representation <- factor(cm$representation, levels = c("Clusters", "Shannon + P/B", "PC1-3", "Enterosignatures"))
cm$exposure <- factor(cm$exposure, levels = rev(unique(cm$exposure)))
RC <- c(Clusters = "#191919", `Shannon + P/B` = "#257de0", `PC1-3` = "#f47230", Enterosignatures = "#00b894")
p <- ggplot(cm, aes(dAIC, exposure, colour = representation, shape = representation)) +
  geom_vline(xintercept = 0, colour = "#999999") + geom_point(size = 3, position = position_dodge(width = .6)) +
  scale_colour_manual(values = RC) + scale_shape_manual(values = c(15, 16, 17, 18)) +
  labs(title = "Information about each exposure carried by each microbiome summary",
       subtitle = "AIC improvement over age + sex only (> 2 = informative; penalises extra df)", x = "AIC gain", y = NULL, colour = NULL, shape = NULL) +
  th + theme(legend.position = "bottom")
sv(p, "f12_repr.png", 9, 6)
cat("figures done\n")

## F13 explicable compositional axes (15_gradients.R) ---------------------------
gr <- readRDS("audit/out/15_gradients.rds")
RCN <- c(RC1 = "RC1 diversity: uncultured Firmicutes vs Lachnospiraceae",
         RC2 = "RC2 UBA660/CAG-508 vs Bacteroidales-Enterobacteria",
         RC3 = "RC3 CAG-239/Melainabacteria vs Veillonellaceae-Enterobacteriaceae",
         RC4 = "RC4 Prevotella-Sutterellaceae vs Akkermansia",
         RC5 = "RC5 Enterobacteriaceae-Coriobacteriia vs Bacteroidales")
cv <- reshape(gr$cumvar, direction = "long", varying = c("PCA", "Balances", "LogRatios"), v.names = "v",
              timevar = "method", times = c("PCA / varimax", "Principal balances", "Pairwise log-ratios"))
MC <- c(`PCA / varimax` = "#f47230", `Principal balances` = "#257de0", `Pairwise log-ratios` = "#00b894")
a <- ggplot(cv, aes(k, 100 * v, colour = method)) + geom_line(linewidth = .8) + geom_point(size = 2.5) +
  scale_colour_manual(values = MC) + labs(title = "Aitchison variance captured", x = "number of axes", y = "% of total", colour = NULL) +
  th + theme(legend.position = "bottom", legend.direction = "vertical")
ld <- do.call(rbind, lapply(1:5, function(j) { w <- gr$Lrc[, j]; o <- order(w)
  i <- c(head(o, 5), tail(o, 5))
  data.frame(axis = unname(RCN[j]), genus = paste0(names(w)[i], " (", gr$family[names(w)[i]], ")"), w = w[i]) }))
ld$genus <- factor(paste(ld$axis, ld$genus, sep = "__"), levels = unique(paste(ld$axis, ld$genus, sep = "__")[order(ld$axis, ld$w)]))
b <- ggplot(ld, aes(w, genus, fill = w > 0)) + geom_col(width = .7) + facet_wrap(~axis, scales = "free_y", ncol = 1) +
  scale_y_discrete(labels = function(x) sub(".*__", "", x)) + scale_fill_manual(values = c("#257de0", "#e8590c"), guide = "none") +
  labs(title = "Varimax-rotated genus axes: top 5 loadings each side", x = "loading", y = NULL) +
  th + theme(axis.text.y = element_text(size = 7.5), strip.text = element_text(face = "bold", size = 8.5, hjust = 0))
sv(a + b + plot_layout(widths = c(1, 2.2)), "f13_axes.png", 12, 11)

## F14 covariates on rotated axes + information comparison -------------------------
co <- gr$fits$`Varimax RC1-5`$coefs
co$term <- factor(co$term, levels = rev(unique(co$term)))
co$lab <- ifelse(co$fdr < .05, sprintf("%.2f", co$beta), "")
lim <- max(abs(co$beta))
h <- ggplot(co, aes(score, term, fill = beta)) + geom_tile(colour = "white") + geom_text(aes(label = lab), size = 3) +
  scale_fill_gradient2(low = "#257de0", mid = "#f6f6f4", high = "#e8590c", limits = c(-lim, lim)) +
  labs(title = "Rotated axes ~ all covariates", subtitle = "standardised beta; numbers where FDR<0.05", x = NULL, y = NULL, fill = "beta") + th
cm <- gr$cmp
cm$representation <- factor(cm$representation, levels = c("Clusters", "PC1-5", "Varimax RC1-5", "Balances PB1-5", "Log-ratios LR1-5", "RPCA 1-3"))
cm <- subset(cm, representation != "PC1-5")          # identical subspace to RC1-5
cm$exposure <- factor(cm$exposure, levels = rev(unique(cm$exposure)))
RC2C <- c(Clusters = "#191919", `Varimax RC1-5` = "#f47230", `Balances PB1-5` = "#257de0", `Log-ratios LR1-5` = "#00b894", `RPCA 1-3` = "#9b59b6")
p <- ggplot(cm, aes(dAIC, exposure, colour = representation, shape = representation)) +
  geom_vline(xintercept = 0, colour = "#999999") + geom_point(size = 3, position = position_dodge(width = .65)) +
  scale_colour_manual(values = RC2C) + scale_shape_manual(values = c(15, 16, 17, 18, 8)) +
  labs(title = "Information about exposures", subtitle = "AIC gain vs age + sex (penalises df)", x = "AIC gain", y = NULL, colour = NULL, shape = NULL) +
  th + theme(legend.position = "bottom") + guides(colour = guide_legend(nrow = 2))
sv(h + p + plot_layout(widths = c(1, 1.1)), "f14_rc_cov.png", 13, 6)

## F15 nonlinear embeddings (visual only) ----------------------------------------
emb <- rbind(data.frame(gr$um$nn15, m = "UMAP, 15 neighbours"), data.frame(gr$um$nn50, m = "UMAP, 50 neighbours"),
             data.frame(gr$um$nn200, m = "UMAP, 200 neighbours"), data.frame(gr$ts, m = "t-SNE, perplexity 30"))
names(emb)[1:2] <- c("d1", "d2")
emb$m <- factor(emb$m, levels = unique(emb$m))   # keep UMAP 15/50/200 then t-SNE
emb$cl <- rep(gr$cl, 4); emb$RC1 <- rep(gr$scores[, "RC1"], 4); emb$RC4 <- rep(gr$scores[, "RC4"], 4)
e1 <- ggplot(emb, aes(d1, d2, colour = cl)) + geom_point(size = .5, alpha = .7) + facet_wrap(~m, scales = "free", nrow = 1) +
  scale_colour_manual(values = COL) + labs(title = "Embeddings of genus CLR coloured by published cluster", x = NULL, y = NULL, colour = NULL) +
  th + theme(axis.text = element_blank()) + guides(colour = guide_legend(override.aes = list(size = 3)))
u <- subset(emb, m == "UMAP, 50 neighbours")
e2 <- ggplot(u, aes(d1, d2, colour = RC1)) + geom_point(size = .6) + scale_colour_gradient(low = "#dbe8f8", high = "#0b3d75") +
  labs(title = "UMAP (50 nn) coloured by RC1 (diversity axis)", x = NULL, y = NULL) + th + theme(axis.text = element_blank())
e3 <- ggplot(u, aes(d1, d2, colour = RC4)) + geom_point(size = .6) + scale_colour_gradient(low = "#fde6d6", high = "#9a3a06") +
  labs(title = "UMAP (50 nn) coloured by RC4 (Prevotella axis)", x = NULL, y = NULL) + th + theme(axis.text = element_blank())
sv(e1 / (e2 | e3) + plot_layout(heights = c(1, 1.3)), "f15_embed.png", 13, 8.5)
cat("gradient figures done\n")

## F16 two varimax-rotated species scores (report2 framework, verified in 16_check_report2.R)
if (file.exists("audit/out/16_check_report2.rds")) {
  r2 <- readRDS("audit/out/16_check_report2.rds")
  cl16 <- factor(c("HD", "ID", "LD")[as.integer(factor(readRDS("audit/out/02_core.rds")$cl))], levels = c("HD", "ID", "LD"))
  s <- data.frame(r2$S2, cl = cl16)
  a <- ggplot(s, aes(Diversity, Prevotella, colour = cl)) + geom_point(size = .8, alpha = .6) +
    scale_colour_manual(values = COL) + guides(colour = guide_legend(override.aes = list(size = 3, alpha = 1))) +
    labs(title = "Two rotated scores (species PC1-PC2, varimax)", colour = NULL,
         x = "Diversity score (rho Shannon 0.68, richness 0.76)", y = "Prevotella score (rho log P/B 0.73)") + th
  ag <- as.data.frame(r2$out$aic); ag$exp <- rownames(ag)
  ag <- reshape(ag, direction = "long", varying = c("clusters", "scores2"), v.names = "gain", timevar = "rep",
                times = c("3 clusters", "2 scores"), idvar = "exp")
  ag$exp <- factor(ag$exp, levels = rownames(r2$out$aic)[order(r2$out$aic[, "scores2"])])
  b <- ggplot(ag, aes(gain, exp, fill = rep)) + geom_col(position = position_dodge(.75), width = .7) +
    scale_fill_manual(values = c("3 clusters" = "#9a9a9a", "2 scores" = "#257de0")) +
    labs(title = "Same 2 df: AIC gain over age + sex", x = "AIC gain (higher = more information)", y = NULL, fill = NULL) +
    th + theme(legend.position = "bottom")
  sv(a + b + plot_layout(widths = c(1.15, 1)), "f16_two_scores.png", w = 11, h = 4.8)
}
