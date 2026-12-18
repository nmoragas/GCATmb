# Genus co-abundance for the paper, as a heatmap rather than a network: correlations of residual CLR between the 60 most abundant
# genera, grouped by the co-abundance groups C1-C5 (Leiden communities from networks/01_networks.R) and set beside each genus's
# correlation with G1-G3 and H. Shows that the gradients are carried by groups of genera that rise and fall together.
# All statistics come from networks/01_networks.R (121 genera, permutation-renormalisation null); here only selection and display.
suppressMessages({library(data.table); library(ggplot2); library(patchwork)})
r <- readRDS("networks/out/01_networks.rds")$res$Genus
od <- "paper-v8/figures/explore"
th <- theme_minimal(base_size = 10) + theme(panel.grid = element_blank(), plot.title = element_text(face = "bold", size = 10), text = element_text(colour = "#191919"))
div <- c("#1757ac", "#6aabf1", "#f4f4f4", "#f08a8b", "#c42a2b")
cm <- r$cmap; pal <- setNames(cm$colour, cm$label)

# 60 most abundant grouped genera (all 121 are unreadable at paper size); within a group, ordered by hierarchical clustering on 1 - r
nd <- r$nd[community > 0][order(-mean_pct)][1:60]; nd[, grp := cm$label[match(community, cm$id)]]
ord <- unlist(lapply(cm$label, function(g) { t <- nd[grp == g, taxon]; if (length(t) < 3) t else t[hclust(as.dist(1 - r$R[t, t]), "average")$order] }))
nd <- nd[match(ord, taxon)]; k <- length(ord)
R <- r$R[ord, ord]; diag(R) <- NA
# direct link = partial correlation beyond chance (pcor is 0 where not significant)
dl <- r$ed[pcor != 0 & a %in% ord & b %in% ord, .(i = match(a, ord), j = match(b, ord), s = sign(pcor))]
dl <- rbind(dl, dl[, .(i = j, j = i, s)])
hm <- CJ(i = 1:k, j = 1:k); hm[, v := R[cbind(i, j)]]
bnd <- which(diff(match(nd$grp, cm$label)) != 0) + .5
lab <- sub("_", " ", ord)

pA <- ggplot(hm, aes(j, i)) + geom_raster(aes(fill = pmax(pmin(v, .6), -.6))) +
  geom_point(data = dl, aes(shape = ifelse(s > 0, "positive", "negative")), size = .7, colour = "#191919") +
  geom_vline(xintercept = bnd, colour = "#191919", linewidth = .3) + geom_hline(yintercept = bnd, colour = "#191919", linewidth = .3) +
  annotate("tile", x = -.2, y = 1:k, fill = pal[nd$grp], width = 1.4) + annotate("tile", y = -.2, x = 1:k, fill = pal[nd$grp], height = 1.4) +
  scale_fill_gradientn(colours = div, limits = c(-.6, .6), name = "r", na.value = "white") +
  scale_shape_manual(values = c(positive = 16, negative = 4), name = "direct link\n(partial r)") +
  scale_y_reverse(breaks = 1:k, labels = lab, expand = c(0, 0)) + scale_x_continuous(breaks = 1:k, labels = lab, expand = c(0, 0), position = "top") +
  labs(title = "A  Correlation between genera (residual CLR), 60 most abundant, by co-abundance group", x = NULL, y = NULL) + th +
  theme(axis.text.x = element_text(angle = 90, hjust = 0, vjust = .5, size = 6, face = "italic"), axis.text.y = element_text(size = 6, face = "italic"),
        legend.position = "left")

# per-genus correlation with the gradients, same row order
gd <- melt(nd[, .(i = 1:k, G1 = r_G1, G2 = r_G2, G3 = r_G3, H = r_H)], id.vars = "i")
pG <- ggplot(gd, aes(variable, i, fill = pmax(pmin(value, .6), -.6))) + geom_tile(colour = "white") +
  geom_text(aes(label = ifelse(abs(value) >= .3, sprintf("%.1f", value), "")), size = 1.8) +
  geom_hline(yintercept = bnd, colour = "#191919", linewidth = .3) +
  scale_fill_gradientn(colours = div, limits = c(-.6, .6), guide = "none") + scale_y_reverse(expand = c(0, 0)) + scale_x_discrete(position = "top") +
  labs(title = "r with gradients", x = NULL, y = NULL) + th + theme(axis.text.y = element_blank(), plot.title = element_text(size = 8))

# group level: group score (mean standardised CLR of all members) vs gradients, and mean correlation within/between groups
cg <- as.data.table(as.table(r$cg))[, V1 := factor(V1, rev(cm$label))]
pB <- ggplot(cg, aes(V2, V1, fill = N)) + geom_tile(colour = "white") + geom_text(aes(label = sprintf("%.2f", N)), size = 3) +
  scale_fill_gradientn(colours = div, limits = c(-1, 1), name = "r") + labs(title = "B  Group score vs gradients", x = NULL, y = NULL) + th +
  theme(axis.text.y = element_text(colour = pal[levels(cg$V1)], face = "bold"))
bm <- as.data.table(as.table(r$bmr)); bm[, `:=`(V1 = factor(V1, rev(cm$label)), V2 = factor(V2, cm$label))]
pC <- ggplot(bm, aes(V2, V1, fill = N)) + geom_tile(colour = "white") + geom_text(aes(label = sprintf("%.2f", N)), size = 3) +
  scale_fill_gradientn(colours = div, limits = c(-.3, .3), name = "mean r") + labs(title = "C  Mean correlation within / between groups", x = NULL, y = NULL) + th +
  theme(axis.text.y = element_text(colour = pal[levels(bm$V1)], face = "bold"), axis.text.x = element_text(colour = pal[levels(bm$V2)], face = "bold"))

top <- pA + pG + plot_layout(widths = c(k, 4 * 1.6))
ggsave(file.path(od, "V13_coabundance_heatmap.png"), top / (pB | pC | plot_spacer()) + plot_layout(heights = c(4, 1)), width = 14, height = 17, dpi = 200, bg = "white")

# supplementary table: every grouped genus (all 121 kept), group, abundance, direct links, correlation with gradients
dg <- r$ed[pcor != 0, .(taxon = c(a, b))][, .N, by = taxon]
tb <- r$nd[, .(genus = taxon, group = ifelse(community > 0, cm$label[match(community, cm$id)], "none"), Family, mean_pct, prevalence = prev,
              direct_links = 0L, r_G1, r_G2, r_G3, r_H)]
tb[dg, direct_links := i.N, on = c(genus = "taxon")]
fwrite(tb[order(group, -mean_pct)], "reanalysis/out/22_coabundance_groups.csv")
cat("genera shown:", k, " groups:", paste(names(table(nd$grp)), table(nd$grp), collapse = ", "), " direct links shown:", nrow(dl) / 2, "\n")
