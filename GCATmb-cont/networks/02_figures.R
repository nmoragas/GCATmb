# Figures for the co-abundance networks (networks/01_networks.R; layout fixed there): overview, network maps per rank, genus heatmap,
# communities vs gradients, cross-rank flows, direct-link network, phylum/class matrices.
suppressMessages({library(data.table); library(ggplot2); library(patchwork); library(igraph); library(ggraph); library(ggalluvial); library(ggrepel)})
set.seed(2042)
o <- readRDS("networks/out/01_networks.rds"); res <- o$res; summ <- o$summ
asr <- fread("networks/out/01_assortativity.csv"); od <- "networks/fig"
ranks <- c("Phylum", "Class", "Order", "Family", "Genus", "Species")
th <- theme_minimal(base_size = 10) + theme(panel.grid.minor = element_blank(), plot.title = element_text(face = "bold", size = 10),
        panel.grid.major = element_line(colour = "#e6e6e6", linewidth = .3), text = element_text(colour = "#191919"), legend.position = "bottom")
div <- c("#1757ac", "#6aabf1", "#f4f4f4", "#f08a8b", "#c42a2b")
# community colours and labels aligned to the genus communities (01_networks.R, cmap); 0 = unassigned grey
pal_of <- function(rk) c("0" = "#bdbdbd", setNames(res[[rk]]$cmap$colour, res[[rk]]$cmap$id))
lab_of <- function(rk) c("0" = "none", setNames(res[[rk]]$cmap$label, res[[rk]]$cmap$id))
short <- function(x) sub("^(.)[a-z]+_", "\\1. ", sub("_sp", " sp", x))

## N1 overview -------------------------------------------------------------------------------------------------------------
s <- copy(summ); s[, level := factor(level, ranks)]
e1 <- melt(s[, .(level, `marginal +` = edges_pos, `marginal -` = edges_neg, `direct +` = direct_pos, `direct -` = direct_neg)], id.vars = "level")
e1[, kind := sub(" .*", "", variable)]; e1[, sign := ifelse(grepl("\\+", variable), "positive", "negative")]
p1a <- ggplot(e1, aes(level, value / s$pairs[match(level, s$level)], fill = sign)) + geom_col(position = "dodge", width = .7) + facet_wrap(~ kind) +
  scale_fill_manual(values = c(positive = "#c42a2b", negative = "#1757ac"), name = NULL) + scale_y_continuous(labels = scales::percent) +
  labs(title = "A  Edge density beyond chance", x = NULL, y = "% of taxon pairs") + th + theme(axis.text.x = element_text(angle = 30, hjust = 1))
p1b <- ggplot(s[!is.na(Q_null)], aes(level)) + geom_errorbar(aes(ymin = Q_null - 2 * Q_null_sd, ymax = Q_null + 2 * Q_null_sd), width = .2, colour = "#8a8a8a") +
  geom_point(aes(y = Q_null, colour = "rewired null (mean ± 2 SD)"), size = 2) + geom_point(aes(y = Q, colour = "observed"), size = 3) +
  geom_text(aes(y = Q, label = paste0(communities, " comm.")), nudge_x = .32, size = 2.8) +
  scale_colour_manual(values = c(observed = "#c42a2b", `rewired null (mean ± 2 SD)` = "#8a8a8a"), name = NULL) +
  labs(title = "B  Modularity vs degree-preserving rewiring", x = NULL, y = "modularity Q") + th + theme(axis.text.x = element_text(angle = 30, hjust = 1))
p1c <- ggplot(rbindlist(lapply(ranks, function(rk) data.table(level = rk, ari = res[[rk]]$ari_boot)))[, level := factor(level, ranks)], aes(level, ari)) +
  geom_boxplot(fill = "#d9e6f7", outlier.size = .5) + labs(title = "C  Community stability (bootstrap ARI)", x = NULL, y = "adjusted Rand index") + th +
  theme(axis.text.x = element_text(angle = 30, hjust = 1)) + coord_cartesian(ylim = c(0, 1))
a1 <- asr[type != "direct positive" | TRUE]; a1[, lab := paste(level, "within", by)]; a1[, lab := factor(lab, rev(unique(lab)))]
p1d <- ggplot(a1, aes(ratio, lab, colour = type)) + geom_vline(xintercept = 1, colour = "#8a8a8a") + geom_point(size = 2) +
  scale_x_log10() + scale_colour_manual(values = c(positive = "#c42a2b", negative = "#1757ac", `direct positive` = "#e6a23c"), name = NULL) +
  labs(title = "D  Edges within the same higher taxon (obs / exp)", x = "observed / expected (log)", y = NULL) + th
ggsave(file.path(od, "N1_overview.png"), (p1a | p1b) / (p1c | p1d) + plot_layout(heights = c(1, 1.4)), width = 13, height = 10, dpi = 200, bg = "white")

## N2 network maps -----------------------------------------------------------------------------------------------------------
netplot <- function(rk, nlab = 25, neg = TRUE, title = rk) {
  r <- res[[rk]]; nd <- copy(r$nd); e <- r$ed[edge == TRUE]
  g <- graph_from_data_frame(e[, .(a, b, r, w = abs(r), sign = ifelse(r > 0, "positive", "negative"))], directed = FALSE, vertices = nd[, .(taxon, community, mean_pct, Phylum = if ("Phylum" %in% names(nd)) Phylum else taxon)])
  # layout from positive edges only, so communities sit together and negative edges span between them
  lay <- r$layout[V(g)$name, ]  # shared layout from 01_networks.R
  V(g)$lab <- ifelse(rank(-V(g)$mean_pct) <= nlab, short(V(g)$name), NA)
  ggraph(g, layout = "manual", x = lay[, 1], y = lay[, 2]) +
    { if (neg) geom_edge_link(aes(filter = sign == "negative", alpha = w), colour = "#1757ac", linewidth = .25) } +
    geom_edge_link(aes(filter = sign == "positive", alpha = w), colour = "#c42a2b", linewidth = .35) +
    scale_edge_alpha(range = c(.05, .6), guide = "none") +
    geom_node_point(aes(fill = factor(community), size = mean_pct), shape = 21, colour = "white", stroke = .3) +
    geom_node_text(aes(label = lab), size = 2.3, repel = TRUE, fontface = "italic", max.overlaps = 30, segment.size = .2) +
    scale_fill_manual(values = pal_of(rk), name = "community", labels = function(x) lab_of(rk)[x]) +
    scale_size_area(max_size = 9, name = "mean %", breaks = c(.1, 1, 5, 20)) +
    labs(title = sprintf("%s: %d taxa, %d positive (red) / %d negative (blue) edges, Q = %.2f", title, nrow(nd), sum(e$r > 0), sum(e$r < 0), r$Q)) +
    theme_void(base_size = 10) + theme(plot.title = element_text(face = "bold", size = 10), legend.position = "right") +
    guides(fill = guide_legend(override.aes = list(size = 4)))
}
for (rk in c("Order", "Family", "Genus", "Species")) ggsave(file.path(od, sprintf("N2_network_%s.png", rk)), netplot(rk, nlab = ifelse(rk == "Species", 30, 40)),
  width = 11, height = 9, dpi = 200, bg = "white")
ggsave(file.path(od, "N2_networks_panel.png"), (netplot("Family", 20) | netplot("Genus", 20)) / (netplot("Order", 15) | netplot("Species", 20)), width = 20, height = 17, dpi = 160, bg = "white")

## N3 genus heatmap: upper = marginal r, lower = direct (partial) correlation, ordered by community and H ------------------------
r <- res$Genus; nd <- copy(r$nd); nd[, ord := order(order(community == 0, community, -r_H))]
tx <- nd[order(ord), taxon]
R <- r$R[tx, tx]; P <- r$P[tx, tx]
hm <- CJ(i = seq_along(tx), j = seq_along(tx)); hm[, v := ifelse(i < j, R[cbind(i, j)], ifelse(i > j, P[cbind(i, j)] * 2, NA))]
cm <- nd[match(tx, taxon), community]; bnd <- which(diff(cm) != 0) + .5
p3 <- ggplot(hm, aes(j, i, fill = pmax(pmin(v, .6), -.6))) + geom_raster() +
  geom_vline(xintercept = bnd, colour = "#191919", linewidth = .2) + geom_hline(yintercept = bnd, colour = "#191919", linewidth = .2) +
  annotate("tile", x = 0, y = seq_along(tx), fill = pal_of("Genus")[as.character(cm)], width = 1.5) + annotate("tile", y = 0, x = seq_along(tx), fill = pal_of("Genus")[as.character(cm)], height = 1.5) +
  scale_fill_gradientn(colours = div, limits = c(-.6, .6), name = "upper: r\nlower: 2 × partial r", na.value = "white") +
  scale_y_reverse(breaks = seq_along(tx), labels = tx, expand = c(0, 0)) + scale_x_continuous(breaks = seq_along(tx), labels = tx, expand = c(0, 0), position = "top") +
  labs(title = "Genus co-abundance: marginal correlation (upper triangle) and direct partial correlation (lower), ordered by community then by association with H", x = NULL, y = NULL) +
  th + theme(axis.text.x = element_text(angle = 90, hjust = 0, size = 4.5, face = "italic"), axis.text.y = element_text(size = 4.5, face = "italic"), legend.position = "right", panel.grid = element_blank())
ggsave(file.path(od, "N3_genus_heatmap.png"), p3, width = 13, height = 12, dpi = 220, bg = "white")

## N4 communities vs gradients and between-community relations ------------------------------------------------------------------
clab <- function(rk, k) { nd <- res[[rk]]$nd[community == k][order(-mean_pct)]; sprintf("%s %s: %s", substr(rk, 1, 3), lab_of(rk)[as.character(k)], paste(short(head(nd$taxon, 3)), collapse = ", ")) }
cg <- rbindlist(lapply(c("Order", "Family", "Genus", "Species"), function(rk) { m <- res[[rk]]$cg; sz <- table(res[[rk]]$nd$community)
  k <- seq_len(nrow(m)); keep <- k[sz[as.character(k)] >= 3]
  rbindlist(lapply(keep, function(i) data.table(level = rk, comm = clab(rk, i), grad = colnames(m), r = m[i, ]))) }))
cg[, comm := factor(comm, rev(unique(comm)))]; cg[, level := factor(level, ranks)]
p4a <- ggplot(cg, aes(grad, comm, fill = r)) + geom_tile(colour = "white") + geom_text(aes(label = sprintf("%.2f", r)), size = 2.5) +
  facet_grid(level ~ ., scales = "free_y", space = "free_y") + scale_fill_gradientn(colours = div, limits = c(-1, 1)) +
  labs(title = "A  Community score (mean standardised CLR of members) vs gradients", x = NULL, y = NULL) + th + theme(legend.position = "right", axis.text.y = element_text(size = 7))
bm <- res$Genus$bmr; K <- nrow(bm); bdt <- CJ(i = seq_len(K), j = seq_len(K)); bdt[, v := bm[cbind(i, j)]]
gl <- sapply(seq_len(K), function(k) clab("Genus", k))
p4b <- ggplot(bdt, aes(factor(j), factor(i, rev(seq_len(K))), fill = v)) + geom_tile(colour = "white") + geom_text(aes(label = sprintf("%.2f", v)), size = 2.8) +
  scale_fill_gradientn(colours = div, limits = c(-.3, .3), oob = scales::squish, name = "mean r") + scale_y_discrete(labels = rev(gl)) + scale_x_discrete(labels = lab_of("Genus")[as.character(seq_len(K))]) +
  labs(title = "B  Genus communities: mean correlation within (diagonal) and between", x = NULL, y = NULL) + th + theme(legend.position = "right", axis.text.y = element_text(size = 7))
ggsave(file.path(od, "N4_communities_gradients.png"), p4a / p4b + plot_layout(heights = c(2.6, 1)), width = 10, height = 13, dpi = 200, bg = "white")

## N5 cross-rank flows: each species carries its own, its genus' and its family's community (abundance-weighted) ------------------
sp <- res$Species$nd; ge <- res$Genus$nd; fa <- res$Family$nd
fl <- sp[, .(w = mean_pct, Species = community, Genus = ge$community[match(Genus, ge$taxon)], Family = fa$community[match(Family, fa$taxon)])]
fl <- fl[!is.na(Genus) & !is.na(Family)]
fl <- fl[, .(w = sum(w)), by = .(Family, Genus, Species)]; fl[, id := .I]; fl[, flow := factor(Species)]
# strata labelled by rank + community + its 2 most abundant members, so equal numbers at different ranks are not read as the same group
slab <- function(rk, k) if (k == 0) paste(substr(rk, 1, 3), "none") else { nd <- res[[rk]]$nd[community == k][order(-mean_pct)]
  sprintf("%s %s\n%s", substr(rk, 1, 3), lab_of(rk)[as.character(k)], paste(short(head(nd$taxon, 2)), collapse = ", ")) }
fll <- melt(fl, id.vars = c("id", "w", "flow"), variable.name = "rank", value.name = "community")
fll[, stratum := mapply(slab, as.character(rank), community)]; fll[, rank := factor(rank, c("Family", "Genus", "Species"))]
p5 <- ggplot(fll, aes(x = rank, stratum = stratum, alluvium = id, y = w)) +
  # no colour = NA in geom_flow: it suppresses the flows in ggalluvial 0.12.5 + ggplot2 3.5.2
  geom_flow(aes(fill = flow), alpha = .55, width = .38) + geom_stratum(fill = "#f4f4f4", colour = "#8a8a8a", width = .38, linewidth = .2) +
  geom_text(stat = "stratum", aes(label = ifelse(after_stat(prop) > .015, after_stat(stratum), "")), size = 2.3, lineheight = .85) +
  scale_fill_manual(values = pal_of("Species"), name = "species\ncommunity", labels = function(x) lab_of("Species")[x]) +
  labs(title = sprintf("Community membership across ranks: %d species, each carried to its genus' and family's community (height = mean %%)", nrow(sp)),
       x = NULL, y = "mean relative abundance (%)") + th + theme(legend.position = "right")
ggsave(file.path(od, "N5_cross_rank_flows.png"), p5, width = 10, height = 7, dpi = 200, bg = "white")

## N6 direct (conditional) genus network --------------------------------------------------------------------------------------
dirplot <- function(rk) {
  r <- res[[rk]]; nd <- r$nd; e <- r$ed[pcor != 0]
  g <- graph_from_data_frame(e[, .(a, b, pcor, w = abs(pcor), sign = ifelse(pcor > 0, "positive", "negative"), marg = ifelse(edge, "also marginal", "direct only"))],
                             directed = FALSE, vertices = nd[, .(taxon, community, mean_pct)])
  g <- delete_vertices(g, degree(g) == 0)
  ggraph(g, layout = "fr", weights = 1 / (E(g)$w + .05)) +
    geom_edge_link(aes(colour = sign, width = w, linetype = marg), alpha = .7) +
    scale_edge_colour_manual(values = c(positive = "#c42a2b", negative = "#1757ac"), name = NULL) + scale_edge_width(range = c(.3, 2.2), name = "|partial r|") +
    scale_edge_linetype_manual(values = c(`also marginal` = "solid", `direct only` = "22"), name = NULL) +
    geom_node_point(aes(fill = factor(community), size = mean_pct), shape = 21, colour = "white") +
    geom_node_text(aes(label = short(name)), size = 2.3, repel = TRUE, fontface = "italic", max.overlaps = 50, segment.size = .2) +
    scale_fill_manual(values = pal_of(rk), name = "marginal\ncommunity", labels = function(x) lab_of(rk)[x]) + scale_size_area(max_size = 8, name = "mean %") +
    labs(title = sprintf("%s: direct links (partial correlation beyond the permutation null, |partial r| >= 0.1): %d positive, %d negative", rk, sum(e$pcor > 0), sum(e$pcor < 0))) +
    theme_void(base_size = 10) + theme(plot.title = element_text(face = "bold", size = 10), legend.position = "right") + guides(fill = guide_legend(override.aes = list(size = 4)))
}
ggsave(file.path(od, "N6_direct_genus.png"), dirplot("Genus"), width = 13, height = 10, dpi = 200, bg = "white")
ggsave(file.path(od, "N6_direct_species.png"), dirplot("Species"), width = 14, height = 11, dpi = 200, bg = "white")

## N7 phylum and class correlation matrices (too few taxa for a useful graph) ------------------------------------------------------
mat <- function(rk) { r <- res[[rk]]; tx <- r$nd[order(-mean_pct), taxon]; e <- r$ed
  m <- CJ(a = tx, b = tx)[a != b]; m[, key := paste(pmin(a, b), pmax(a, b))]; e[, key := paste(pmin(a, b), pmax(a, b))]
  m <- merge(m, e[, .(key, r, edge, pcor, pcor_raw)], by = "key"); m[, up := match(a, tx) < match(b, tx)]
  m[, v := ifelse(up, r, pcor_raw)]; m[, star := ifelse(up, ifelse(edge, "*", ""), ifelse(pcor != 0, "*", ""))]
  ggplot(m, aes(factor(b, tx), factor(a, rev(tx)), fill = v)) + geom_tile(colour = "white") + geom_text(aes(label = paste0(sprintf("%.2f", v), star)), size = 2.4) +
    scale_fill_gradientn(colours = div, limits = c(-.7, .7), oob = scales::squish, name = NULL) +
    labs(title = sprintf("%s: upper = r, lower = partial r; * = edge beyond chance", rk), x = NULL, y = NULL) + th +
    theme(axis.text.x = element_text(angle = 45, hjust = 1), legend.position = "right") }
ggsave(file.path(od, "N7_phylum_class.png"), mat("Phylum") / mat("Class") + plot_layout(heights = c(1, 1.6)), width = 10, height = 13, dpi = 200, bg = "white")
cat("figures written to", od, "\n")
