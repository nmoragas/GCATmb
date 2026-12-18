# Networks coloured by the paper dimensions (G1-G3, H) and by host/lifestyle factors, on the shared layout with community hulls;
# community x factor heatmaps.
suppressMessages({library(data.table); library(ggplot2); library(patchwork)})
o <- readRDS("networks/out/01_networks.rds"); res <- o$res
fx <- readRDS("networks/out/03_factors.rds"); out <- fx$out; lab <- fx$lab; grp <- fx$grp
od <- "networks/fig"
div <- c("#1757ac", "#6aabf1", "#f4f4f4", "#f08a8b", "#c42a2b")
# community colours and labels aligned to the genus communities (01_networks.R, cmap)
pal_of <- function(rk) setNames(res[[rk]]$cmap$colour, res[[rk]]$cmap$id)
lab_of <- function(rk) setNames(res[[rk]]$cmap$label, res[[rk]]$cmap$id)
th <- theme_minimal(base_size = 10) + theme(panel.grid.minor = element_blank(), plot.title = element_text(face = "bold", size = 10),
        panel.grid.major = element_line(colour = "#e6e6e6", linewidth = .3), text = element_text(colour = "#191919"))

## convex hull per community (>= 3 members), pushed out from its centroid so the outline clears the nodes
hulls <- function(rk, pad = .06) { r <- res[[rk]]; L <- r$layout; m <- r$nd$community; sp <- diff(range(L)) * pad
  rbindlist(lapply(setdiff(unique(m), 0), function(k) { P <- L[m == k, , drop = FALSE]; if (nrow(P) < 3) return(NULL)
    h <- P[chull(P), , drop = FALSE]; c0 <- colMeans(P); v <- sweep(h, 2, c0); h <- h + v / sqrt(rowSums(v^2)) * sp
    data.table(community = k, x = h[, 1], y = h[, 2], cx = c0[1], cy = max(h[, 2]) + sp / 2) })) }

## one map: nodes coloured by value v (named by taxon), significance as outline, positive edges only (grey) for structure
mapv <- function(rk, v, sig, title, lim, hl = TRUE, lab_n = 0, base = 9) {
  r <- res[[rk]]; L <- r$layout; nd <- r$nd
  e <- r$ed[edge & r > 0]; seg <- data.table(x = L[e$a, 1], y = L[e$a, 2], xend = L[e$b, 1], yend = L[e$b, 2], w = e$r)
  pt <- data.table(taxon = nd$taxon, x = L[nd$taxon, 1], y = L[nd$taxon, 2], v = v[nd$taxon], s = sig[nd$taxon], size = nd$mean_pct)
  pt[, lbl := ifelse(rank(-size) <= lab_n, gsub("_", " ", taxon), NA)]
  h <- hulls(rk)
  p <- ggplot() + geom_segment(data = seg, aes(x, y, xend = xend, yend = yend, alpha = w), colour = "#9a9a9a", linewidth = .2) +
    scale_alpha(range = c(.05, .35), guide = "none")
  if (hl && nrow(h)) p <- p + geom_polygon(data = h, aes(x, y, group = community, colour = factor(community)), fill = NA, linewidth = .5, linetype = "22") +
    geom_text(data = unique(h[, .(community, cx, cy)]), aes(cx, cy, label = lab_of(rk)[as.character(community)], colour = factor(community)), size = base / 3.6, fontface = "bold") +
    scale_colour_manual(values = pal_of(rk), guide = "none")
  p <- p + geom_point(data = pt[order(s)], aes(x, y, fill = pmax(pmin(v, lim), -lim), size = size, stroke = ifelse(s, .55, .15)), shape = 21, colour = ifelse(pt[order(s)]$s, "#191919", "#ffffff")) +
    scale_fill_gradientn(colours = div, limits = c(-lim, lim), name = NULL) + scale_size_area(max_size = 6, guide = "none") +
    { if (lab_n > 0) geom_text(data = pt, aes(x, y, label = lbl), size = 2.1, fontface = "italic", vjust = -1.1, na.rm = TRUE) } +
    labs(title = title) + coord_equal() + theme_void(base_size = base) + theme(plot.title = element_text(face = "bold", size = base, hjust = .5), legend.key.height = unit(.5, "cm"))
  p
}

## N8: paper dimensions (r of each taxon with G1, G2, G3, H; |r| >= 0.1 outlined, n = 1,292 so |r| >= 0.1 is p < 0.001)
dimfig <- function(rk, lab_n) {
  nd <- res[[rk]]$nd
  ps <- lapply(c("G1", "G2", "G3", "H"), function(k) { v <- setNames(nd[[paste0("r_", k)]], nd$taxon)
    mapv(rk, v, abs(v) >= .1, c(G1 = "G1 transit-diversity", G2 = "G2 Prevotella colonisation", G3 = "G3 disturbance (Bacteroides dominance)", H = "H favourable-disturbed")[k], .8, lab_n = lab_n, base = 10) })
  wrap_plots(ps, ncol = 2, guides = "collect") + plot_annotation(title = sprintf("%s network coloured by correlation of each taxon (residual CLR) with the paper dimensions; communities outlined", rk),
    caption = "Red = higher with the dimension, blue = lower. Black outline: |r| >= 0.1. Grey lines: positive co-abundance edges. Layout and communities as in N2.",
    theme = theme(plot.title = element_text(face = "bold", size = 11)))
}
ggsave(file.path(od, "N8_dimensions_Genus.png"), dimfig("Genus", 14), width = 14, height = 13, dpi = 200, bg = "white")
ggsave(file.path(od, "N8_dimensions_Species.png"), dimfig("Species", 0), width = 14, height = 13, dpi = 200, bg = "white")
ggsave(file.path(od, "N8_dimensions_Family.png"), dimfig("Family", 12), width = 14, height = 13, dpi = 200, bg = "white")

## N9: factors (partial r adjusted for age and sex; outline = q < 0.05), common colour scale +-0.25
facfig <- function(rk) {
  ta <- out[[rk]]$taxa
  ps <- lapply(names(lab), function(k) { a <- ta[factor == k]; mapv(rk, setNames(a$r, a$taxon), setNames(a$q < .05, a$taxon), lab[[k]], .25, base = 8) })
  wrap_plots(ps, ncol = 5, guides = "collect") + plot_annotation(title = sprintf("%s network coloured by host, lifestyle, diet and gut/medication factors", rk),
    caption = "Partial correlation of each taxon (residual CLR) with the factor, adjusted for age and sex; colour capped at +-0.25. Black outline: BH q < 0.05 (all taxa x factors). Dashed outlines: communities (N2).",
    theme = theme(plot.title = element_text(face = "bold", size = 11)))
}
ggsave(file.path(od, "N9_factors_Genus.png"), facfig("Genus"), width = 17, height = 15, dpi = 170, bg = "white")
ggsave(file.path(od, "N9_factors_Species.png"), facfig("Species"), width = 17, height = 15, dpi = 170, bg = "white")

## N10: community x (dimensions + factors) heatmap, Family / Genus / Species
hm <- rbindlist(lapply(c("Family", "Genus", "Species"), function(rk) { r <- res[[rk]]; sz <- table(r$nd$community); cg <- r$cg
  keep <- as.integer(names(sz)[sz >= 3 & names(sz) != "0"])
  nm <- sapply(keep, function(k) { x <- r$nd[community == k][order(-mean_pct)]; sprintf("%s %s", lab_of(rk)[as.character(k)], paste(sub("^(.)[a-z]+_", "\\1. ", head(x$taxon, 2)), collapse = ", ")) })
  a <- out[[rk]]$comm[community %in% lab_of(rk)[as.character(keep)]]
  rbind(rbindlist(lapply(seq_along(keep), function(i) data.table(rank = rk, comm = nm[i], var = c("G1", "G2", "G3", "H"), group = "dimensions", r = cg[keep[i], ], sig = abs(cg[keep[i], ]) >= .1))),
        a[, .(rank = rk, comm = nm[match(community, lab_of(rk)[as.character(keep)])], var = lab[factor], group = grp[factor], r, sig = q < .05)]) }))
hm[, var := factor(var, c("G1", "G2", "G3", "H", unname(lab)))]; hm[, group := factor(group, c("dimensions", "host", "lifestyle", "diet", "gut/medication"))]
hm[, comm := factor(comm, rev(unique(comm)))]; hm[, rank := factor(rank, c("Family", "Genus", "Species"))]
hm[, fillv := ifelse(group == "dimensions", r / 4, r)]  # dimensions on a 4x wider scale so the factor colours stay readable
p10 <- ggplot(hm, aes(var, comm, fill = pmax(pmin(fillv, .25), -.25))) + geom_tile(colour = "white") +
  geom_text(aes(label = ifelse(sig, sprintf("%.2f", r), "")), size = 2.3) +
  facet_grid(rank ~ group, scales = "free", space = "free") + scale_fill_gradientn(colours = div, limits = c(-.25, .25), name = "partial r\n(dimensions: r/4)") +
  labs(title = "Community scores vs paper dimensions and factors", subtitle = "Factors: partial r adjusted for age and sex, value shown where BH q < 0.05. Dimensions: r (shown where |r| >= 0.1), colour on a 4x wider scale.",
       x = NULL, y = NULL) + th + theme(axis.text.x = element_text(angle = 50, hjust = 1), axis.text.y = element_text(size = 7.5), strip.text.y = element_text(face = "bold"), legend.position = "right")
ggsave(file.path(od, "N10_communities_factors.png"), p10, width = 15, height = 11, dpi = 200, bg = "white")
cat("N8-N10 written\n")
