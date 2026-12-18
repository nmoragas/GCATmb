# Prevotella species on the UHGG bac120 species tree with ANI clusters, set beside their G2/G3 loadings, abundance in GCAT and where
# their genomes come from worldwide. Inputs: 24a_prevotella_genomes.py outputs; tree and metadata fetched by 24_prevotella_genomes.sh.
# P. copri complex = species connected to P. copri_A at ANI >= 85% (skani; distinct species within the complex sit at ~85-90%).
suppressMessages({library(data.table); library(ggplot2); library(patchwork); library(ape); library(ggtree)})
od <- "paper-v8/figures/explore"
th <- theme_minimal(base_size = 10) + theme(panel.grid.minor = element_blank(), plot.title = element_text(face = "bold", size = 10), text = element_text(colour = "#191919"))
sp <- fread("reanalysis/out/24_prevotella_species.csv"); ani <- fread("reanalysis/out/24_prevotella_ani.csv")
sp[, key := sub(" ", "_", species)]
# GCAT names drop the GTDB suffix ("Prevotella copri_A" is "Prevotella_copri" in the Kraken/Bracken table)
sp[, key_gcat := sub("_[A-Z]$", "", key)]
ld <- fread("reanalysis/out/02d_species_loadings_G1-3.csv")
core <- readRDS("audit/out/02_core.rds"); rel <- core$otu / rowSums(core$otu)
sp[, `:=`(G2 = ld$G2[match(key_gcat, ld$species)], G3 = ld$G3[match(key_gcat, ld$species)],
          mean_pct = 100 * colMeans(rel)[key_gcat], prev = colMeans(rel > 1e-4)[key_gcat])]

# ANI >= 85% components: P. copri complex = the component containing P. copri_A
e <- ani[ani >= 85]; g <- igraph::graph_from_data_frame(e[, .(query, reference)], directed = FALSE, vertices = sp$rep)
comp <- igraph::components(g)$membership; sp[, ani_cluster := comp[rep]]
cc <- sp[species == "Prevotella copri_A", ani_cluster]; sp[, copri_complex := ani_cluster == cc]
sp[, ani_copri := ani[query == sp[species == "Prevotella copri_A", rep]][match(sp$rep, reference), ani]]
cat("P. copri complex (ANI >= 85% component):", sum(sp$copri_complex), "species\n")
print(sp[copri_complex == TRUE][order(-mean_pct), .(species, ani_copri, G2 = round(G2, 2), G3 = round(G3, 2), mean_pct = round(mean_pct, 2), n_genomes, pct_west, top_countries)])
cat("\nP. rara:\n"); print(sp[species == "Prevotella rara", .(species, G2, G3, mean_pct, n_genomes, pct_west, top_countries)])
# do G2 loadings separate the complex from other Prevotella? (species detected in GCAT)
d <- sp[!is.na(G2) & prev >= .05]
cat("\nG2 loading, detected species (>0.01% in >=5%): complex median", round(median(d[copri_complex == TRUE, G2]), 2), "(n", d[copri_complex == TRUE, .N], ") vs other",
    round(median(d[copri_complex == FALSE, G2]), 2), "(n", d[copri_complex == FALSE, .N], "); Wilcoxon p", signif(wilcox.test(G2 ~ copri_complex, d)$p.value, 2), "\n")
cat("share of GCAT Prevotella reads in the complex:", round(100 * sum(sp[copri_complex == TRUE, mean_pct], na.rm = TRUE) / sum(sp$mean_pct, na.rm = TRUE), 1), "%\n")
cat("% Westernised-population genomes: complex median", sp[copri_complex == TRUE, median(pct_west, na.rm = TRUE)], " other", sp[copri_complex == FALSE, median(pct_west, na.rm = TRUE)], "\n")
cat("cor(G2 loading, % Westernised genomes) among detected species:", round(cor(d$G2, d$pct_west, use = "complete", method = "spearman"), 2), "\n")

## figure: tree of the Prevotella species detected in GCAT (>= 5% of participants), with annotation columns
tr <- read.tree(".tmp/uhgg/bac120_iqtree.nwk")
keep <- d$rep; tr <- keep.tip(tr, keep)
lab <- sp[match(tr$tip.label, rep)]
tip <- data.table(label = tr$tip.label, name = sub("Prevotella ", "P. ", lab$species), complex = lab$copri_complex)
p <- ggtree(tr, linewidth = .3) %<+% tip + geom_tiplab(aes(label = name, colour = complex), size = 2.4, offset = .005, show.legend = FALSE) +
  scale_colour_manual(values = c(`TRUE` = "#c42a2b", `FALSE` = "#191919")) + xlim(0, max(node.depth.edgelength(tr)) * 1.9) +
  scale_y_continuous(limits = c(.5, Ntip(tr) + .5), expand = c(0, 0)) +
  labs(title = "A  Prevotella species in GCAT, UHGG species tree\n(red = P. copri complex: ANI >= 85% to P. copri_A)")
# annotation rows use the y position of each tip in the drawn tree, so rows always match the tips
ty <- as.data.table(p$data)[isTip == TRUE, .(rep = label, y)]
an <- lab[match(ty$rep, rep), .(rep, G2, G3, mean_pct, pct_west)][, y := ty$y]
ys <- scale_y_continuous(limits = c(.5, Ntip(tr) + .5), expand = c(0, 0))
hm <- melt(an[, .(y, `G2 loading` = G2, `G3 loading` = G3)], id.vars = "y")
pH <- ggplot(hm, aes(variable, y, fill = pmax(pmin(value, 3.5), -3.5))) + geom_tile(colour = "white") + geom_text(aes(label = sprintf("%.1f", value)), size = 2) +
  scale_fill_gradientn(colours = c("#1757ac", "#6aabf1", "#f4f4f4", "#f08a8b", "#c42a2b"), limits = c(-3.5, 3.5), name = "loading") +
  ys + scale_x_discrete(position = "top") + labs(x = NULL, y = NULL, title = "B") + th + theme(axis.text.y = element_blank(), panel.grid = element_blank())
pM <- ggplot(an, aes(mean_pct, y)) + geom_col(orientation = "y", fill = "#3b6fd1", width = .7) + ys + scale_x_sqrt() +
  labs(x = "mean % in GCAT", y = NULL, title = "C") + th + theme(axis.text.y = element_blank(), panel.grid.major.y = element_blank())
pW <- ggplot(an, aes(pct_west, y)) + geom_col(orientation = "y", fill = "#8a8a8a", width = .7) + ys +
  labs(x = "% of UHGG genomes from\nEurope/N America/Oceania", y = NULL, title = "D") + th + theme(axis.text.y = element_blank(), panel.grid.major.y = element_blank())
ggsave(file.path(od, "V15_prevotella_genomes.png"), p + pH + pM + pW + plot_layout(widths = c(4, 1, 1, 1)), width = 15, height = 12, dpi = 200, bg = "white")
fwrite(sp[, .(rep, species, copri_complex, ani_copri, G2, G3, mean_pct, prev, n_genomes, isolates, pct_west, pct_europe, pct_asia, pct_africa, pct_south_america, top_countries)][order(-copri_complex, -mean_pct)],
       "reanalysis/out/24_prevotella_species_annot.csv")
