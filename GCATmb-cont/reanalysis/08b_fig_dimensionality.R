# Figure S1 and Tables S10-S12: number of dimensions (separation, replication, invariance, host information) and rotation
suppressMessages({library(ggplot2); library(patchwork)})
th <- theme_minimal(base_size = 10) + theme(panel.grid.minor = element_blank(), plot.title = element_text(face = "bold", size = 10),
        panel.grid.major = element_line(colour = "#e6e6e6", linewidth = .3), legend.position = "bottom", text = element_text(colour = "#191919"))
e <- readRDS("reanalysis/out/02e_dimensionality.rds"); f <- read.csv("reanalysis/out/02f_ndim_criteria.csv")
sub <- read.csv("reanalysis/out/02g_subspace_cancor.csv", row.names = 1); bm <- read.csv("reanalysis/out/02g_bcv_map.csv"); rotab <- read.csv("reanalysis/out/02f_rotation.csv")
nice <- c(clr_cov = "CLR (main)", clr_cor = "CLR, unit variance", clr_pseudocount = "CLR, fixed pseudocount", log_rel = "log relative abundance",
          hellinger = "Hellinger", genus_clr = "Genus CLR", species_prev1pct = "Species, 1% prevalence", species_prev25pct = "Species, 25% prevalence",
          bray_curtis_pcoa = "Bray-Curtis PCoA")
seq_fill <- scale_fill_gradientn(colours = c("#f4f8fd", "#b6d5f8", "#6aabf1", "#2370cd", "#0e3d7e"), limits = c(0, 1), name = NULL)
ink <- function(v) ifelse(v > 0.6, "white", "#191919")

# B: replication heatmap (weakest-axis 5th-percentile congruence, k = 2..6)
B0 <- do.call(rbind, lapply(seq_len(nrow(f)), function(i) if (!is.na(f$split_p05_k2_6[i])) data.frame(rep = f$representation[i], k = 2:6,
  v = as.numeric(strsplit(f$split_p05_k2_6[i], "/")[[1]]))))
B0$rep <- factor(nice[B0$rep], levels = rev(nice))
B <- ggplot(B0, aes(factor(k), rep, fill = v)) + geom_tile(colour = "white", linewidth = 2) + geom_text(aes(label = sprintf("%.2f", v), colour = I(ink(v))), size = 3) +
  seq_fill + labs(title = "B  Split-half replication of k varimax axes in each representation", subtitle = "5th-percentile congruence of the weakest axis (50 splits)", x = "k", y = NULL) + th +
  theme(legend.position = "none", panel.grid.major = element_blank())
# D: host information added by the k-th axis
D <- ggplot(e$summE, aes(factor(k), sum_dAIC)) + geom_col(fill = "#257de0", width = .55) +
  geom_text(aes(label = round(sum_dAIC)), vjust = -.4, size = 3, colour = "#191919") +
  labs(title = "A  Host information added by the k-th axis", subtitle = "sum of ΔAIC over 10 host characteristics", x = "k (axes in the solution)", y = "ΔAIC") + th
fig <- (D | B) + plot_layout(widths = c(1, 1.3))
ggsave("paper-v8/figures/FigS1_dimensionality.png", fig, width = 13, height = 5.2, dpi = 300, bg = "white")

# tables
t10 <- f[, c("representation", "n_features", "var_pc1_5", "gap", "gap_boot_agree", "ED", "split", "split_p05_k2_6", "PA", "IC2", "EKC", "MAP", "BCV")]
t10$representation <- nice[t10$representation]
t10 <- merge(t10, data.frame(representation = nice[bm$representation], BCV_uncapped = bm$BCV, MAP_uncapped = bm$MAP), all.x = TRUE, sort = FALSE)
names(t10) <- sub("^split$", "split_half_k", names(t10))
write.csv(t10, "paper-v8/tables/TableS10_dimension_criteria_by_representation.csv", row.names = FALSE)
s11 <- data.frame(representation = nice[rownames(sub)], round(sub, 3)); write.csv(s11, "paper-v8/tables/TableS11_subspace_invariance.csv", row.names = FALSE)
write.csv(rotab, "paper-v8/tables/TableS12_rotation_comparison.csv", row.names = FALSE)
cat("done\n")
