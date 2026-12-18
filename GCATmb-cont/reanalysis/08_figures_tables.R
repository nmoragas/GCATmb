# Phase D5: figures and tables for the amended manuscript (paper-v8/).
suppressMessages({library(ggplot2); library(patchwork)})
dir.create("paper-v8/figures", recursive = TRUE, showWarnings = FALSE); dir.create("paper-v8/tables", showWarnings = FALSE)
core <- readRDS("audit/out/02_core.rds"); p <- readRDS("reanalysis/out/02_patterns.rds"); ax <- readRDS("reanalysis/out/02d_axes.rds")
cx <- readRDS("reanalysis/out/02c_axes.rds"); a <- readRDS("reanalysis/out/04_assoc.rds"); tp <- readRDS("reanalysis/out/05_temporal.rds")
coefs <- read.csv("reanalysis/out/04_coefs.csv")
e2 <- readRDS("reanalysis/out/02e_dimensionality.rds"); sub <- read.csv("reanalysis/out/02g_subspace_cancor.csv", row.names = 1)
pw <- read.csv("reanalysis/out/06_pathways_linda.csv"); nd <- read.csv("reanalysis/out/06_nondefining_species_linda.csv")
# palette: validated categorical slots (gradients)
colG <- c(G1 = "#257de0", G2 = "#f47230", G3 = "#00b894")
gname <- c(G1 = "G1 transit-associated\n(Oscillospirales vs Bifidobacterium)",
           G2 = "G2 Prevotella\n(vs Bacteroides/Akkermansia)",
           G3 = "G3 Bacteroides dominance\n(vs Christensenellales/methanogens)")
gshort <- c(G1 = "G1 transit", G2 = "G2 Prevotella", G3 = "G3 Bacteroides")
th <- theme_minimal(base_size = 10) + theme(panel.grid.minor = element_blank(), plot.title = element_text(face = "bold", size = 10),
        panel.grid.major = element_line(colour = "#e6e6e6", linewidth = .3), legend.position = "bottom", text = element_text(colour = "#191919"))

## ---- Figure 1: structure (data-driven: continuum, separation, replication, invariance) ----
S <- data.frame(PC1 = p$S[, 1], PC2 = p$S[, 2], PC3 = p$S[, 3])
dens <- function(x, y, tt, xl, yl) ggplot(S, aes(.data[[x]], .data[[y]])) + geom_point(colour = "#9c9c9c", size = .6, alpha = .45) +
  geom_density_2d(colour = "#1757ac", linewidth = .35, bins = 8) + labs(title = tt, x = xl, y = yl) + th
f1a <- dens("PC1", "PC2", "A  One continuous cloud", sprintf("PC1 (%.1f%%)", 100 * p$ve[1]), sprintf("PC2 (%.1f%%)", 100 * p$ve[2]))
f1b <- dens("PC1", "PC3", "B  Third principal direction", sprintf("PC1 (%.1f%%)", 100 * p$ve[1]), sprintf("PC3 (%.1f%%)", 100 * p$ve[3]))
tn <- data.frame(t = p$t_null[, 2])
f1c <- ggplot(tn, aes(t)) + geom_histogram(bins = 40, fill = "#84b9f3", colour = "white", linewidth = .2) +
  geom_vline(xintercept = p$t_obs[2], colour = "#191919", linewidth = .6) +
  annotate("text", x = p$t_obs[2], y = Inf, label = sprintf(" observed %.3f\n p = %.2f", p$t_obs[2], p$p_perm[2]), hjust = 0, vjust = 1.3, size = 3) +
  labs(title = "C  No end-member (archetype) structure", x = "t-ratio (hull / minimal enclosing triangle)", y = "permutations") + th
f1d <- ggplot(e2$gapA, aes(factor(k), ratio)) + geom_hline(yintercept = 1, colour = "#9c9c9c", linewidth = .3) +
  geom_linerange(aes(ymin = lo, ymax = hi), colour = "#257de0", linewidth = .8) + geom_point(colour = "#257de0", size = 2.4) +
  labs(title = "D  Separation: eigenvalue ratio", subtitle = "95% bootstrap CI; largest after PC3 in 100% of resamples", x = "k",
       y = expression(lambda[k] / lambda[k + 1])) + th
rc <- do.call(rbind, lapply(names(cx$rot_cong), function(k) { r <- cx$rot_cong[[k]]
  data.frame(k = sub("k", "", k), axis = seq_len(nrow(r)), med = apply(r, 1, median), lo = apply(r, 1, quantile, .05)) }))
f1e <- ggplot(rc, aes(factor(axis), med)) + geom_hline(yintercept = .85, linetype = 2, colour = "#666666", linewidth = .3) +
  geom_pointrange(aes(ymin = lo, ymax = med), colour = "#257de0", size = .25) + facet_grid(~ paste0("k = ", k), scales = "free_x", space = "free_x") +
  labs(title = "E  Replication in random halves", subtitle = "varimax axes; median and 5th percentile of 100 splits", x = "axis within the k-axis solution",
       y = "Tucker congruence") + th
nice <- c(clr_cor = "CLR, unit variance", clr_pseudocount = "CLR, fixed pseudocount", log_rel = "log rel. abundance", hellinger = "Hellinger",
          genus_clr = "Genus CLR", species_prev1pct = "Species, 1% prev.", species_prev25pct = "Species, 25% prev.", bray_curtis_pcoa = "Bray-Curtis PCoA")
iv <- data.frame(rep = rep(rownames(sub), 6), k = rep(1:6, each = nrow(sub)), v = unlist(sub)); iv <- iv[iv$rep != "clr_cov", ]
iv$rep <- factor(nice[iv$rep], levels = rev(nice))
f1f <- ggplot(iv, aes(factor(k), rep, fill = v)) + geom_tile(colour = "white", linewidth = 1.5) +
  geom_text(aes(label = sprintf("%.2f", v), colour = I(ifelse(v > .6, "white", "#191919"))), size = 2.6) +
  scale_fill_gradientn(colours = c("#f4f8fd", "#b6d5f8", "#6aabf1", "#2370cd", "#0e3d7e"), limits = c(0, 1), guide = "none") +
  labs(title = "F  Invariance to data representation", subtitle = "leading k-dim subspace vs main CLR (smallest canonical r)", x = "k", y = NULL) +
  th + theme(panel.grid.major = element_blank())
fig1 <- (f1a | f1b | f1c) / (f1d | f1e | f1f) + plot_layout(heights = c(1, 1.1))
ggsave("paper-v8/figures/Fig1_structure.png", fig1, width = 15, height = 9, dpi = 300, bg = "white")

## ---- Figure 2: what the gradients are (genera, descriptive) + pathways --------
gmap <- read.csv("reanalysis/out/00_genus_map.csv")   # lineage genus (00_genus_map.R)
gl <- rowsum(ax$L, gmap$Genus[match(rownames(ax$L), gmap$species)])
top <- do.call(rbind, lapply(colnames(gl), function(g) { v <- sort(gl[, g]); v <- c(head(v, 7), tail(v, 7))
  data.frame(G = g, genus = names(v), load = v) }))
top$lab <- paste(top$G, top$genus, sep = "|")
f2a <- ggplot(top, aes(load, reorder(lab, load), fill = G)) + geom_col(width = .7) + facet_wrap(~ G, scales = "free", labeller = labeller(G = gname)) +
  scale_y_discrete(labels = function(x) sub(".*\\|", "", x)) + scale_fill_manual(values = colG, guide = "none") + geom_vline(xintercept = 0, linewidth = .3) +
  labs(title = "A  Genera at each pole (sum of species varimax loadings; descriptive, the species define the axes)", x = "summed loading", y = NULL) + th
pw$short <- sub(":.*", "", pw$pathway); pw$nm <- substr(gsub("&alpha;", "α", gsub("&beta;", "β", sub("^[^:]*: ", "", pw$pathway))), 1, 46)  # decode MetaCyc HTML entities
tpw <- do.call(rbind, lapply(c("G1", "G2", "G3"), function(g) { s <- pw[pw$dim == g & pw$q < 0.05, ]; s <- s[order(s$log2FoldChange), ]; rbind(head(s, 6), tail(s, 6)) }))
tpw$lab <- paste(tpw$dim, tpw$nm, sep = "|")
f2b <- ggplot(tpw, aes(log2FoldChange, reorder(lab, log2FoldChange), colour = dim)) +
  geom_pointrange(aes(xmin = log2FoldChange - 1.96 * lfcSE, xmax = log2FoldChange + 1.96 * lfcSE), size = .25) +
  facet_wrap(~ dim, scales = "free_y", labeller = labeller(dim = gshort)) + geom_vline(xintercept = 0, linewidth = .3) +
  scale_y_discrete(labels = function(x) sub(".*\\|", "", x)) + scale_colour_manual(values = colG, guide = "none") +
  labs(title = "B  MetaCyc pathways (not used to build the axes): LinDA log2FC per SD, mutually adjusted, + age, sex, batch", x = "log2 fold-change per +1 SD", y = NULL) + th
fig2 <- f2a / f2b + plot_layout(heights = c(1, 1))
ggsave("paper-v8/figures/Fig2_gradient_taxa_pathways.png", fig2, width = 13, height = 10, dpi = 300, bg = "white")

## ---- Figure 3: explainability -------------------------------------------------
bt <- a$bt; bt <- bt[bt$outcome %in% c("G1", "G2", "G3") & !bt$block %in% c("total", "technical"), ]
bt$block <- factor(bt$block, levels = c("stool_form", "lifestyle", "medication", "disease", "adiposity", "fixed"),
                   labels = c("Stool form (Bristol, FIT)", "Lifestyle (diet, smoking, alcohol, PA)", "Medication (Abx, PPI, laxative, probiotic)",
                              "Disease history", "Adiposity (BMI)", "Age, sex, education"))
f3a <- ggplot(bt, aes(100 * est, block, colour = outcome)) + geom_pointrange(aes(xmin = 100 * pmax(lo, 0), xmax = 100 * hi), position = position_dodge(.6), size = .3) +
  scale_colour_manual(values = colG, labels = gshort, name = NULL) + scale_y_discrete(limits = rev) +
  labs(title = "A  Unique R² by covariate block (95% bootstrap CI)", x = "% variance", y = NULL) + th
r2t <- a$bt[a$bt$block == "total" & a$bt$outcome %in% c("G1", "G2", "G3"), ]
f3a <- f3a + labs(caption = sprintf("Total R²: G1 %.1f%%, G2 %.1f%%, G3 %.1f%% (permutation null ≈ %.1f%%)", 100 * r2t$est[1], 100 * r2t$est[2], 100 * r2t$est[3], 100 * mean(r2t$null_total_mean)))
lab <- c(bristol = "Bristol type (+1)", fit = "Faecal haemoglobin detectable (FIT)", "abx<=1m" = "Antibiotics ≤1 month", "abx1-3m" = "Antibiotics 1–3 months", ppi = "PPI / acid suppressant",
         laxative = "Laxative (last week)", diet = "Diet quality (+1 SD)", smokingcurrent = "Current smoker", smokingformer = "Former smoker",
         alcoholformer = "Former drinker", alcoholnever = "Never drinker", bmi_catobese = "Obese", bmi_catoverweight = "Overweight",
         digestive = "Digestive disease", hypertension = "Hypertension", diabetes = "Diabetes", respir = "Respiratory disease",
         sexMale = "Male", age10 = "Age (+10 y)")
cf <- coefs[coefs$model == "C" & coefs$outcome %in% c("G1", "G2", "G3") & coefs$term %in% names(lab), ]
cf$term <- factor(lab[cf$term], levels = rev(lab)); cf$sig <- ifelse(cf$q < 0.05, "q < 0.05", "q ≥ 0.05")
f3b <- ggplot(cf, aes(est, term, colour = outcome)) + geom_vline(xintercept = 0, linewidth = .3) +
  geom_pointrange(aes(xmin = lo, xmax = hi, shape = sig), position = position_dodge(.65), size = .3) +
  scale_shape_manual(values = c("q < 0.05" = 16, "q ≥ 0.05" = 1), name = NULL) +
  scale_colour_manual(values = colG, labels = gshort, name = NULL) +
  labs(title = "B  Mutually adjusted associations (model C, HC3 95% CI)", x = "difference in gradient score (SD)", y = NULL) + th
fig3 <- f3a | f3b
ggsave("paper-v8/figures/Fig3_explainability.png", fig3, width = 14, height = 7, dpi = 300, bg = "white")

## ---- Figure 4: timing ---------------------------------------------------------
o <- tp$out
win <- function(an, lbl) { x <- o[o$analysis == an & o$outcome %in% c("G1", "G3"), ]; x$win <- sub("inf_win", "", x$term); x$model <- lbl; x }
iw <- rbind(win("infection_window_EHR", "crude"), win("infection_window_EHR_adj_contacts", "adjusted for healthcare contacts"))
iw <- rbind(iw, transform(iw[!duplicated(iw[, c("outcome", "model")]), ], win = "none_5y", est = 0, se = 0))
iw$win <- factor(iw$win, levels = c("0-3m", "3-6m", "6-12m", "1-2y", "2-5y", "none_5y"), labels = c("0–3 m", "3–6 m", "6–12 m", "1–2 y", "2–5 y", "none\n(ref)"))
f4a <- ggplot(iw, aes(win, est, colour = outcome, linetype = model, group = interaction(outcome, model))) + geom_hline(yintercept = 0, linewidth = .3) +
  geom_line(linewidth = .5, position = position_dodge(.4)) + geom_pointrange(aes(ymin = est - 1.96 * se, ymax = est + 1.96 * se), position = position_dodge(.4), size = .25) +
  scale_colour_manual(values = colG, labels = gshort, name = NULL) + scale_linetype_manual(values = c(2, 1), name = NULL) +
  labs(title = "A  Time since last infection episode\n(EHR; antibiotic proxy)", x = "time before stool sample", y = "difference (SD)") + th + theme(legend.box = "vertical")
bu <- o[o$analysis %in% c("infection_burden_5y_no_abx3m", "infection_burden_5y_no_abx3m_adj_contacts") & o$outcome == "G3", ]
bu$k <- sub("inf_5y_cat", "", bu$term); bu$model <- ifelse(grepl("adj", bu$analysis), "adjusted for contacts", "crude")
bu <- rbind(bu, transform(bu[!duplicated(bu$model), ], k = "0", est = 0, se = 0)); bu$k <- factor(bu$k, levels = c("0", "1", "2-3", "4+"))
f4b <- ggplot(bu, aes(k, est, linetype = model, group = model)) + geom_hline(yintercept = 0, linewidth = .3) +
  geom_line(colour = colG["G3"], position = position_dodge(.3)) + geom_pointrange(aes(ymin = est - 1.96 * se, ymax = est + 1.96 * se), colour = colG["G3"], position = position_dodge(.3), size = .25) +
  scale_linetype_manual(values = c(2, 1), name = NULL) + labs(title = "B  G3: infections in prior 5 y\n(no antibiotics in last 3 m)", x = "episodes", y = "difference (SD)") + th
sm <- o[o$analysis == "smoking_time_since_quit_adj_contacts" & o$outcome == "G3", ]
sm$k <- factor(sub("smk_t", "", sm$term), levels = c("current", "quit<10y", "quit10-20y", "quit20-30y", "quit30y+"))
f4c <- ggplot(sm, aes(k, est)) + geom_hline(yintercept = 0, linewidth = .3) + geom_pointrange(aes(ymin = est - 1.96 * se, ymax = est + 1.96 * se), colour = colG["G3"], size = .3) +
  labs(title = "C  G3: smoking, by years since quitting\n(ref = never smokers)", x = NULL, y = "difference (SD)") + th + theme(axis.text.x = element_text(angle = 30, hjust = 1))
cond_lab <- c(hypertension = "Hypertension", diabetes_t2 = "Type 2 diabetes", copd_asthma = "COPD/asthma", uti = "Urinary infection",
              depr_anx = "Depression/anxiety", cvd = "Cardiovascular disease", gerd_dyspepsia = "GERD/dyspepsia", obesity_dx = "Obesity (diagnosis)",
              colorectal_polyp = "Colorectal polyp", h_pylori = "H. pylori")
tl <- o[grepl("^timeline_adj_contacts_", o$analysis) & o$outcome == "G3", ]
tl$cond <- sub("timeline_adj_contacts_", "", tl$analysis); tl <- tl[tl$cond %in% names(cond_lab), ]
tl$when <- factor(sub("tl", "", tl$term), levels = c("before>=5y", "before<5y", "after"), labels = c("diagnosed ≥5 y before", "<5 y before", "only after sampling"))
nn <- tp$tl_n; tl$n <- mapply(function(cnd, w) nn[c(1, 2, 3)[as.integer(w)], cnd], tl$cond, tl$when)
# label each condition with n per timing group (>=5y / <5y / after), as some "after" groups are small
cl2 <- sapply(names(cond_lab), function(cn) sprintf("%s\n(n %d / %d / %d)", cond_lab[cn], nn[1, cn], nn[2, cn], nn[3, cn]))
tl$cond <- factor(cl2[tl$cond], levels = rev(cl2))
nc <- o[o$analysis %in% c("negative_control_injury", "negative_control_injury_adj_contacts") & o$outcome == "G3", ]
f4d <- ggplot(tl, aes(est, cond, colour = when)) + geom_vline(xintercept = 0, linewidth = .3) +
  geom_pointrange(aes(xmin = est - 1.96 * se, xmax = est + 1.96 * se), position = position_dodge(.6), size = .25) +
  scale_colour_manual(values = c("#1757ac", "#6aabf1", "#ec4647"), name = NULL) +
  labs(title = "D  G3 by timing of first diagnosis (EHR), adjusted for healthcare contacts",
       caption = sprintf("Negative control (injury in prior 10 y): crude %+.2f (p=%.3f); contact-adjusted %+.2f (p=%.2f)", nc$est[1], nc$p[1], nc$est[2], nc$p[2]),
       x = "difference in G3 vs never diagnosed (SD)", y = NULL) + th
fig4 <- (f4a | f4b | f4c) / f4d + plot_layout(heights = c(1, 1.3))
ggsave("paper-v8/figures/Fig4_timing.png", fig4, width = 13, height = 10, dpi = 300, bg = "white")

## ---- Tables ---------------------------------------------------------------------
fmt <- function(x, d = 2) formatC(x, format = "f", digits = d)
# Table 1: evidence on structure (values from 02_patterns, 02c, 02e, 02f, 02g, 02d)
T1 <- data.frame(
  question = c("Discrete community types?", "", "", "End-member types (archetypes)?", "", "Dimensions above noise", "Dominant subspace: separation",
               "Dominant subspace: replication", "Dominant subspace: invariance", "Rotation", "Robust gradients?", "", "", "Continuous gradients?"),
  test = c("Silhouette k = 3 (k = 2) vs Gaussian-null maximum", "Bootstrap ARI / prediction strength, k = 3, vs Gaussian null", "ARI of k-means k = 3 with other algorithms",
           "Pareto t-ratio (trimmed) vs permutation null", "Archetypal analysis, RSS k = 1-6", "Parallel analysis, IC2, EKC, MAP, bi-cross-validation",
           "Largest eigenvalue ratio (bootstrap agreement); Onatski ED", "Weakest-axis split-half congruence k = 2 / 3 / 4 (5th pct)",
           "Smallest canonical r with 8 representations, k = 2 / 3 / 4", "Varimax vs quartimax, oblimin, promax (r with G1-G3)",
           "Age/sex residuals; 1% filter (|r|)", "Genus CLR; 25% filter (|r|)", "Bray-Curtis PCoA (canonical r)", "Hartigan dip test (G1, G2, G3)"),
  result = c("0.062 (0.066) vs 0.051", "0.92 / 0.84 vs 0.67 / 0.55", "PAM 0.19, Ward 0.23, DMM 0.41, GMM 0.53, HDBSCAN 0.15",
             sprintf("%.3f vs %.3f, p = %.2f", p$t_obs[2], mean(p$t_null[, 2]), p$p_perm[2]), "flat", "8 to >50",
             sprintf("%.2f (%.0f%%); ED = 3", e2$gapA$ratio[2], 100 * e2$gapA$p_largest[2]), paste(fmt(e2$stabB$weakest_p05[1:3], 3), collapse = " / "),
             paste(sapply(2:4, function(k) paste(fmt(range(sub[-1, k]), 2), collapse = "-")), collapse = " / "), ">= 0.96; oblique inter-axis r <= 0.19",
             ">= 0.99", paste(fmt(range(ax$rob[c("genus_clr", "species_prev25pct"), ]), 2), collapse = "-"), paste(fmt(ax$rob["bray_curtis_pcoa_cancor", ], 2), collapse = ", "), "p = 0.98, 0.99, 0.99"),
  interpretation = c("weak but non-null structure", "partition reproducible beyond chance", "algorithm-dependent", "no triangle", "no archetypes",
                     "high-dimensional; no small rank", "three dominant dimensions", "three axes replicate better than two or four",
                     "3D subspace recovered; 2D plane is not", "interpretation does not depend on rotation", "robust", "robust", "largely robust", "unimodal"))
write.csv(T1, "paper-v8/tables/Table1_structure_evidence.csv", row.names = FALSE)
# Table 2: associations (A0 total, C mutually adjusted) for G1-G3
c3 <- coefs[coefs$outcome %in% c("G1", "G2", "G3") & coefs$model %in% c("A0", "C"), ]
c3$cell <- sprintf("%+.2f (%+.2f, %+.2f)%s", c3$est, c3$lo, c3$hi, ifelse(c3$q < 0.05, "*", ""))
c3$om <- paste(c3$outcome, c3$model); T3 <- as.data.frame.matrix(tapply(c3$cell, list(c3$term, c3$om), identity))
T3 <- cbind(term = rownames(T3), T3[, c("G1 A0", "G1 C", "G2 A0", "G2 C", "G3 A0", "G3 C")])
write.csv(T3, "paper-v8/tables/Table2_associations_G1-G3.csv", row.names = FALSE)
# Table 4: timing summary (G3, crude and contact-adjusted)
keep <- c("abx_selfreport", "abx_selfreport_adj_contacts", "infection_window_EHR", "infection_window_EHR_adj_contacts",
          "infection_burden_5y_no_abx3m", "infection_burden_5y_no_abx3m_adj_contacts", "smoking_time_since_quit", "smoking_time_since_quit_adj_contacts",
          "negative_control_injury", "negative_control_injury_adj_contacts", "negative_control_refraction_cataract", "EHR_contacts_5y_log")
T4 <- o[o$analysis %in% keep & o$outcome %in% c("G1", "G3"), ]
T4$cell <- sprintf("%+.2f (%.2f) p=%s", T4$est, T4$se, formatC(T4$p, format = "g", digits = 2))
write.csv(T4, "paper-v8/tables/Table4_timing_G1_G3.csv", row.names = FALSE)
# supplementary
write.csv(read.csv("reanalysis/out/02d_species_loadings_G1-3.csv"), "paper-v8/tables/TableS1_species_loadings_G1-G3.csv", row.names = FALSE)
write.csv(data.frame(genus = rownames(gl), gl), "paper-v8/tables/TableS2_genus_summed_loadings.csv", row.names = FALSE)
write.csv(pw[, c("pathway", "dim", "log2FoldChange", "lfcSE", "pvalue", "q", "mean_cpm")], "paper-v8/tables/TableS3_pathways_LinDA_G1-G3.csv", row.names = FALSE)
write.csv(nd, "paper-v8/tables/TableS4_nondefining_species_LinDA.csv", row.names = FALSE)
write.csv(a$bt[a$bt$outcome %in% c("G1", "G2", "G3"), ], "paper-v8/tables/TableS5_block_R2_bootstrap.csv", row.names = FALSE)
write.csv(coefs[coefs$outcome %in% c("G1", "G2", "G3"), ], "paper-v8/tables/TableS6_all_model_coefficients.csv", row.names = FALSE)
write.csv(o, "paper-v8/tables/TableS7_timing_all.csv", row.names = FALSE)
write.csv(data.frame(condition = colnames(tp$tl_n), t(tp$tl_n)), "paper-v8/tables/TableS8_timeline_counts.csv", row.names = FALSE)
cat("done\n")
