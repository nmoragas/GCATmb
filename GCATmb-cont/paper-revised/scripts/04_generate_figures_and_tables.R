# 04_generate_figures_and_tables.R
# Generates 4 publication-grade multi-panel figures for the revised 2D-spectrum manuscript.
# Uses base ggplot2 + grid/gridExtra (no external patchwork dependency required).

suppressMessages({
  library(ggplot2)
  library(grid)
  library(gridExtra)
  library(dplyr)
})

ROOT <- "/home/h501uvma/prj/GCATmb"
OUT_RES <- file.path(ROOT, "paper-revised/results")
OUT_TAB <- file.path(ROOT, "paper-revised/tables")
OUT_FIG <- file.path(ROOT, "paper-revised/figures")
dir.create(OUT_FIG, recursive = TRUE, showWarnings = FALSE)

s2   <- readRDS(file.path(OUT_RES, "core_2d_spectrum.rds"))
tf   <- readRDS(file.path(OUT_RES, "taxa_function_2d.rds"))
epi  <- readRDS(file.path(OUT_RES, "epi_attribution_gcomp.rds"))

df <- s2$df

# Consistent clean publication palette
COL_BLUE   <- "#257de0"
COL_ORANGE <- "#e8590c"
COL_TEAL   <- "#00a388"
COL_PURPLE <- "#7b52ab"
COL_AMBER  <- "#e69f00"
COL_GREY   <- "#8c8c8c"
COL_INK    <- "#1f1f1f"

base_thm <- theme_minimal(base_size = 10) +
  theme(
    plot.title = element_text(face = "bold", size = 11, color = COL_INK),
    plot.subtitle = element_text(size = 8.8, color = "#555555"),
    axis.title = element_text(size = 9.5, color = COL_INK),
    axis.text = element_text(size = 8.5, color = "#333333"),
    panel.grid.minor = element_blank(),
    panel.grid.major = element_line(color = "#eeeeee", linewidth = 0.4),
    legend.position = "bottom",
    legend.title = element_text(size = 8.5, face = "bold"),
    legend.text = element_text(size = 8.2)
  )

# =============================================================================
# FIGURE 1: 2D Spectrum vs Legacy K-means Clusters + Same-df AIC Benchmark
# =============================================================================
cent <- s2$cl_summary
# Biological anchor vectors (scaled for visual readability)
anc <- data.frame(
  label = c("Shannon\n(r=0.71)", "Richness\n(r=0.77)", "log(P/B)\n(r=0.73)", "GMHI\n(r=0.31)", "Bristol\n(r=-0.14)"),
  xend  = c(0.712, 0.772, 0.264, 0.309, -0.136) * 2.5,
  yend  = c(-0.013, 0.076, 0.734, 0.123, 0.044) * 2.5,
  lx    = c(2.25, 2.38, 0.92, 1.08, -0.82),
  ly    = c(-0.38, 0.42, 2.22, 0.56, 0.36)
)

p1a <- ggplot(df, aes(Dim1, Dim2, color = Cluster_v6)) +
  geom_hline(yintercept = 0, linetype = "dashed", color = "#cccccc", linewidth = 0.4) +
  geom_vline(xintercept = 0, linetype = "dashed", color = "#cccccc", linewidth = 0.4) +
  geom_point(alpha = 0.45, size = 1.3) +
  stat_ellipse(level = 0.80, linewidth = 0.7, linetype = "solid") +
  geom_segment(data = anc, aes(x = 0, y = 0, xend = xend, yend = yend),
               inherit.aes = FALSE, arrow = arrow(length = unit(0.18, "cm")),
               color = COL_INK, linewidth = 0.7) +
  geom_text(data = anc, aes(x = lx, y = ly, label = label),
            inherit.aes = FALSE, size = 2.65, fontface = "bold", color = COL_INK, lineheight = 0.9) +
  scale_color_manual(values = c(HD = COL_TEAL, ID = COL_AMBER, LD = COL_ORANGE),
                     labels = c("HD (n=440)", "ID (n=343)", "LD (n=509)"),
                     name = "Legacy K-means (k=3)\nwedges (Sil = 0.062)") +
  labs(
    title = "A  Continuous 2D varimax spectrum vs. legacy k=3 wedges",
    subtitle = sprintf("Dim 1 (%.1f%% CLR var.) & Dim 2 (%.1f%%); PC1-2 k=3 ARI = 0.91 vs. full CLR",
                       100 * s2$dim_var[1], 100 * s2$dim_var[2]),
    x = "Dimension 1: Ecological Richness / Diversity (SD)",
    y = "Dimension 2: Prevotella - Bacteroides (SD)"
  ) +
  coord_cartesian(xlim = c(-3.4, 3.2), ylim = c(-2.6, 3.3)) +
  base_thm

comp <- s2$comparison
comp_long <- rbind(
  data.frame(Outcome = comp$Outcome, Model = "Legacy 3 clusters (2 df)", dAIC = comp$dAIC_Clusters_2df),
  data.frame(Outcome = comp$Outcome, Model = "2D varimax spectrum (2 df)", dAIC = comp$dAIC_Spectrum2D_2df)
)
ord_out <- comp$Outcome[order(comp$dAIC_Spectrum2D_2df)]
comp_long$Outcome <- factor(comp_long$Outcome, levels = ord_out)
comp_seg <- comp
comp_seg$Outcome <- factor(comp_seg$Outcome, levels = ord_out)

p1b <- ggplot() +
  geom_vline(xintercept = 0, color = "#999999", linewidth = 0.4) +
  geom_segment(data = comp_seg,
               aes(y = Outcome, yend = Outcome, x = dAIC_Clusters_2df, xend = dAIC_Spectrum2D_2df),
               color = "#bbbbbb", linewidth = 1.0) +
  geom_point(data = comp_long, aes(x = dAIC, y = Outcome, color = Model), size = 3.0) +
  scale_color_manual(values = c("Legacy 3 clusters (2 df)" = COL_ORANGE,
                                "2D varimax spectrum (2 df)" = COL_BLUE), name = NULL) +
  labs(
    title = "B  Information retained at identical degrees of freedom (2 df)",
    subtitle = "AIC gain over Age + Sex baseline (higher = stronger epidemiological fit)",
    x = expression(Delta * "AIC over Age + Sex model"),
    y = NULL
  ) +
  base_thm +
  theme(panel.grid.major.y = element_blank())

png(file.path(OUT_FIG, "Fig1_2D_spectrum_vs_clusters.png"), width = 12.2, height = 5.4, units = "in", res = 300)
grid.arrange(p1a, p1b, ncol = 2, widths = c(1.12, 1.0))
dev.off()

# =============================================================================
# FIGURE 2: Taxonomic (Genus) & Functional (MetaCyc) Signatures of Dim 1 & Dim 2
# =============================================================================
gen <- tf$gen_res
top_gen <- function(dim_nm, n_each = 8) {
  sub <- gen[gen$dimension == dim_nm & gen$q < 0.05 & gen$mean_rel_pct >= 0.5, ]
  pos <- head(sub[order(-sub$log2FC_per_SD), ], n_each)
  neg <- head(sub[order(sub$log2FC_per_SD), ], n_each)
  out <- rbind(pos, neg)
  out$dir <- ifelse(out$log2FC_per_SD > 0, "Positive pole", "Negative pole")
  out$label <- paste0(out$genus, " (", sprintf("%.1f%%", out$mean_rel_pct), ")")
  out$label <- factor(out$label, levels = out$label[order(out$log2FC_per_SD)])
  out
}

g1_top <- top_gen("Dim1", 8)
g2_top <- top_gen("Dim2", 8)

p2a <- ggplot(g1_top, aes(x = log2FC_per_SD, y = label, fill = dir)) +
  geom_vline(xintercept = 0, color = "#666666", linewidth = 0.4) +
  geom_col(width = 0.72) +
  scale_fill_manual(values = c("Positive pole" = COL_TEAL, "Negative pole" = COL_ORANGE), guide = "none") +
  labs(title = "A  Genera along Dim 1 (Diversity)",
       subtitle = "LinDA log2FC per +1 SD (mean rel. >=0.5%, q<0.05)",
       x = "log2 fold-change per +1 SD of Dim 1", y = NULL) +
  base_thm + theme(panel.grid.major.y = element_blank())

p2b <- ggplot(g2_top, aes(x = log2FC_per_SD, y = label, fill = dir)) +
  geom_vline(xintercept = 0, color = "#666666", linewidth = 0.4) +
  geom_col(width = 0.72) +
  scale_fill_manual(values = c("Positive pole" = COL_BLUE, "Negative pole" = COL_PURPLE), guide = "none") +
  labs(title = "B  Genera along Dim 2 (Prevotella)",
       subtitle = "LinDA log2FC per +1 SD (mean rel. >=0.5%, q<0.05)",
       x = "log2 fold-change per +1 SD of Dim 2", y = NULL) +
  base_thm + theme(panel.grid.major.y = element_blank())

pw <- tf$pw_res
clean_pw_label <- function(s) {
  nm <- sub("^[^:]+:\\s*", "", s)
  # Decode HUMAnN3 HTML entities (&alpha;, &beta;, &gamma;) for clean plot labels
  nm <- gsub("&alpha;", "alpha", nm, fixed = TRUE)
  nm <- gsub("&beta;", "beta", nm, fixed = TRUE)
  nm <- gsub("&gamma;", "gamma", nm, fixed = TRUE)
  id <- sub(":.*$", "", s)
  nm <- ifelse(nchar(nm) > 38, paste0(substr(nm, 1, 35), "..."), nm)
  paste0(nm, " [", id, "]")
}
top_pw <- function(dim_nm, n_each = 7) {
  sub <- pw[pw$dimension == dim_nm & pw$q < 0.05 & pw$mean_cpm >= 2.0, ]
  pos <- head(sub[order(-sub$log2FC_per_SD), ], n_each)
  neg <- head(sub[order(sub$log2FC_per_SD), ], n_each)
  out <- rbind(pos, neg)
  out$dir <- ifelse(out$log2FC_per_SD > 0, "Positive pole", "Negative pole")
  out$label <- clean_pw_label(out$pathway)
  out$label <- factor(out$label, levels = out$label[order(out$log2FC_per_SD)])
  out
}

pw1_top <- top_pw("Dim1", 7)
pw2_top <- top_pw("Dim2", 7)

p2c <- ggplot(pw1_top, aes(x = log2FC_per_SD, y = label, fill = dir)) +
  geom_vline(xintercept = 0, color = "#666666", linewidth = 0.4) +
  geom_col(width = 0.72) +
  scale_fill_manual(values = c("Positive pole" = COL_TEAL, "Negative pole" = COL_ORANGE), guide = "none") +
  labs(title = "C  MetaCyc pathways along Dim 1 (batch-adj.)",
       subtitle = "Unstratified LinDA log2FC/SD (mean >=2 CPM, q<0.05)",
       x = "log2 fold-change per +1 SD of Dim 1", y = NULL) +
  base_thm + theme(panel.grid.major.y = element_blank(), axis.text.y = element_text(size = 7.4))

p2d <- ggplot(pw2_top, aes(x = log2FC_per_SD, y = label, fill = dir)) +
  geom_vline(xintercept = 0, color = "#666666", linewidth = 0.4) +
  geom_col(width = 0.72) +
  scale_fill_manual(values = c("Positive pole" = COL_BLUE, "Negative pole" = COL_PURPLE), guide = "none") +
  labs(title = "D  MetaCyc pathways along Dim 2 (batch-adj.)",
       subtitle = "Unstratified LinDA log2FC/SD (mean >=2 CPM, q<0.05)",
       x = "log2 fold-change per +1 SD of Dim 2", y = NULL) +
  base_thm + theme(panel.grid.major.y = element_blank(), axis.text.y = element_text(size = 7.4))

png(file.path(OUT_FIG, "Fig2_dimension_taxa_and_pathways.png"), width = 13.5, height = 9.2, units = "in", res = 300)
grid.arrange(p2a, p2b, p2c, p2d, ncol = 2)
dev.off()

# =============================================================================
# FIGURE 3: Epidemiological Attribution (Forest Plot + Shapley Variance Blocks)
# =============================================================================
cf <- subset(epi$all_coef, model == "GI_Adjusted" & outcome %in% c("Dim1", "Dim2"))
nice_term <- c(
  Diet_SD = "Diet quality (+1 SD)",
  Smokingsmoker = "Current smoking (vs. never)",
  "Smokingex-smoker" = "Former smoking (vs. never)",
  BMIObese = "Obesity (vs. normal BMI)",
  BMIOverweight = "Overweight (vs. normal BMI)",
  PhysAct_SD = "Physical activity (+1 SD)",
  Abx_recencyLast_1m = "Antibiotics: last 1 month",
  Abx_recencyLast_2_3m = "Antibiotics: 2-3 months ago",
  PPI_3mYes = "PPI use (last 3 months)",
  Bristol_z = "Bristol Stool Scale (+1 SD looser)",
  DigestiveYes = "Digestive disease",
  HypertensionYes = "Hypertension",
  CVDYes = "Cardiovascular disease",
  DiabetesYes = "Diabetes",
  CancerYes = "Cancer history",
  RespiratoryYes = "Respiratory disease",
  Age10 = "Age (+10 years)",
  SexMale = "Male sex (vs. female)",
  "EducationUniversity studies" = "University education (vs. primary)",
  "EducationSecondary / Professional studies" = "Secondary education (vs. primary)"
)
cf <- cf[cf$term %in% names(nice_term), ]
cf$label <- factor(nice_term[cf$term], levels = rev(unname(nice_term)))
cf$outcome_lbl <- ifelse(cf$outcome == "Dim1", "Dim 1: Ecological Richness / Diversity",
                         "Dim 2: Prevotella - Bacteroides")
cf$sig <- ifelse(cf$q < 0.05, "FDR < 0.05", ifelse(cf$p < 0.05, "Nominal p < 0.05", "n.s."))

p3a <- ggplot(cf, aes(x = beta, y = label, color = sig)) +
  geom_vline(xintercept = 0, linetype = "dashed", color = "#777777", linewidth = 0.5) +
  geom_errorbarh(aes(xmin = ci_lo, xmax = ci_hi), height = 0.2, linewidth = 0.55) +
  geom_point(size = 2.2) +
  facet_wrap(~outcome_lbl, ncol = 2) +
  scale_color_manual(values = c("FDR < 0.05" = COL_BLUE, "Nominal p < 0.05" = COL_AMBER, "n.s." = "#b5b5b5"),
                     name = NULL) +
  labs(
    title = "A  Mutually adjusted epidemiological attributions (GI-adjusted HC3 models, n = 1,256)",
    subtitle = "Adjusted for demographics, lifestyle, clinical history, Bristol Stool Scale, PPIs, and antibiotic recency",
    x = "Difference in dimension score (SD units, 95% HC3 CI)",
    y = NULL
  ) +
  base_thm + theme(panel.grid.major.y = element_blank(), strip.text = element_text(face = "bold", size = 9.5))

shp <- subset(epi$shp_all, model == "GI_Adjusted")
shp$outcome_lbl <- factor(shp$outcome,
                          levels = c("Dim1", "Dim2", "Shannon_z", "GMHI_z"),
                          labels = c("Dim 1\n(Diversity)", "Dim 2\n(Prevotella)", "Shannon\nDiversity", "GMHI\n(Health Index)"))
shp$domain_lbl <- factor(shp$domain,
                         levels = c("Modifiable_Lifestyle", "Medication_Abx_PPI", "Stool_Transit_Bristol",
                                    "Clinical_Disease", "Fixed_Sociodemog"),
                         labels = c("Modifiable lifestyle\n(diet, smoking, BMI, PA, alcohol)",
                                    "Medication\n(Abx recency + PPI)",
                                    "Stool transit\n(Bristol Stool Scale)",
                                    "Clinical disease history",
                                    "Fixed sociodemographics\n(age, sex, education)"))

p3b <- ggplot(shp, aes(x = outcome_lbl, y = 100 * shapley_R2, fill = domain_lbl)) +
  geom_col(width = 0.62, color = "white", linewidth = 0.3) +
  scale_fill_manual(values = c(COL_TEAL, COL_ORANGE, COL_AMBER, COL_PURPLE, COL_BLUE), name = NULL) +
  labs(
    title = "B  Exact Shapley variance attribution (R2 %)",
    subtitle = "Total explained variance partitioned across 5 conceptual blocks",
    x = NULL, y = "Explained variance (R2, %)"
  ) +
  base_thm +
  theme(legend.position = "right", legend.text = element_text(size = 8.0))

png(file.path(OUT_FIG, "Fig3_epidemiology_attribution.png"), width = 12.6, height = 8.8, units = "in", res = 300)
grid.arrange(p3a, p3b, ncol = 1, heights = c(1.45, 0.85))
dev.off()

# =============================================================================
# FIGURE 4: Modifiable Lifestyle Shifts (Cross-Sectional G-Computation + E-values)
# =============================================================================
gc_df <- subset(epi$gcomp_all, outcome %in% c("Dim1", "GMHI_z") &
                  scenario_id %in% c("diet_plus1sd", "diet_to_q67", "quit_smoking",
                                     "obesity_to_overweight", "obesity_to_normal",
                                     "avoid_recent_abx", "combined_realistic", "combined_optimal"))
scen_short <- c(
  diet_plus1sd = "Diet quality +1 SD (all, n=1,256)",
  diet_to_q67 = "Raise low diet to >=Q67 (n=837)",
  quit_smoking = "Smoking cessation: current -> former (n=156)",
  obesity_to_overweight = "Weight loss: obese -> overweight (n=255)",
  obesity_to_normal = "Weight normalization: obese -> normal (n=255)",
  avoid_recent_abx = "Avoid recent 3m antibiotics (n=170)",
  combined_realistic = "Combined realistic (diet>=Q67 + quit + obese->OW)",
  combined_optimal = "Combined optimal (diet>=Q67 + never-smk + normal BMI)"
)
gc_df$scen_lbl <- factor(scen_short[gc_df$scenario_id], levels = rev(unname(scen_short)))
gc_df$outcome_lbl <- ifelse(gc_df$outcome == "Dim1", "Dim 1: Ecological Richness / Diversity (SD)",
                            "GMHI: Gut Microbiome Health Index (SD)")

gc_long <- rbind(
  data.frame(scen_lbl = gc_df$scen_lbl, outcome_lbl = gc_df$outcome_lbl,
             Scope = "Targeted (among eligible adults)", est = gc_df$shift_targeted,
             lo = gc_df$targ_ci_lo, hi = gc_df$targ_ci_hi),
  data.frame(scen_lbl = gc_df$scen_lbl, outcome_lbl = gc_df$outcome_lbl,
             Scope = "Population average (all n=1,256)", est = gc_df$shift_population,
             lo = gc_df$pop_ci_lo, hi = gc_df$pop_ci_hi)
)

p4 <- ggplot(gc_long, aes(x = est, y = scen_lbl, color = Scope)) +
  geom_vline(xintercept = 0, linetype = "dashed", color = "#777777", linewidth = 0.5) +
  geom_errorbarh(aes(xmin = lo, xmax = hi), position = position_dodge(width = 0.45),
                 height = 0.18, linewidth = 0.65) +
  geom_point(position = position_dodge(width = 0.45), size = 2.6) +
  facet_wrap(~outcome_lbl, ncol = 2) +
  scale_color_manual(values = c("Targeted (among eligible adults)" = COL_BLUE,
                                "Population average (all n=1,256)" = COL_TEAL), name = NULL) +
  labs(
    title = "Model-implied microbiome shifts under modifiable lifestyle scenarios (cross-sectional G-computation)",
    subtitle = "GI-adjusted models (age, sex, education, diseases, Bristol, PPIs, Abx); 1,000 bootstrap 95% CIs; associative projections, not causal proof",
    x = "Expected shift in outcome (SD units, 95% bootstrap CI)",
    y = NULL
  ) +
  base_thm +
  theme(panel.grid.major.y = element_blank(), strip.text = element_text(face = "bold", size = 9.5))

png(file.path(OUT_FIG, "Fig4_modifiable_lifestyle_shifts.png"), width = 12.2, height = 5.4, units = "in", res = 300)
print(p4)
dev.off()

cat("[04] Generated all 4 figures in", OUT_FIG, "\n")
