# Phase L: what the summary score H = (G1 - G3)/sqrt(2) means in the microbiome and its functions.
# (0) Is H the direction that carries the health differences? G1-G3 are orthonormal, so the G1-G3 plane can be rotated to
#     H and D = (G1 + G3)/sqrt(2). Each host variable is regressed on H + D + G2 (age, sex): if its signal lies along H, D and G2 add little.
# (1) Composition along H: genus/family stacked areas, genus CLR associations (descriptive only: the gradients were built from the same
#     species), ecological groups (butyrate producers, oral taxa, Enterobacteriaceae, methanogens, disturbance-associated Clostridia...).
# (2) Function along H: MetaCyc pathways (HUMAnN 3.9, not used to build the gradients) adjusted for D, G2, age, sex, batch, depth;
#     category enrichment; KO richness/diversity; the marker genes of 13_function_markers.R.
# Outputs: reanalysis/out/18_*.csv; figures paper-v8/figures/explore/V10*.png
suppressMessages({library(data.table); library(ggplot2); library(patchwork); library(mgcv); library(zCompositions)})
source("reanalysis/00_covars.R")
set.seed(2034)
od <- "paper-v8/figures/explore"
core <- readRDS("audit/out/02_core.rds"); d <- readRDS("reanalysis/out/01_dat.rds"); ax <- readRDS("reanalysis/out/02d_axes.rds")
h <- readRDS("reanalysis/out/03_history.rds"); di <- readRDS("reanalysis/out/09_diet.rds"); gmap <- read.csv("reanalysis/out/00_genus_map.csv")
ids <- rownames(core$clr); S <- ax$S; cv <- mkcov(d); n <- nrow(S)
H <- (S[, "G1"] - S[, "G3"]) / sqrt(2); D <- (S[, "G1"] + S[, "G3"]) / sqrt(2)   # orthonormal rotation of the G1-G3 plane (sd 1, r = 0)
th <- theme_minimal(base_size = 10) + theme(panel.grid.minor = element_blank(), plot.title = element_text(face = "bold", size = 10),
        panel.grid.major = element_line(colour = "#e6e6e6", linewidth = .3), text = element_text(colour = "#191919"), legend.position = "bottom")
DIV <- c("#1757ac", "#6aabf1", "#e9e9e9", "#f08a8b", "#c42a2b")
adj <- data.frame(H, D, G2 = S[, "G2"], age10 = cv$age10, sex = cv$sex, batch = d$batch, log_raw = d$log_raw)
hq <- cut(H, quantile(H, 0:20 / 20), include.lowest = TRUE, labels = FALSE)   # H ventiles for binned summaries
hmid <- tapply(H, hq, median)

## ---- 0. health signal: H vs the orthogonal direction D and G2 ---------------------------------------------------------------
inf1 <- as.integer(!is.na(h$inf_last_yrs) & h$inf_last_yrs <= 1)
hv <- list(`Obese (BMI ≥30)` = as.integer(cv$bmi_cat == "obese"), BMI = cv$bmi, Hypertension = cv$hypertension, Diabetes = cv$diabetes,
  Hypercholesterolaemia = cv$hyperchol, `Cardiovascular disease` = cv$cvd, Cancer = cv$cancer, `Digestive disease` = cv$digestive,
  `Autoimmune disease` = cv$autoimm, `Respiratory disease` = cv$respir, `Infection ≤1 y (EHR)` = inf1,
  `Antibiotics ≤3 months` = as.integer(cv$abx != "none"), `PPI / acid suppressant` = cv$ppi, `Current smoker` = as.integer(cv$smoking == "current"),
  `Diet score` = cv$diet, `Prudent diet (FFQ)` = di$DI$prudent, `Physical activity` = cv$pa_mets, `Bristol type` = cv$bristol,
  `Faecal haemoglobin (FIT)` = cv$fit)
cls <- c(rep("Health", 11), rep("Medication / lifestyle", 6), rep("Stool", 2))
hs <- do.call(rbind, lapply(seq_along(hv), function(i) { y <- hv[[i]]; bin <- all(y %in% c(0, 1, NA))
  dd <- data.frame(y = if (bin) y else as.numeric(scale(y)), adj[, c("H", "D", "G2", "age10", "sex")])
  m <- if (bin) glm(y ~ ., binomial, dd) else lm(y ~ ., dd); m0 <- update(m, . ~ . - D - G2); cf <- summary(m)$coefficients
  pDG2 <- if (bin) anova(m0, m, test = "LRT")[2, "Pr(>Chi)"] else anova(m0, m)[2, "Pr(>F)"]
  b <- cf[c("H", "D", "G2"), 1]
  data.frame(variable = names(hv)[i], class = cls[i], scale = if (bin) "log OR per SD" else "SD per SD", n = nobs(m),
    b_H = b[1], se_H = cf["H", 2], p_H = cf["H", 4], b_D = b[2], se_D = cf["D", 2], p_D = cf["D", 4], b_G2 = b[3], se_G2 = cf["G2", 2], p_G2 = cf["G2", 4],
    p_D_G2_added = pDG2, share_H = b[1]^2 / sum(b^2),
    angle_deg = atan2((b[2] - b[1]) / sqrt(2), (b[1] + b[2]) / sqrt(2)) * 180 / pi) }))   # back-rotated to (b_G1, b_G3): direction in the G1 x G3 plane (H = -45°)
hs$q_H <- p.adjust(hs$p_H, "BH"); hs$q_D <- p.adjust(hs$p_D, "BH"); hs$q_G2 <- p.adjust(hs$p_G2, "BH")
fwrite(hs, "reanalysis/out/18_health_H_vs_D.csv")
cat("health signal on H vs D and G2 (age, sex adjusted):\n"); print(hs[, c("variable", "b_H", "q_H", "b_D", "q_D", "b_G2", "q_G2", "share_H", "angle_deg")], digits = 2, row.names = FALSE)
sig <- hs$q_H < .05 | hs$q_D < .05 | hs$q_G2 < .05
cat("variables with any signal:", sum(sig), "; median share of signal on H:", round(median(hs$share_H[sig]), 2),
    "; signal mainly on H (share > 0.5):", sum(hs$share_H[sig] > .5), "\n")
hl <- rbind(data.frame(hs[, c("variable", "class", "scale")], dir = "H (G1 − G3)", b = hs$b_H, se = hs$se_H, q = hs$q_H),
            data.frame(hs[, c("variable", "class", "scale")], dir = "D (G1 + G3)", b = hs$b_D, se = hs$se_D, q = hs$q_D),
            data.frame(hs[, c("variable", "class", "scale")], dir = "G2", b = hs$b_G2, se = hs$se_G2, q = hs$q_G2))
hl$variable <- factor(hl$variable, levels = rev(hs$variable[order(hs$class, -abs(hs$b_H))])); hl$dir <- factor(hl$dir, levels = c("H (G1 − G3)", "D (G1 + G3)", "G2"))
p0a <- ggplot(hl, aes(b, variable, colour = dir, alpha = q < .05)) + geom_vline(xintercept = 0, colour = "#999999", linewidth = .3) +
  geom_pointrange(aes(xmin = b - 1.96 * se, xmax = b + 1.96 * se), position = position_dodge(width = .6), size = .25) +
  facet_grid(class ~ ., scales = "free_y", space = "free_y") + scale_alpha_manual(values = c(`FALSE` = .35, `TRUE` = 1), labels = c("q ≥ 0.05", "q < 0.05"), name = NULL) +
  scale_colour_manual(values = c("#c42a2b", "#257de0", "#8f8f8f"), name = NULL) +
  labs(title = "A  Host characteristics on H, D = (G1 + G3)/√2 and G2\n(one model per row; age and sex adjusted)",
       x = "per SD of each direction: log OR (binary) or SD (numeric)", y = NULL) + th
# directions in the G1 x G3 plane: unit arrows, length = strength of the joint G1/G3 association
av <- hs[sig, ]; av$len <- sqrt(av$b_H^2 + av$b_D^2); av$x <- cos(av$angle_deg * pi / 180) * av$len; av$y <- sin(av$angle_deg * pi / 180) * av$len
lim <- max(abs(c(av$x, av$y))) * 1.35
p0b <- ggplot(av) + geom_abline(slope = -1, intercept = 0, linetype = 2, colour = "#c42a2b") + geom_abline(slope = 1, intercept = 0, linetype = 3, colour = "#257de0") +
  annotate("text", x = lim * .8, y = -lim * .9, label = "H +", colour = "#c42a2b", size = 3) + annotate("text", x = lim * .8, y = lim * .9, label = "D +", colour = "#257de0", size = 3) +
  geom_segment(aes(0, 0, xend = x, yend = y, colour = class), arrow = arrow(length = unit(.15, "cm")), linewidth = .5) +
  ggrepel::geom_text_repel(aes(x, y, label = variable, colour = class), size = 2.6, max.overlaps = 30, segment.size = .2, show.legend = FALSE) +
  scale_colour_manual(values = c(Health = "#191919", `Medication / lifestyle` = "#f47230", Stool = "#00b894"), name = NULL) +
  coord_equal(xlim = c(-lim, lim), ylim = c(-lim, lim)) + labs(title = "B  Direction of each association in the G1 × G3 plane\n(variables with q < 0.05 on any direction)", x = "effect on G1 axis", y = "effect on G3 axis") + th
ggsave(file.path(od, "V10a_health_on_H.png"), p0a + p0b + plot_layout(widths = c(1.25, 1)), width = 15, height = 7.5, dpi = 200, bg = "white")

## ---- 1. composition along H ----------------------------------------------------------------------------------------------
rel <- core$otu / rowSums(core$otu); gm <- gmap[match(colnames(rel), gmap$species), ]
gm$Family[gm$Family == "Not_defined"] <- "unclassified family"   # readable legend
Gr <- t(rowsum(t(rel), gm$Genus)); Fr <- t(rowsum(t(rel), gm$Family)); Pr <- t(rowsum(t(rel), gm$Phylum))
o <- order(H); roll <- function(v, w = 75) as.numeric(stats::filter(v, rep(1 / w, w), sides = 2))
area <- function(M, top, lab) { M <- cbind(M[o, top], Other = 1 - rowSums(M[o, top]))
  a <- do.call(rbind, lapply(colnames(M), function(k) data.frame(pos = seq_len(n) / n * 100, taxon = k, ab = roll(M[, k]))))
  a$taxon <- factor(a$taxon, levels = c("Other", top)); a$level <- lab; a[!is.na(a$ab), ] }
dif <- function(M) colMeans(M[H >= quantile(H, .9), ]) - colMeans(M[H <= quantile(H, .1), ])
topG <- names(sort(abs(dif(Gr))[colMeans(Gr) >= .005], decreasing = TRUE))[1:10]
topG <- topG[order(dif(Gr)[topG])]   # stacked from most "low-H" to most "high-H"
topF <- names(sort(colMeans(Fr), decreasing = TRUE))[1:10]; topF <- topF[order(dif(Fr)[topF])]
pal10 <- c("#1757ac", "#257de0", "#84b9f3", "#6a4ce2", "#ee7fac", "#f2a600", "#f47230", "#00b894", "#008a17", "#ec4647")
pa <- function(a, top, ttl) ggplot(a, aes(pos, 100 * ab, fill = taxon)) + geom_area(colour = "white", linewidth = .12) +
  scale_fill_manual(values = c(Other = "#e6e6e6", setNames(pal10, top)), breaks = rev(c(top, "Other")), name = NULL) +
  labs(title = ttl, x = "participant percentile of H (low = Bacteroides-dominated, fast transit → high = diverse, slow transit)", y = "relative abundance (%)") + th +
  theme(legend.position = "right") + guides(fill = guide_legend(ncol = 1, override.aes = list(colour = NA)))
p1a <- pa(area(Gr, topG, "genus"), topG, "A  Genera: the 10 changing most between the lowest and highest H deciles (running mean of 75 participants)")
p1b <- pa(area(Fr, topF, "family"), topF, "B  Families: the 10 most abundant")
ggsave(file.path(od, "V10b_composition_along_H.png"), p1a / p1b, width = 13, height = 9.5, dpi = 200, bg = "white")
tq <- data.frame(taxon = c(colnames(Gr), colnames(Fr), colnames(Pr)), level = rep(c("genus", "family", "phylum"), c(ncol(Gr), ncol(Fr), ncol(Pr))),
  mean_pct = 100 * c(colMeans(Gr), colMeans(Fr), colMeans(Pr)),
  rbind(t(apply(Gr, 2, function(v) 100 * tapply(v, cut(H, quantile(H, 0:5 / 5), include.lowest = TRUE, labels = paste0("Q", 1:5)), mean))),
        t(apply(Fr, 2, function(v) 100 * tapply(v, cut(H, quantile(H, 0:5 / 5), include.lowest = TRUE, labels = paste0("Q", 1:5)), mean))),
        t(apply(Pr, 2, function(v) 100 * tapply(v, cut(H, quantile(H, 0:5 / 5), include.lowest = TRUE, labels = paste0("Q", 1:5)), mean)))),
  rho_H = c(cor(Gr, H, method = "spearman"), cor(Fr, H, method = "spearman"), cor(Pr, H, method = "spearman")))
fwrite(tq[tq$mean_pct >= .01, ], "reanalysis/out/18_taxa_by_H_quintile.csv")
cat("phyla by H quintile (%):\n"); print(tq[tq$level == "phylum" & tq$mean_pct >= .5, ], digits = 3, row.names = FALSE)

# genus CLR on H, adjusted for D, G2, age, sex, batch, depth (descriptive: same species built the gradients)
keepg <- colMeans(Gr > 0) >= .2 & colMeans(Gr) >= 1e-5
Z <- cmultRepl(Gr[, keepg], method = "CZM", output = "p-counts", z.warning = 1, suppress.print = TRUE); Gc <- as.matrix(log(Z) - rowMeans(log(Z)))
fitH <- function(Y) { X <- model.matrix(~ H + D + G2 + age10 + sex + batch + log_raw, adj); B <- solve(crossprod(X), crossprod(X, Y))
  R <- Y - X %*% B; s2 <- colSums(R^2) / (nrow(X) - ncol(X)); se <- sqrt(s2 * solve(crossprod(X))["H", "H"])
  data.frame(feature = colnames(Y), beta_sd = B["H", ] / apply(Y, 2, sd), t = B["H", ] / se, p = 2 * pt(-abs(B["H", ] / se), nrow(X) - ncol(X)),
             beta_D_sd = B["D", ] / apply(Y, 2, sd), r_H = drop(cor(Y, H))) }
ga <- fitH(Gc); ga$q <- p.adjust(ga$p, "BH"); ga$family <- gmap$Family[match(ga$feature, gmap$Genus)]; ga$phylum <- gmap$Phylum[match(ga$feature, gmap$Genus)]
ga$prev <- colMeans(Gr[, keepg] > 0); ga$mean_pct <- 100 * colMeans(Gr[, keepg])
fwrite(ga[order(ga$p), ], "reanalysis/out/18_genus_H.csv")
cat("genera tested:", nrow(ga), "; q<0.05 up/down:", sum(ga$q < .05 & ga$beta_sd > 0), "/", sum(ga$q < .05 & ga$beta_sd < 0), "\n")
gt <- ga[ga$mean_pct >= .02, ]; gt <- rbind(head(gt[order(gt$beta_sd), ], 20), head(gt[order(-gt$beta_sd), ], 20))
fam_top <- names(sort(table(gt$family), decreasing = TRUE)); fam_top <- fam_top[seq_len(min(9, length(fam_top)))]
gt$fam <- ifelse(gt$family %in% fam_top, gt$family, "other"); gt$feature <- factor(gt$feature, levels = gt$feature[order(gt$beta_sd)])
p1c <- ggplot(gt, aes(beta_sd, feature, fill = fam)) + geom_col(width = .75) + geom_vline(xintercept = 0, colour = "#999999", linewidth = .3) +
  scale_fill_manual(values = c(setNames(c(pal10[-10])[seq_along(fam_top)], fam_top), other = "#bdbdbd"), name = "family") +
  labs(title = "C  Genera most negatively and positively associated with H (≥0.02% mean abundance; CLR, adjusted for D, G2, age, sex, batch, depth)",
       x = "SD of genus CLR per SD of H", y = NULL) + th + theme(axis.text.y = element_text(face = "italic"), legend.position = "right")

# ecological groups (genus sums), binned by H ventile: median and IQR of relative abundance
grp <- list(`Butyrate producers (Faecalibacterium, Roseburia, Agathobacter, Coprococcus, Anaerostipes, Butyricicoccus, Lachnospira, Gemmiger)` =
              c("Faecalibacterium", "Roseburia", "Agathobacter", "Coprococcus", "Anaerostipes", "Butyricicoccus", "Lachnospira", "Gemmiger"),
  `Bacteroides + Phocaeicola` = c("Bacteroides", "Phocaeicola"), Prevotellaceae = "fam:Prevotellaceae",
  `Oscillospiraceae + Ruminococcaceae` = c("fam:Oscillospiraceae", "fam:Ruminococcaceae"), Christensenellaceae = "fam:Christensenellaceae",
  `Methanogens (Methanobacteriaceae)` = "fam:Methanobacteriaceae", Akkermansia = "Akkermansia", Bifidobacterium = "Bifidobacterium",
  `Oral-type taxa (Streptococcus, Veillonella, Haemophilus, Rothia, Actinomyces, Fusobacterium, Granulicatella, Gemella)` =
              c("Streptococcus", "Veillonella", "Haemophilus", "Rothia", "Actinomyces", "Fusobacterium", "Granulicatella", "Gemella"),
  Enterobacteriaceae = "fam:Enterobacteriaceae",
  `Disturbance-associated Clostridia (Enterocloster, Hungatella, Mediterraneibacter, Flavonifractor, Lachnoclostridium, Eggerthella)` =
              c("Enterocloster", "Hungatella", "Mediterraneibacter", "Flavonifractor", "Lachnoclostridium", "Eggerthella"),
  Desulfovibrionaceae = "fam:Desulfovibrionaceae")
gsum <- sapply(grp, function(k) { f <- sub("^fam:", "", k[grepl("^fam:", k)]); g <- k[!grepl("^fam:", k)]
  rowSums(cbind(Gr[, intersect(g, colnames(Gr)), drop = FALSE], Fr[, intersect(f, colnames(Fr)), drop = FALSE])) })
names(grp) <- sub(" \\(.*", "", names(grp)); colnames(gsum) <- names(grp)
gb <- do.call(rbind, lapply(colnames(gsum), function(k) { v <- 100 * gsum[, k]
  data.frame(group = k, H = hmid, med = tapply(v, hq, median), lo = tapply(v, hq, quantile, .25), hi = tapply(v, hq, quantile, .75),
             mean = tapply(v, hq, mean), prev = 100 * tapply(v > 0, hq, mean)) }))
gb$group <- factor(gb$group, levels = colnames(gsum))
gstat <- data.frame(group = colnames(gsum), rho_H = drop(cor(gsum, H, method = "spearman")), rho_D = drop(cor(gsum, D, method = "spearman")),
  pct_Q1 = 100 * colMeans(gsum[H <= quantile(H, .2), ]), pct_Q5 = 100 * colMeans(gsum[H >= quantile(H, .8), ]),
  prev_Q1 = 100 * colMeans(gsum[H <= quantile(H, .2), ] > 0), prev_Q5 = 100 * colMeans(gsum[H >= quantile(H, .8), ] > 0))
fwrite(gstat, "reanalysis/out/18_groups_H.csv"); cat("ecological groups along H:\n"); print(gstat, digits = 2, row.names = FALSE)
p1d <- ggplot(gb, aes(H, pmax(med, 1e-3))) + geom_linerange(aes(ymin = pmax(lo, 1e-3), ymax = pmax(hi, 1e-3)), colour = "#84b9f3", linewidth = .8) +
  geom_point(colour = "#1757ac", size = 1.3) + geom_line(aes(y = pmax(mean, 1e-3)), colour = "#c42a2b", linewidth = .4) +
  facet_wrap(~ group, scales = "free_y", ncol = 4, labeller = label_wrap_gen(30)) + scale_y_log10() +
  labs(title = "D  Ecological groups by H ventile: median and IQR (blue), mean (red); relative abundance %, log scale (floor 0.001%)",
       x = "H (SD), ventile median", y = "relative abundance (%)") + th
# diversity along H
dv <- data.frame(H, Richness = ax$mk$richness, Shannon = ax$mk$shannon)
p1e <- ggplot(rbind(data.frame(H, v = dv$Richness, m = "Richness (species)"), data.frame(H, v = dv$Shannon, m = "Shannon diversity")), aes(H, v)) +
  geom_point(size = .3, alpha = .25, colour = "#8f8f8f") + geom_smooth(method = "gam", formula = y ~ s(x, k = 6), colour = "#1757ac", fill = "#84b9f3") +
  facet_wrap(~ m, scales = "free_y") + labs(title = "E  Diversity along H", x = "H (SD)", y = NULL) + th
ggsave(file.path(od, "V10c_genera_groups_along_H.png"), p1c / p1d / p1e + plot_layout(heights = c(1.5, 1.3, .55)), width = 13, height = 19, dpi = 200, bg = "white")

## ---- 2. function along H -------------------------------------------------------------------------------------------------
P <- "/mnt/nas-0/hydra/ubs/shared/projects/microbiome/GCATmb/7_humann3_functionality"
pw <- fread(file.path(P, "GCATmb_1300_pathabundance-cpm.tsv"), sep = "\t", header = TRUE, check.names = FALSE); setnames(pw, 1, "id")
pw <- pw[!grepl("\\|", id) & !id %in% c("UNMAPPED", "UNINTEGRATED")]
setnames(pw, 2:ncol(pw), sub("[BC]$", "", sub("_.*", "", colnames(pw)[-1]))); stopifnot(all(ids %in% colnames(pw)))
PM <- t(as.matrix(pw[, ..ids])); colnames(PM) <- pw$id
PM <- PM[, colMeans(PM > 0) >= .1]
LP <- apply(PM, 2, function(v) log10(v + min(v[v > 0]) / 2))
pa_ <- fitH(LP); pa_$q <- p.adjust(pa_$p, "BH"); pa_$prev <- colMeans(PM > 0)
# sensitivity: at high H a larger share of reads is not mapped by HUMAnN (uncultured Oscillospirales), which lowers the CPM of
# well-annotated pathways; refit with the unmapped share as covariate
pw0 <- fread(file.path(P, "GCATmb_1300_pathabundance-cpm.tsv"), sep = "\t", header = TRUE, check.names = FALSE, nrows = 3); setnames(pw0, 1, "id")
setnames(pw0, 2:ncol(pw0), sub("[BC]$", "", sub("_.*", "", colnames(pw0)[-1]))); adj$unmapped <- unlist(pw0[id == "UNMAPPED", ..ids]) / 1e4
X2 <- model.matrix(~ H + D + G2 + age10 + sex + batch + log_raw + unmapped, adj); B2 <- solve(crossprod(X2), crossprod(X2, LP))
pa_$beta_sd_adj_unmapped <- B2["H", ] / apply(LP, 2, sd)
cat("pathway H effects with vs without unmapped-share adjustment: r =", round(cor(pa_$beta_sd, pa_$beta_sd_adj_unmapped), 2),
    "; same sign among q<0.05:", round(mean(sign(pa_$beta_sd) == sign(pa_$beta_sd_adj_unmapped) & pa_$q < .05) / mean(pa_$q < .05), 2), "\n")
mc <- fread(file.path(P, "4_analisis_diferencial_MetaCyc/mapping_metacyc.tsv"), header = FALSE, col.names = c("pid", "class", "subclass", "name"))
pa_$pid <- sub(":.*", "", pa_$feature); pa_$name <- sub("^[^:]*: ", "", pa_$feature)
pa_$class <- mc$class[match(pa_$pid, mc$pid)]; pa_$subclass <- mc$subclass[match(pa_$pid, mc$pid)]
pa_$subclass[is.na(pa_$subclass)] <- "unclassified"
fwrite(pa_[order(pa_$p), ], "reanalysis/out/18_pathways_H.csv")
cat("pathways tested:", nrow(pa_), "; q<0.05 up/down:", sum(pa_$q < .05 & pa_$beta_sd > 0), "/", sum(pa_$q < .05 & pa_$beta_sd < 0),
    "; |beta|>=0.2:", sum(pa_$q < .05 & abs(pa_$beta_sd) >= .2), "\n")
# category enrichment: mean beta of the subclass vs the rest (Wilcoxon), subclasses with >= 6 pathways
sc <- names(which(table(pa_$subclass) >= 6))
en <- do.call(rbind, lapply(sc, function(s) { i <- pa_$subclass == s
  data.frame(subclass = s, n = sum(i), mean_beta = mean(pa_$beta_sd[i]), up = sum(i & pa_$q < .05 & pa_$beta_sd > 0), down = sum(i & pa_$q < .05 & pa_$beta_sd < 0),
             p = wilcox.test(pa_$beta_sd[i], pa_$beta_sd[!i])$p.value) }))
en$q <- p.adjust(en$p, "BH"); en <- en[order(en$mean_beta), ]; fwrite(en, "reanalysis/out/18_pathway_categories_H.csv")
cat("pathway subclasses along H:\n"); print(en, digits = 2, row.names = FALSE)
en$subclass <- factor(en$subclass, levels = en$subclass)
p2a <- ggplot(en, aes(mean_beta, subclass)) + geom_vline(xintercept = 0, colour = "#999999", linewidth = .3) +
  geom_segment(aes(x = 0, xend = mean_beta, yend = subclass), colour = "#bdbdbd") + geom_point(aes(size = n, fill = mean_beta, colour = q < .05), shape = 21, stroke = .6) +
  geom_text(aes(label = sprintf("%d↑ %d↓", up, down), x = ifelse(mean_beta > 0, mean_beta + .03, mean_beta - .03), hjust = ifelse(mean_beta > 0, 0, 1)), size = 2.4, colour = "#555555") +
  scale_fill_gradientn(colours = DIV, limits = c(-1, 1) * max(abs(en$mean_beta)), guide = "none") +
  scale_colour_manual(values = c(`FALSE` = "#d0d0d0", `TRUE` = "#191919"), labels = c("q ≥ 0.05", "q < 0.05"), name = "vs other pathways") +
  scale_size_area(max_size = 6, name = "pathways") + expand_limits(x = range(en$mean_beta) * 1.5) +
  labs(title = "A  MetaCyc pathway classes along H (mean adjusted effect; counts of pathways with q<0.05 up/down)", x = "mean SD of log pathway abundance per SD of H", y = NULL) + th +
  theme(legend.position = "right")
pt <- pa_[pa_$q < .05, ]; pt <- rbind(head(pt[order(pt$beta_sd), ], 20), head(pt[order(-pt$beta_sd), ], 20))
pt$lab <- substr(sprintf("%s (%s)", pt$name, pt$pid), 1, 80); pt$lab <- factor(pt$lab, levels = unique(pt$lab[order(pt$beta_sd)]))
p2b <- ggplot(pt, aes(beta_sd, lab, fill = substr(subclass, 1, 40))) + geom_col(width = .75) + geom_vline(xintercept = 0, colour = "#999999", linewidth = .3) +
  scale_fill_manual(values = rep(c(pal10, "#8f8f8f", "#4b2a8c", "#6b4000", "#a8d5ba", "#5c5c5c"), 3), name = "subclass") +
  labs(title = "B  The 20 pathways most decreased and increased along H", x = "SD of log pathway abundance per SD of H (adjusted for D, G2, age, sex, batch, depth)", y = NULL) +
  th + theme(legend.position = "right", axis.text.y = element_text(size = 7)) + guides(fill = guide_legend(ncol = 1))
ggsave(file.path(od, "V10d_pathways_along_H.png"), p2a / p2b + plot_layout(heights = c(1, 1.5)), width = 15, height = 17, dpi = 200, bg = "white")

# KO-level functional diversity and the curated marker genes (13_function_markers.R: H = (b1 - b3)/sqrt(2) from the joint model)
ko <- fread(".tmp/re/ko_unstrat.tsv", sep = "\t", header = TRUE, check.names = FALSE); setnames(ko, 1, "id")
setnames(ko, 2:ncol(ko), sub("[BC]$", "", sub("_.*", "", colnames(ko)[-1]))); KM <- as.matrix(ko[!id %in% c("UNMAPPED", "UNGROUPED"), ..ids])
kp <- t(t(KM) / colSums(KM))
kd <- data.frame(H, `KO richness (detected KOs)` = colSums(KM > 0), `KO Shannon diversity` = -colSums(kp * log(ifelse(kp > 0, kp, 1))),
                 `Unmapped reads (% CPM)` = unlist(ko[id == "UNMAPPED", ..ids]) / 1e4, check.names = FALSE)
cat("functional diversity, Spearman rho with H:", round(sapply(kd[, -1], cor, H, method = "spearman"), 2), "\n")
p2c <- ggplot(do.call(rbind, lapply(names(kd)[-1], function(k) data.frame(H, v = kd[[k]], m = k))), aes(H, v)) + geom_point(size = .3, alpha = .25, colour = "#8f8f8f") +
  geom_smooth(method = "gam", formula = y ~ s(x, k = 6), colour = "#1757ac", fill = "#84b9f3") + facet_wrap(~ m, scales = "free_y") +
  labs(title = "C  Functional (KEGG orthologue) diversity along H", x = "H (SD)", y = NULL) + th
mkH <- rbind(read.csv("reanalysis/out/13_function_markers.csv"), read.csv("reanalysis/out/13_fermentation_gas.csv"))
mkH <- mkH[mkH$gradient == "H" & mkH$prev >= .02, c("category", "fun", "kos", "prev", "beta", "q")]; mkH <- mkH[!duplicated(mkH$fun) & !duplicated(mkH$kos), ]   # same genes listed in both marker sets
mkH$fun <- factor(mkH$fun, levels = mkH$fun[order(mkH$beta)])
p2d <- ggplot(mkH, aes(beta, fun, colour = category)) + geom_vline(xintercept = 0, colour = "#999999", linewidth = .3) +
  geom_segment(aes(x = 0, xend = beta, yend = fun), linewidth = .5) + geom_point(aes(shape = q < .05), size = 2) +
  scale_shape_manual(values = c(`FALSE` = 1, `TRUE` = 16), labels = c("q ≥ 0.05", "q < 0.05"), name = NULL) +
  scale_colour_manual(values = rep(pal10, 2), name = NULL) +
  labs(title = "D  Curated marker genes along H (SD of log abundance per SD of H; joint model with G2, age, sex, batch)", x = "SD per SD of H", y = NULL) +
  th + theme(legend.position = "right", axis.text.y = element_text(size = 7)) + guides(colour = guide_legend(ncol = 1))
ggsave(file.path(od, "V10e_functions_along_H.png"), p2c / p2d + plot_layout(heights = c(.45, 1.6)), width = 14, height = 15, dpi = 200, bg = "white")
fwrite(mkH[order(mkH$beta), ], "reanalysis/out/18_markers_H.csv")
saveRDS(list(hs = hs, ga = ga, gstat = gstat, pa = pa_, en = en, kd = kd, mkH = mkH, tq = tq), "reanalysis/out/18_H_microbiome.rds")
