# Phase M: does the CAG-170 health signature (da Silva et al., Cell Host Microbe 2026;34:379-392, UHGG, 11,115 metagenomes) validate here?
# Species lists (Tables S3/S4) are not public (GitHub microfundiv-lab/SecretBugs has code only), so we test what the text defines:
#  (1) CAG-170 genus and species: higher in health (paper: 11/13 species health-associated; obesity, IBD, ME/CFS contexts)
#  (2) family signature: health families Oscillospiraceae, Ruminococcaceae*, CAG-508 vs disease families Streptococcaceae,
#      Enterobacteriaceae, Erysipelotrichaceae, Veillonellaceae, Clostridiaceae (*absent from our GTDB-style taxonomy)
#  (3) CAG-170 vs a dysbiosis score built as in HMP2 (median Bray-Curtis distance to a healthy reference set)
#  (4) co-abundance: positive with Oscillospirales, negative with Lachnospiraceae, Bacteroidales, Peptostreptococcales
#  (5) function: B12 biosynthesis genes enriched in CAG-170 genomes; arginine biosynthesis (carA/B, argC, argJ) depleted
# and, for our framing, where CAG-170 sits relative to H, G1-G3 and transit (Bristol).
suppressMessages({library(data.table); library(ggplot2); library(patchwork); library(zCompositions); library(vegan)})
source("reanalysis/00_covars.R")
set.seed(2035)
od <- "paper-v8/figures/explore"
core <- readRDS("audit/out/02_core.rds"); d <- readRDS("reanalysis/out/01_dat.rds"); ax <- readRDS("reanalysis/out/02d_axes.rds")
h <- readRDS("reanalysis/out/03_history.rds"); gmap <- read.csv("reanalysis/out/00_genus_map.csv")
ids <- rownames(core$clr); S <- ax$S; cv <- mkcov(d); n <- nrow(S)
H <- (S[, "G1"] - S[, "G3"]) / sqrt(2); H <- H / sd(H)
th <- theme_minimal(base_size = 10) + theme(panel.grid.minor = element_blank(), plot.title = element_text(face = "bold", size = 10),
        panel.grid.major = element_line(colour = "#e6e6e6", linewidth = .3), text = element_text(colour = "#191919"), legend.position = "bottom")
rel <- core$otu / rowSums(core$otu); gm <- gmap[match(colnames(rel), gmap$species), ]
Gr <- t(rowsum(t(rel), gm$Genus)); Fr <- t(rowsum(t(rel), gm$Family))
clr <- function(M) { Z <- cmultRepl(M, method = "CZM", output = "p-counts", z.warning = 1, suppress.print = TRUE); as.matrix(log(Z) - rowMeans(log(Z))) }
Gc <- clr(Gr[, colMeans(Gr > 0) >= .2]); Fc <- clr(Fr[, colMeans(Fr > 0) >= .2])
cag <- Gc[, "CAG-170"]
sp170 <- gm$species[gm$Genus == "CAG-170"]
cat("CAG-170: species in taxonomy", length(sp170), "; detected per sample: median", median(rowSums(rel[, sp170] > 0)),
    "; genus prevalence", round(mean(Gr[, "CAG-170"] > 0), 3), "; median rel. abundance %", round(100 * median(Gr[, "CAG-170"]), 3), "\n")
cat("species prevalence (%):", round(100 * sort(colMeans(rel[, sp170] > 0), decreasing = TRUE)), "\n")

## health outcomes available in a population cohort (exposure-free reference = no chronic disease, no recent drugs, BMI 18.5-30, non-smoker)
inf1 <- as.integer(!is.na(h$inf_last_yrs) & h$inf_last_yrs <= 1)
dxb <- function(v) as.integer(!is.na(h[[paste0(v, "_first")]]) & as.Date(h[[paste0(v, "_first")]]) <= d$fecal_date)   # EHR diagnosis before stool
nchron <- rowSums(cbind(cv$digestive, cv$hypertension, cv$diabetes, cv$hyperchol, cv$cvd, cv$cancer, cv$autoimm, cv$respir), na.rm = TRUE)
ref <- nchron == 0 & cv$abx == "none" & !cv$ppi & !is.na(cv$bmi) & cv$bmi >= 18.5 & cv$bmi < 30 & cv$smoking != "current" & !is.na(cv$smoking)
cat("healthy reference set:", sum(ref, na.rm = TRUE), "\n")
hv <- list(`Healthy reference (vs rest)` = as.integer(ref), `Chronic conditions (count)` = nchron, `Obese (BMI ≥30)` = as.integer(cv$bmi_cat == "obese"), BMI = cv$bmi,
  Hypertension = cv$hypertension, Diabetes = cv$diabetes, `Digestive disease` = cv$digestive, `IBS / constipation (EHR)` = dxb("ibs_constip"),
  `Diverticular disease (EHR)` = dxb("diverticular"), `IBD (EHR)` = dxb("ibd"), `Colorectal polyp (EHR)` = dxb("colorectal_polyp"), `Depression / anxiety (EHR)` = dxb("depr_anx"),
  `Infection ≤1 y (EHR)` = inf1, `Antibiotics ≤3 months` = as.integer(cv$abx != "none"), `PPI / acid suppressant` = cv$ppi, `Current smoker` = as.integer(cv$smoking == "current"))
base <- data.frame(age10 = cv$age10, sex = cv$sex, batch = d$batch, log_raw = d$log_raw, dna_log = cv$dna_log)
# association of a microbial feature x (per SD) with each outcome; adj = base, + Bristol, + H (is the feature informative beyond H?)
assoc <- function(x, lab) do.call(rbind, lapply(names(hv), function(k) { y <- hv[[k]]; bin <- all(y %in% c(0, 1, NA))
  do.call(rbind, lapply(c("base", "+ Bristol", "+ H"), function(a) {
    dd <- data.frame(y = if (bin) y else as.numeric(scale(y)), x = as.numeric(scale(x)), base)
    if (a == "+ Bristol") dd$bristol <- cv$bristol; if (a == "+ H") dd$H <- H
    m <- if (bin) glm(y ~ ., binomial, dd) else lm(y ~ ., dd); cf <- summary(m)$coefficients["x", ]
    data.frame(feature = lab, outcome = k, adj = a, n = nobs(m), n_cases = if (bin) sum(dd$y[complete.cases(dd)]) else NA, est = cf[1], se = cf[2], p = cf[4]) })) }))

## (1) CAG-170 genus and species
spc <- sapply(sp170, function(s) { v <- rel[, s]; log10(v + min(v[v > 0]) / 2) })   # species: log relative abundance (many zeros)
# the paper used both MaAsLin2 (log relative abundance) and ALDEx2 (CLR): report both scales for the genus
cag_lra <- log10(Gr[, "CAG-170"])
A1 <- rbind(assoc(cag, "CAG-170 (genus CLR)"), assoc(cag_lra, "CAG-170 (genus log rel. abundance)"), assoc(H, "H score"))
A1 <- A1[!(A1$feature == "H score" & A1$adj == "+ H"), ]   # H adjusted for itself is meaningless
sp_a <- do.call(rbind, lapply(sp170, function(s) { a <- assoc(spc[, s], s); a[a$adj == "base", ] }))
sp_a$prev <- colMeans(rel[, sp170] > 0)[sp_a$feature]

## (2) family signature balance (health families vs disease families), as a log-ratio of geometric means
hf <- intersect(c("Oscillospiraceae", "Ruminococcaceae", "CAG-508"), colnames(Fc)); df_ <- intersect(c("Streptococcaceae", "Enterobacteriaceae", "Erysipelotrichaceae", "Veillonellaceae", "Clostridiaceae"), colnames(Fc))
cat("health families present:", hf, "; disease families present:", df_, "\n")
fam_bal <- sqrt(length(hf) * length(df_) / (length(hf) + length(df_))) * (rowMeans(Fc[, hf, drop = FALSE]) - rowMeans(Fc[, df_, drop = FALSE]))
A2 <- assoc(fam_bal, "Family balance (health − disease families)")
fam_one <- do.call(rbind, lapply(c(hf, df_), function(f) { a <- assoc(Fc[, f], f); cbind(a[a$adj == "base", ], side = if (f %in% hf) "health family" else "disease family") }))

## (3) dysbiosis score as in HMP2: median Bray-Curtis distance to the healthy reference samples (self excluded)
BC <- as.matrix(vegdist(rel, "bray")); rr <- which(ref %in% TRUE)
dys <- sapply(seq_len(n), function(i) median(BC[i, setdiff(rr, i)]))
A3 <- assoc(dys, "Dysbiosis score (median BC to reference)")
dys_cor <- c(rho_CAG170 = cor(cag, dys, method = "spearman"), rho_CAG170_lra = cor(cag_lra, dys, method = "spearman"), rho_H = cor(H, dys, method = "spearman"), rho_famBal = cor(fam_bal, dys, method = "spearman"))
mdys <- lm(scale(cag) ~ scale(dys) + age10 + sex + batch + log_raw + dna_log, base)
cat("Spearman rho with dysbiosis score:", round(dys_cor, 2), "; CAG-170 (SD) per SD dysbiosis, adjusted:", round(coef(mdys)[2], 2), "\n")
# high vs low dysbiosis (paper: top 10% of reference-defined distances); here: above the 90th percentile of the reference samples' own scores
hi_dys <- dys > quantile(dys[rr], .9)
cat("high-dysbiosis samples:", sum(hi_dys), "; CAG-170 CLR mean low/high:", round(tapply(cag, hi_dys, mean), 2), "; Wilcoxon p", signif(wilcox.test(cag ~ hi_dys)$p.value, 2), "\n")

## (4) co-abundance of CAG-170 with other genera by family/order (CLR correlation; paper: + Oscillospirales; − Lachnospirales, Bacteroidales, Peptostreptococcales)
grp_of <- function(f) ifelse(f %in% c("Oscillospiraceae", "Ruminococcaceae", "Acutalibacteraceae", "CAG-272", "Butyricicoccaceae", "Anaerotruncaceae"), "Oscillospirales",
  ifelse(f == "Lachnospiraceae", "Lachnospirales",
  ifelse(f %in% c("Bacteroidaceae", "Rikenellaceae", "Tannerellaceae", "Prevotellaceae", "Muribaculaceae", "Marinifilaceae", "Barnesiellaceae", "Porphyromonadaceae"), "Bacteroidales",
  ifelse(f %in% c("Peptostreptococcaceae", "Anaerovoracaceae", "Peptoniphilaceae"), "Peptostreptococcales",
  ifelse(f %in% c("CAG-508", "UBA660", "CAG-138", "CAG-74", "Christensenellaceae"), "CAG-508 / Christensenellales / RF39", "other")))))
co <- data.frame(genus = colnames(Gc), r = drop(cor(Gc, cag)), family = gmap$Family[match(colnames(Gc), gmap$Genus)])
co <- co[co$genus != "CAG-170", ]; co$group <- grp_of(co$family)
co_sum <- aggregate(r ~ group, co, function(v) c(n = length(v), mean = mean(v), frac_pos = mean(v > 0))); co_sum <- do.call(data.frame, co_sum)
cat("CAG-170 co-abundance by group:\n"); print(co_sum, digits = 2, row.names = FALSE)

## (5) function: B12 de novo biosynthesis KOs (cbi/cob) and arginine biosynthesis KOs (carA/B, argC, argJ) vs CAG-170 abundance
ko <- fread(".tmp/re/ko_unstrat.tsv", sep = "\t", header = TRUE, check.names = FALSE); setnames(ko, 1, "id")
setnames(ko, 2:ncol(ko), sub("[BC]$", "", sub("_.*", "", colnames(ko)[-1]))); KM <- as.matrix(ko[, ..ids]); rownames(KM) <- ko$id
fs <- list(`B12 biosynthesis (cbiA/cobB…cobS, cobT; 16 KOs)` = c("K02224", "K06042", "K02188", "K03399", "K02191", "K05936", "K02189", "K05934", "K05895", "K02190", "K02233", "K00768", "K02231", "K02225", "K02227", "K02232"),
  `Arginine biosynthesis (carA, carB, argC, argJ)` = c("K01956", "K01955", "K00145", "K00620"),
  `B12-dependent enzymes (mut, metH)` = c("K01847", "K00548"))
fx <- do.call(rbind, lapply(names(fs), function(k) { v <- colSums(KM[intersect(fs[[k]], rownames(KM)), , drop = FALSE]); y <- log10(v + min(v[v > 0]) / 2)
  m <- lm(scale(y) ~ scale(cag) + H + age10 + sex + batch + log_raw, base)
  data.frame(function_ = k, rho = cor(y, cag, method = "spearman"), beta_adj_H = coef(m)[2], p_adj_H = summary(m)$coefficients[2, 4]) }))
cat("functions vs CAG-170:\n"); print(fx, digits = 2, row.names = FALSE)

## position of CAG-170 in our gradient space
pos <- c(r_lra_clr = cor(cag, cag_lra), r_lra_H = cor(cag_lra, H), r_lra_richness = cor(cag_lra, ax$mk$richness), r_clr_richness = cor(cag, ax$mk$richness), r_G1 = cor(cag, S[, "G1"]), r_G2 = cor(cag, S[, "G2"]), r_G3 = cor(cag, S[, "G3"]), r_H = cor(cag, H), r_Bristol = cor(cag, cv$bristol, use = "complete"),
         rank_r_H = rank(-abs(cor(Gc, H)))[colnames(Gc) == "CAG-170"], n_genera = ncol(Gc))
cat("CAG-170 in gradient space:", paste(names(pos), round(pos, 2), collapse = "; "), "\n")

out <- rbind(A1, A2, A3); out$q <- ave(out$p, out$feature, out$adj, FUN = function(p) p.adjust(p, "BH"))
fwrite(out, "reanalysis/out/19_cag170_assoc.csv"); fwrite(sp_a, "reanalysis/out/19_cag170_species.csv"); fwrite(fam_one, "reanalysis/out/19_families.csv")
fwrite(co, "reanalysis/out/19_cag170_coabundance.csv"); fwrite(fx, "reanalysis/out/19_cag170_functions.csv")
cat("\nCAG-170, H, family balance, dysbiosis vs outcomes:\n"); print(out[, c("feature", "outcome", "adj", "n_cases", "est", "p", "q")], digits = 2, row.names = FALSE)
cat("\nCAG-170 species (base model): health-direction count by outcome\n")
sp_a$healthy_dir <- ifelse(sp_a$outcome %in% c("Healthy reference (vs rest)"), sp_a$est > 0, sp_a$est < 0)
print(aggregate(cbind(healthy_dir, sig_healthy = healthy_dir & p < .05, sig_other = !healthy_dir & p < .05) ~ outcome, sp_a, sum), row.names = FALSE)

## figure
ol <- names(hv); out$outcome <- factor(out$outcome, levels = rev(ol))
pf <- out[out$feature != "Dysbiosis score (median BC to reference)", ]
pf$feature <- factor(pf$feature, levels = c("CAG-170 (genus CLR)", "CAG-170 (genus log rel. abundance)", "Family balance (health − disease families)", "H score"))
pA <- ggplot(pf, aes(est, outcome, colour = feature, shape = adj, alpha = q < .05)) + geom_vline(xintercept = 0, colour = "#999999", linewidth = .3) +
  geom_pointrange(aes(xmin = est - 1.96 * se, xmax = est + 1.96 * se), position = position_dodge(width = .75), size = .2) +
  scale_colour_manual(values = c("#00b894", "#1757ac", "#f2a600", "#c42a2b"), name = NULL) + scale_shape_manual(values = c(16, 17, 1), name = "adjusted for age, sex, batch, depth, DNA") +
  scale_alpha_manual(values = c(`FALSE` = .35, `TRUE` = 1), guide = "none") + guides(colour = guide_legend(nrow = 4), shape = guide_legend(nrow = 3)) +
  labs(title = "A  Per SD of each microbial feature: log OR (binary) or SD (numeric)", x = "effect (negative = less of the outcome)", y = NULL) + th
spd <- sp_a; spd$outcome <- factor(spd$outcome, levels = rev(ol)); spd$sp <- factor(sub("CAG-170_", "", spd$feature), levels = sub("CAG-170_", "", sp170[order(-colMeans(rel[, sp170] > 0))]))
lim <- quantile(abs(spd$est), .98)
pB <- ggplot(spd, aes(sp, outcome, fill = pmax(pmin(est, lim), -lim))) + geom_tile(colour = "white") + geom_text(aes(label = ifelse(p < .05, "•", "")), size = 4) +
  scale_fill_gradientn(colours = c("#1757ac", "#6aabf1", "#f4f4f4", "#f08a8b", "#c42a2b"), limits = c(-lim, lim), name = "effect per SD") +
  labs(title = "B  The 15 CAG-170 species (log relative abundance; • p < 0.05)", x = NULL, y = NULL) + th + theme(axis.text.x = element_text(angle = 50, hjust = 1, size = 7))
pC <- ggplot(data.frame(dys, cag, ref = ifelse(ref %in% TRUE, "healthy reference", "other")), aes(dys, cag)) + geom_point(aes(colour = ref), size = .5, alpha = .5) +
  geom_smooth(method = "gam", formula = y ~ s(x, k = 6), colour = "#191919") + scale_colour_manual(values = c("#00b894", "#bdbdbd"), name = NULL) +
  labs(title = sprintf("C  CAG-170 vs dysbiosis score (ρ = %.2f)", dys_cor[1]), x = "dysbiosis: median Bray–Curtis distance to healthy reference", y = "CAG-170 CLR") + th
co$group <- factor(co$group, levels = c("Oscillospirales", "CAG-508 / Christensenellales / RF39", "other", "Peptostreptococcales", "Bacteroidales", "Lachnospirales"))
pD <- ggplot(co, aes(r, group)) + geom_vline(xintercept = 0, colour = "#999999", linewidth = .3) + geom_boxplot(outlier.shape = NA, fill = "#e9f3fc", colour = "#1757ac", width = .5) +
  geom_jitter(height = .15, size = .4, alpha = .4) + labs(title = "D  Co-abundance of other genera with CAG-170 (CLR correlation)", x = "r with CAG-170", y = NULL) + th
ggsave(file.path(od, "V11_CAG170_signature.png"), (pA | pB) / (pC | pD) + plot_layout(heights = c(1.4, 1)), width = 16, height = 14, dpi = 200, bg = "white")
saveRDS(list(out = out, sp = sp_a, fam = fam_one, co = co, fx = fx, dys = dys, ref = ref, pos = pos, dys_cor = dys_cor), "reanalysis/out/19_cag170.rds")
