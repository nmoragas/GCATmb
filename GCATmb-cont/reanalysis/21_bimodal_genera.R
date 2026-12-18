# Phase N: why are some genera bimodal on the log-abundance scale (density plots of the participant profile)?
# Hypothesis: colonised vs not colonised. In non-carriers, Kraken2/Bracken still assigns a low background of reads (shared k-mers,
# misclassification, index hopping), so "absent" shows up as a low mode instead of zeros.
# (1) screen genera (mean >= 0.05%) with Hartigan's dip test and a 2-component Gaussian mixture on log10 relative abundance
# (2) for bimodal genera: size and read level of the low mode; batch check (an artefact would differ by sequencing batch)
# (3) what carrier state relates to: G1-G3/H and host factors (logistic, mutually adjusted)
# (4) co-occurrence / exclusion between carrier states (odds ratios)
suppressMessages({library(data.table); library(ggplot2); library(patchwork); library(mclust); library(diptest)})
source("reanalysis/00_covars.R")
set.seed(2036)
od <- "paper-v8/figures/explore"
core <- readRDS("audit/out/02_core.rds"); d <- readRDS("reanalysis/out/01_dat.rds"); ax <- readRDS("reanalysis/out/02d_axes.rds")
gmap <- read.csv("reanalysis/out/00_genus_map.csv"); cv <- mkcov(d); S <- ax$S; H <- (S[, "G1"] - S[, "G3"]) / sqrt(2); H <- H / sd(H)
th <- theme_minimal(base_size = 10) + theme(panel.grid.minor = element_blank(), plot.title = element_text(face = "bold", size = 10),
        panel.grid.major = element_line(colour = "#e6e6e6", linewidth = .3), text = element_text(colour = "#191919"), legend.position = "bottom")
tot <- rowSums(core$otu); Gc <- t(rowsum(t(core$otu), gmap$Genus[match(colnames(core$otu), gmap$species)])); Gr <- Gc / tot
L <- log10(Gr + 1e-6)

## (1) screen: dip test + 2-component mixture (unequal variances); bimodal = dip q < 0.01, both components >= 5%,
## and Ashman's D > 2 (well-separated means)
cand <- colnames(Gr)[colMeans(Gr) >= 5e-4]
scr <- rbindlist(lapply(cand, function(g) { x <- L[, g]; m <- Mclust(x, G = 2, modelNames = "V", verbose = FALSE)
  mu <- m$parameters$mean; sg <- sqrt(m$parameters$variance$sigmasq); pr <- m$parameters$pro; lo <- which.min(mu)
  data.table(genus = g, mean_pct = 100 * mean(Gr[, g]), dip = dip.test(x)$statistic, p_dip = dip.test(x)$p.value,
             low_frac = pr[lo], low_mu = mu[lo], high_mu = mu[-lo], ashman_D = sqrt(2) * abs(diff(mu)) / sqrt(sum(sg^2)),
             low_mode_reads = median(Gc[m$classification == lo, g]), high_mode_reads = median(Gc[m$classification != lo, g])) }))
scr[, q_dip := p.adjust(p_dip, "BH")]
scr[, bimodal := q_dip < .01 & pmin(low_frac, 1 - low_frac) >= .05 & ashman_D > 2]
scr <- scr[order(-bimodal, q_dip)]; fwrite(scr, "reanalysis/out/21_bimodal_screen.csv")
bm <- scr[bimodal == TRUE, genus]
cat("genera screened:", nrow(scr), "; bimodal:", length(bm), "\n"); print(scr[bimodal == TRUE, .(genus, mean_pct = round(mean_pct, 2), low_frac = round(low_frac, 2),
  low_pct = signif(100 * 10^low_mu, 2), high_pct = signif(100 * 10^high_mu, 2), ashman_D = round(ashman_D, 1), low_mode_reads = round(low_mode_reads), high_mode_reads = round(high_mode_reads))])

## carrier classification (posterior from the mixture)
car <- sapply(bm, function(g) { m <- Mclust(L[, g], G = 2, modelNames = "V", verbose = FALSE); as.integer(m$classification == which.max(m$parameters$mean)) })

## (2) batch check: carrier prevalence by sequencing batch; low-mode level relative to total reads
bt <- rbindlist(lapply(bm, function(g) data.table(genus = g, carriers_B1 = mean(car[d$batch == "B1", g]), carriers_B2 = mean(car[d$batch == "B2", g]),
  p_batch = fisher.test(table(car[, g], d$batch))$p.value)))
cat("\ncarrier prevalence by batch:\n"); print(bt, digits = 2)

## (3) carrier state vs gradients and host factors (logistic; host model mutually adjusted)
gr <- rbindlist(lapply(bm, function(g) { y <- car[, g]
  rbindlist(lapply(c("G1", "G2", "G3", "H"), function(k) { m <- glm(y ~ x + age10 + sex + batch, binomial, data.frame(y, x = if (k == "H") H else S[, k], cv[, c("age10", "sex")], batch = d$batch))
    data.table(genus = g, term = k, est = coef(m)["x"], p = summary(m)$coefficients["x", 4]) })) }))
hostf <- y ~ age10 + sex + bmi_cat + smoking + alcohol + pa_mets + diet + abx + ppi + laxative + bristol + digestive + diabetes + batch
ho <- rbindlist(lapply(bm, function(g) { dd <- data.frame(y = car[, g], cv, batch = d$batch); m <- glm(hostf, binomial, dd); cf <- summary(m)$coefficients[-1, ]
  data.table(genus = g, term = rownames(cf), est = cf[, 1], p = cf[, 4]) }))
ho <- ho[term != "batchB2"]; ho[, q := p.adjust(p, "BH")]; gr[, q := p.adjust(p, "BH")]
fwrite(rbind(gr[, .(genus, term, est, p, q, model = "gradient (age, sex, batch)")], ho[, .(genus, term, est, p, q, model = "host (mutually adjusted)")]), "reanalysis/out/21_carrier_assoc.csv")
cat("\ncarrier state vs gradients (log OR per SD):\n"); print(dcast(gr, genus ~ term, value.var = "est"), digits = 2)
cat("\nhost factors with q < 0.05:\n"); print(ho[q < .05][order(genus, p)], digits = 2)

## (4) co-occurrence of carrier states: odds ratios (Haldane-corrected), Fisher p
pairs <- CJ(a = bm, b = bm)[a < b]
co <- pairs[, { t <- table(factor(car[, a], 0:1), factor(car[, b], 0:1)) + .5; list(logOR = log(t[1, 1] * t[2, 2] / (t[1, 2] * t[2, 1])),
  p = fisher.test(table(car[, a], car[, b]))$p.value) }, by = .(a, b)]
co[, q := p.adjust(p, "BH")]; fwrite(co, "reanalysis/out/21_carrier_cooccurrence.csv")
cat("\nstrongest co-occurrence / exclusion:\n"); print(co[order(-abs(logOR))][q < .05][1:15], digits = 2)
# Prevotella vs Bacteroides-type state: the classic enterotype exclusion, for reference
if ("Prevotella" %in% bm) cat("Prevotella carriers: mean Bacteroides+Phocaeicola %:", round(100 * tapply(Gr[, "Bacteroides"] + Gr[, "Phocaeicola"], car[, "Prevotella"], mean), 1), "\n")

## figure
dd <- rbindlist(lapply(bm, function(g) data.table(genus = g, x = L[, g], state = ifelse(car[, g] == 1, "carrier (high mode)", "low mode"))))
dd[, genus := factor(genus, levels = bm)]
lab <- scr[bimodal == TRUE, setNames(sprintf("%s\n%.0f%% low mode; low ≈ %s reads", genus, 100 * low_frac, signif(low_mode_reads, 2)), genus)]
pA <- ggplot(dd, aes(x)) + geom_histogram(aes(fill = state), bins = 50, colour = NA) + facet_wrap(~ genus, scales = "free", labeller = as_labeller(lab), ncol = 4) +
  scale_fill_manual(values = c("#257de0", "#bdbdbd"), name = NULL) + labs(title = "A  Bimodal genera: log10 relative abundance, split by the 2-component mixture", x = "log10 relative abundance", y = "participants") + th +
  theme(strip.text = element_text(size = 8))
gm2 <- copy(gr); gm2[, genus := factor(genus, levels = rev(bm))]
pB <- ggplot(gm2, aes(term, genus, fill = pmax(pmin(est, 1.5), -1.5))) + geom_tile(colour = "white") + geom_text(aes(label = ifelse(q < .05, sprintf("%+.1f", est), "")), size = 2.6) +
  scale_fill_gradientn(colours = c("#1757ac", "#6aabf1", "#f4f4f4", "#f08a8b", "#c42a2b"), limits = c(-1.5, 1.5), name = "log OR\nper SD") +
  labs(title = "B  Carrier state vs gradients", x = NULL, y = NULL) + th + theme(legend.position = "right", axis.text.y = element_text(face = "italic"))
cm <- rbind(co, co[, .(a = b, b = a, logOR, p, q)]); cm[, a := factor(a, levels = bm)]; cm[, b := factor(b, levels = rev(bm))]
pC <- ggplot(cm, aes(a, b, fill = pmax(pmin(logOR, 2), -2))) + geom_tile(colour = "white") + geom_text(aes(label = ifelse(q < .05, sprintf("%+.1f", logOR), "")), size = 2.3) +
  scale_fill_gradientn(colours = c("#1757ac", "#6aabf1", "#f4f4f4", "#f08a8b", "#c42a2b"), limits = c(-2, 2), name = "log OR") +
  labs(title = "C  Co-occurrence of carrier states (blue = mutual exclusion)", x = NULL, y = NULL) + th +
  theme(legend.position = "right", axis.text.x = element_text(angle = 45, hjust = 1, face = "italic"), axis.text.y = element_text(face = "italic"))
ggsave(file.path(od, "V12_bimodal_genera.png"), pA / (pB | pC) + plot_layout(heights = c(1.3, 1)), width = 15, height = 15, dpi = 200, bg = "white")
saveRDS(list(scr = scr, car = car, gr = gr, ho = ho, co = co, bt = bt), "reanalysis/out/21_bimodal.rds")
