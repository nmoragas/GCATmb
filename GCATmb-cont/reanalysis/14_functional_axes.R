# Phase J2: functional axes of fermentation and gas metabolism.
# The 20 fermentation/gas marker functions of 13_function_markers.R (>= 2% carriers; log10 CPM, standardised) are summarised by
# PCA + varimax, k = 2 (largest eigenvalue gap; a third varimax component, H2 disposal, did not replicate: split-half Tucker median 0.31),
# plus FA3 = an a priori H2-disposal (gas-sink) index: mean z of hydrogenases, methanogenesis, sulfate reduction, reductive acetogenesis.
# Then: split-half stability, carrier taxa, axes along G1-G3 and H (section 4), associations with host factors (model C), with and without G1-G3.
suppressMessages({library(data.table); library(ggplot2); library(patchwork); library(mgcv)})
source("reanalysis/00_covars.R")
set.seed(2033)
core <- readRDS("audit/out/02_core.rds"); d <- readRDS("reanalysis/out/01_dat.rds"); ax <- readRDS("reanalysis/out/02d_axes.rds")
h <- readRDS("reanalysis/out/03_history.rds"); di <- readRDS("reanalysis/out/09_diet.rds"); tv <- readRDS("reanalysis/out/05_timing_vars.rds")
ids <- rownames(core$clr); S <- ax$S; cv <- mkcov(d); od <- "paper-v8/figures/explore"
ko <- fread(".tmp/re/ko_unstrat.tsv", sep = "\t", header = TRUE, check.names = FALSE); setnames(ko, 1, "id")
cn <- sub("[BC]$", "", sub("_.*", "", colnames(ko)[-1])); setnames(ko, 2:ncol(ko), cn); M <- as.matrix(ko[, ..ids]); rownames(M) <- ko$id
r <- read.csv("reanalysis/out/13_fermentation_gas.csv"); r <- unique(r[r$prev >= .02, c("category", "fun", "kos")])
F <- sapply(seq_len(nrow(r)), function(i) { k <- strsplit(r$kos[i], " ")[[1]]; v <- colSums(M[k, , drop = FALSE]); log10(v + max(min(v[v > 0]) / 2, 1e-3)) })
colnames(F) <- r$fun; Z <- scale(F)

## PCA + varimax, k = 2 (k = 3 was tried: third component unstable)
ev <- eigen(cor(Z), only.values = TRUE)$values
cat("eigenvalues:", round(ev[1:6], 2), " % variance:", round(100 * ev[1:4] / sum(ev), 1), "\n")
rotk <- function(Z, k = 2) { p <- prcomp(Z); L <- unclass(varimax(p$rotation[, 1:k] %*% diag(p$sdev[1:k]))$loadings); L }
L <- rotk(Z)
# orient and order: FA1 = Bacteroidales saccharolytic (acetate kinase), FA2 = facultative mixed-acid (formate hydrogenlyase), FA3 = H2 disposal (sulfate reduction)
anchor <- c("Acetate (ack, pta)", "Formate hydrogenlyase (hycE, Enterobacteriaceae)")
o <- sapply(anchor, function(a) which.max(abs(L[a, ]))); stopifnot(!anyDuplicated(o)); L <- L[, o]
L <- sweep(L, 2, sign(sapply(seq_along(anchor), function(j) L[anchor[j], j])), "*")
fa_names <- c(FA1 = "FA1 saccharolytic SCFA & aromatic (Bacteroidales-type)", FA2 = "FA2 facultative mixed-acid & amines (Enterobacterales)", FA3 = "FA3 H2 disposal / gas sinks (a priori index)")
colnames(L) <- names(fa_names)[1:2]
sink <- c("[FeFe]-hydrogenases (ferredoxin, bifurcating hydABC)", "Methanogenesis: CH4 (mcrABG)", "Sulfate reduction: H2S (dsrAB, aprA)", "Reductive acetogenesis (acsB, CODH/ACS)")
FA <- scale(cbind(Z %*% L %*% solve(crossprod(L)), rowMeans(Z[, sink]))); colnames(FA) <- names(fa_names)
Rs <- cor(Z[, sink]); cat("FA3 items: mean inter-item r", round(mean(Rs[upper.tri(Rs)]), 2), "; item-rest r:", round(sapply(sink, function(i) cor(Z[, i], rowMeans(Z[, setdiff(sink, i)]))), 2), "\n")
L <- cbind(L, FA3 = ifelse(rownames(L) %in% sink, 1 / length(sink), 0))   # FA3 weights, shown with the loadings
cat("varimax loadings:\n"); print(round(L, 2))
# split-half stability: Tucker congruence of matched loadings (50 splits)
tuck <- function(a, b) sum(a * b) / sqrt(sum(a^2) * sum(b^2))
cong <- t(replicate(50, { a <- sample(nrow(Z), nrow(Z) %/% 2); LA <- rotk(scale(F[a, ])); LB <- rotk(scale(F[-a, ]))
  sapply(1:2, function(j) { ca <- abs(apply(LA, 2, tuck, L[, j])); cb <- abs(apply(LB, 2, tuck, L[, j])); abs(tuck(LA[, which.max(ca)], LB[, which.max(cb)])) }) }))
cat("split-half Tucker congruence FA1, FA2 (5th pct / median):", round(apply(cong, 2, quantile, .05), 2), "/", round(apply(cong, 2, median), 2), "\n")
cat("R2 of each FA explained by G1-G3:", round(sapply(1:3, function(j) summary(lm(FA[, j] ~ S))$r.squared), 2), "\n")
# carrier taxa: genera most correlated with each FA
gmap <- read.csv("reanalysis/out/00_genus_map.csv"); rel <- core$otu / rowSums(core$otu)
Gr <- t(rowsum(t(rel), gmap$Genus[match(colnames(rel), gmap$species)])); Gr <- Gr[, colMeans(Gr > 0) >= .3 & colMeans(Gr) >= 1e-4]
rg <- cor(log10(Gr + 1e-6), FA, method = "spearman")
for (j in 1:3) { x <- sort(rg[, j], decreasing = TRUE); cat(names(fa_names)[j], " top +:", paste(sprintf("%s %.2f", names(x)[1:6], x[1:6]), collapse = ", "),
  "\n      top -:", paste(sprintf("%s %.2f", rev(names(x))[1:4], rev(x)[1:4]), collapse = ", "), "\n") }
write.csv(data.frame(category = r$category, fun = r$fun, round(L, 3)), "reanalysis/out/14_fa_loadings.csv", row.names = FALSE)

## common plotting bits
th <- theme_minimal(base_size = 10) + theme(panel.grid.minor = element_blank(), plot.title = element_text(face = "bold", size = 10.5), plot.title.position = "plot",
        panel.grid.major = element_line(colour = "#e6e6e6", linewidth = .3), text = element_text(colour = "#191919"))
DIV <- c("#1757ac", "#6aabf1", "#e9e9e9", "#f08a8b", "#c42a2b")
cols3 <- c(FA1 = "#257de0", FA2 = "#f47230", FA3 = "#00b894")

## (A) loadings
LD <- data.frame(fun = rep(r$fun, 3), category = rep(r$category, 3), fa = rep(colnames(L), each = nrow(L)), l = as.vector(L))
LD$fun <- factor(LD$fun, levels = rev(r$fun)); LD$fa <- factor(LD$fa, labels = fa_names)
LD$txt <- ifelse(LD$fa == fa_names[3], ifelse(LD$l > 0, "item", ""), ifelse(abs(LD$l) >= .3, sprintf("%.2f", LD$l), ""))
LD$l[LD$fa == fa_names[3]] <- ifelse(LD$l[LD$fa == fa_names[3]] > 0, .5, 0)
pA <- ggplot(LD, aes(fa, fun, fill = l)) + geom_tile(colour = "white", linewidth = 1) +
  geom_text(aes(label = txt, colour = I(ifelse(abs(l) > .6, "white", "#191919"))), size = 2.8) +
  scale_fill_gradientn(colours = DIV, limits = c(-1, 1), name = "loading") + scale_x_discrete(labels = label_wrap_gen(24)) +
  facet_grid(category ~ ., scales = "free_y", space = "free_y", switch = "y") +
  labs(title = "A  Functional axes of fermentation and gas metabolism", subtitle = sprintf("FA1-FA2: varimax loadings (%.0f%% of marker variance; |loading| >= 0.3 shown). FA3: items of the a priori H2-disposal index (equal weights).", 100 * sum(ev[1:2]) / sum(ev)), x = NULL, y = NULL) +
  th + theme(strip.text.y.left = element_text(angle = 0, face = "bold", hjust = 1), strip.placement = "outside", panel.grid.major = element_blank(), axis.text.x = element_text(size = 8.5))
ggsave(file.path(od, "V9a_functional_axes_loadings.png"), pA, width = 11, height = 7.5, dpi = 200, bg = "white")

## (B) section 4: functional axes along G1, G2, G3, H (GAM, 95% CI)
SS <- cbind(S, H = (S[, "G1"] - S[, "G3"]) / sqrt(2)); clab <- c(G1 = "G1", G2 = "G2", G3 = "G3", H = "H = (G1 − G3)/√2")
fc <- do.call(rbind, lapply(colnames(FA), function(f) do.call(rbind, lapply(colnames(SS), function(g) {
  m <- gam(y ~ s(x, k = 6), data = data.frame(y = FA[, f], x = SS[, g]), method = "REML")
  xs <- seq(quantile(SS[, g], .01), quantile(SS[, g], .99), length.out = 60); pr <- predict(m, newdata = data.frame(x = xs), se.fit = TRUE)
  data.frame(fa = fa_names[f], gradient = clab[g], x = xs, fit = pr$fit, lo = pr$fit - 1.96 * pr$se.fit, hi = pr$fit + 1.96 * pr$se.fit,
             r = cor(FA[, f], SS[, g], method = "spearman")) }))))
fc$fa <- factor(fc$fa, levels = fa_names); fc$gradient <- factor(fc$gradient, levels = clab)
rl <- unique(fc[, c("fa", "gradient", "r")])
pB <- ggplot(fc, aes(x, fit)) + geom_hline(yintercept = 0, colour = "#9c9c9c", linewidth = .3, linetype = 2) +
  geom_ribbon(aes(ymin = lo, ymax = hi), fill = "#84b9f3", alpha = .4) + geom_line(colour = "#1757ac", linewidth = .6) +
  geom_text(data = rl, aes(x = Inf, y = Inf, label = sprintf("ρ %.2f", r)), hjust = 1.1, vjust = 1.4, size = 2.8, colour = "#444444", inherit.aes = FALSE) +
  facet_grid(fa ~ gradient, switch = "y", labeller = labeller(fa = label_wrap_gen(22))) +
  labs(title = "E  Functional axes of fermentation and gas metabolism along the gradients (GAM, 95% CI; SD units; ρ = Spearman)", x = "gradient score (SD)", y = NULL) +
  th + theme(strip.text.y.left = element_text(angle = 0, hjust = 1, face = "bold"), strip.placement = "outside", strip.text.x = element_text(face = "bold"))
ggsave(file.path(od, "V4e_functional_axes_along_gradients.png"), pB, width = 12, height = 6.2, dpi = 200, bg = "white")

## (C) host factors: model C (all covariates, mutually adjusted, + sequencing depth), and model C + G1-G3 (function beyond composition)
dd <- data.frame(FA, S, cv, log_raw = d$log_raw, inf1y = as.integer(tv$inf_win %in% c("0-3m", "3-6m", "6-12m")), prudent = di$DI$prudent)
fC <- ~ log_raw + dna_log + age10 + sex + educ + bmi_cat + smoking + alcohol + pa_mets + diet + digestive + hypertension + diabetes + hyperchol + cvd + cancer +
  autoimm + respir + abx + ppi + laxative + probiotic + bristol + fit   # dna_log, fit: REDCap 2026-12
tm <- c(age10 = "Age +10 y", sexMale = "Male", educuniversity = "University", bmi_catobese = "Obese", bmi_catoverweight = "Overweight",
  smokingcurrent = "Current smoker", smokingformer = "Former smoker", alcoholnever = "Never drinker", alcoholhigh = "High alcohol", pa_mets = "Physical activity +1 MET",
  diet = "Diet score +1 SD", bristol = "Bristol +1 type", `abx<=1m` = "Antibiotics ≤1 m", `abx1-3m` = "Antibiotics 1-3 m", ppi = "Acid suppressant",
  laxative = "Laxative", probiotic = "Probiotic", digestive = "Digestive disease", hypertension = "Hypertension", diabetes = "Diabetes",
  hyperchol = "Hypercholesterolaemia", cvd = "Cardiovascular disease", cancer = "Cancer", autoimm = "Autoimmune disease", respir = "Respiratory disease")
grp <- c(rep("Demography", 3), rep("Lifestyle", 9), rep("Medication", 5), rep("Disease", 8)); names(grp) <- names(tm)
ok <- complete.cases(dd[, all.vars(fC)]); D <- dd[ok, ]
assoc <- function(y, adjG) { f <- update(fC, paste(y, "~ .", if (adjG) "+ G1 + G2 + G3" else ""))
  m <- lm(f, data = D); cf <- summary(m)$coefficients; tt <- intersect(names(tm), rownames(cf))
  data.frame(outcome = y, adjG = adjG, term = tt, est = cf[tt, 1], se = cf[tt, 2], p = cf[tt, 4], r2 = summary(m)$r.squared) }
A <- do.call(rbind, lapply(c("FA1", "FA2", "FA3"), function(y) rbind(assoc(y, FALSE), assoc(y, TRUE))))
A <- rbind(A, do.call(rbind, lapply(c("G1", "G2", "G3"), function(y) assoc(y, FALSE))))
A$q <- ave(A$p, A$adjG, FUN = function(p) p.adjust(p, "BH"))
write.csv(A, "reanalysis/out/14_fa_assoc.csv", row.names = FALSE)
cat("\nR2 (model C) by outcome:\n"); print(unique(A[, c("outcome", "adjG", "r2")]), row.names = FALSE)
# extra timing exposure: infection <= 1 y (EHR) on top of model C
inf <- t(sapply(c("FA1", "FA2", "FA3", "G1", "G2", "G3"), function(y) { m <- lm(update(fC, paste(y, "~ . + inf1y")), data = D); summary(m)$coefficients["inf1y", c(1, 4)] }))
cat("\ninfection <= 1 y (EHR), adjusted for model C:\n"); print(round(inf, 4))

A$lab <- factor(tm[A$term], levels = rev(tm)); A$grp <- factor(grp[A$term], levels = unique(grp))
A$col <- factor(ifelse(A$outcome %in% c("G1", "G2", "G3"), paste0(A$outcome, " (reference)"), ifelse(A$adjG, paste0(A$outcome, " | G1-G3"), A$outcome)),
  levels = c("FA1", "FA2", "FA3", "FA1 | G1-G3", "FA2 | G1-G3", "FA3 | G1-G3", "G1 (reference)", "G2 (reference)", "G3 (reference)"))
lim <- max(abs(A$est))
pC <- ggplot(A, aes(col, lab)) + geom_point(aes(size = abs(est), fill = est, colour = q < 0.05), shape = 21, stroke = .6) +
  geom_text(aes(label = ifelse(q < 0.05, sprintf("%+.2f", est), "")), size = 2.3, colour = "#191919", nudge_x = .38) +
  geom_vline(xintercept = c(3.5, 6.5), colour = "#bdbdbd", linewidth = .4) +
  facet_grid(grp ~ ., scales = "free_y", space = "free_y", switch = "y") +
  scale_fill_gradientn(colours = DIV, limits = c(-lim, lim), name = "SD of axis") + scale_size_area(max_size = 6.5, guide = "none") +
  scale_colour_manual(values = c(`FALSE` = "#d0d0d0", `TRUE` = "#191919"), labels = c("q ≥ 0.05", "q < 0.05"), name = NULL) +
  scale_x_discrete(labels = function(x) sub(" \\| ", "\n| ", sub(" \\(", "\n(", x))) +
  labs(title = "B  Host factors and the functional axes (mutually adjusted, model C + sequencing depth; n = 1,260; BH-adjusted)",
       subtitle = "Left: functional axes. Middle: also adjusted for G1-G3 (function beyond taxonomic composition). Right: G1-G3 for reference.", x = NULL, y = NULL) +
  th + theme(strip.text.y.left = element_text(angle = 0, face = "bold", hjust = 1), strip.placement = "outside", axis.text.x = element_text(size = 8.5))
ggsave(file.path(od, "V9b_functional_axes_host_factors.png"), pC, width = 13, height = 9.5, dpi = 200, bg = "white")
# paper Figure 6: loadings (A) above host-factor associations (B)
ggsave("paper-v8/figures/Fig6_functional_axes.png", pA / pC + plot_layout(heights = c(7.5, 9.5)), width = 13, height = 17.5, dpi = 300, bg = "white")
saveRDS(list(L = L, FA = FA, ev = ev, cong = cong, rg = rg, assoc = A, inf = inf), "reanalysis/out/14_functional_axes.rds")
cat("done\n")
