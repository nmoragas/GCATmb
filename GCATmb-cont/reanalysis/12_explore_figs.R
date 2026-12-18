# Phase I: exploration figures (candidates for the paper), written to paper-v8/figures/explore/
#  V1 trajectories in gradient space by time since exposure (adjusted, bootstrap 95% ellipses)
#  V2 adjusted effect vectors (model C coefficients on G1-G3, bootstrap 95% ellipses)
#  V3 exposure surfaces over the gradient planes (GAM smooths)
#  V4 community composition along each gradient (ordered stacked areas; genus response curves); host characteristics along G1-G3 and H = (G1 - G3)/sqrt(2)
#  V6 constrained ordination (RDA) triplots, RDA axes vs G1-G3, variance partitioning by covariate block
suppressMessages({library(ggplot2); library(ggrepel); library(patchwork); library(mgcv); library(vegan); library(zCompositions)})
source("reanalysis/00_covars.R")
set.seed(2032)
od <- "paper-v8/figures/explore"; dir.create(od, recursive = TRUE, showWarnings = FALSE)
core <- readRDS("audit/out/02_core.rds"); d <- readRDS("reanalysis/out/01_dat.rds"); ax <- readRDS("reanalysis/out/02d_axes.rds")
tv <- readRDS("reanalysis/out/05_timing_vars.rds"); h <- readRDS("reanalysis/out/03_history.rds"); di <- readRDS("reanalysis/out/09_diet.rds")
gmap <- read.csv("reanalysis/out/00_genus_map.csv")
stopifnot(identical(tv$mic, d$mic), identical(h$mic, d$mic))
cv <- mkcov(d); S <- ax$S; n <- nrow(S)
dd <- data.frame(S, cv, log_raw = d$log_raw, tv[, -1], prudent = di$DI$prudent)
th <- theme_minimal(base_size = 10) + theme(panel.grid.minor = element_blank(), plot.title = element_text(face = "bold", size = 10),
        panel.grid.major = element_line(colour = "#e6e6e6", linewidth = .3), text = element_text(colour = "#191919"), legend.position = "bottom")
glab <- c(G1 = "G1 transit (+ slow, Oscillospirales)", G2 = "G2 (+ Prevotella)", G3 = "G3 (+ Bacteroides dominance)")
planes <- list(c("G1", "G3"), c("G2", "G3"), c("G1", "G2"))
# radius 1 = standard-error ellipse (~39% joint coverage): 95% ellipses hid the vectors
ell <- function(B, r = 1) { m <- colMeans(B); E <- eigen(cov(B)); t <- seq(0, 2 * pi, length.out = 60); 
  P <- cbind(cos(t), sin(t)) %*% diag(r * sqrt(pmax(E$values, 0))) %*% t(E$vectors); data.frame(x = P[, 1] + m[1], y = P[, 2] + m[2]) }

## joint estimates for a set of terms on G1-G3 with bootstrap draws (same rows for the three outcomes)
joint <- function(f, data, terms, B = 300) {
  fit <- function(D) sapply(c("G1", "G2", "G3"), function(y) coef(lm(update(f, paste(y, "~ .")), data = D))[terms])
  est <- fit(data); bt <- replicate(B, fit(data[sample(nrow(data), replace = TRUE), ]), simplify = FALSE)
  list(est = est, boot = bt) }
draws <- function(J, term, a, b) t(sapply(J$boot, function(m) m[term, c(a, b)]))

## ---- V1 trajectories ----------------------------------------------------------------------------------
base <- ~ age10 + sex + educ + bmi_cat + smoking + diet + nrec2
sets <- list(
  list(name = "Time since last infection (EHR)", f = update(base, ~ . + inf_win), data = dd,
       terms = paste0("inf_win", c("0-3m", "3-6m", "6-12m", "1-2y", "2-5y")), lab = c("0-3 m", "3-6 m", "6-12 m", "1-2 y", "2-5 y"), ref = "no episode in 5 y"),
  list(name = "Infections in 5 y (no abx 3 m)", f = update(base, ~ . + inf_5y_cat), data = dd[dd$abx %in% "none", ],
       terms = paste0("inf_5y_cat", c("1", "2-3", "4+")), lab = c("1", "2-3", "4+"), ref = "none"),
  list(name = "Smoking: years since quitting", f = ~ age10 + sex + educ + bmi_cat + diet + alcohol + nrec2 + smk_t, data = dd,
       terms = paste0("smk_t", c("current", "quit<10y", "quit10-20y", "quit20-30y", "quit30y+")), lab = c("current", "quit <10 y", "10-20 y", "20-30 y", "30+ y"), ref = "never"))
traj <- lapply(sets, function(s) { dat <- s$data[complete.cases(s$data[, c(all.vars(s$f), "G1", "G2", "G3")]), ]; c(s, J = list(joint(s$f, dat, s$terms))) })
tplot <- function(s, a, b, tag) {
  pts <- data.frame(lab = c(s$ref, s$lab), x = c(0, s$J$est[s$terms, a]), y = c(0, s$J$est[s$terms, b]), ord = 0:length(s$terms))
  el <- do.call(rbind, lapply(seq_along(s$terms), function(i) cbind(ell(draws(s$J, s$terms[i], a, b)), g = i)))
  path <- pts[c(2:nrow(pts), 1), ]                                   # most recent -> oldest -> back to reference
  ggplot() + geom_hline(yintercept = 0, colour = "#d0d0d0", linewidth = .3) + geom_vline(xintercept = 0, colour = "#d0d0d0", linewidth = .3) +
    geom_polygon(data = el, aes(x, y, group = g), fill = "#257de0", alpha = .08, colour = "#84b9f3", linewidth = .25) +
    geom_path(data = path, aes(x, y), colour = "#1757ac", linewidth = .6, arrow = arrow(length = unit(1.8, "mm"), type = "closed")) +
    geom_point(data = pts, aes(x, y), colour = "#1757ac", size = 2.2) + geom_point(data = pts[1, ], aes(x, y), shape = 21, fill = "white", colour = "#191919", size = 2.6) +
    geom_text_repel(data = pts, aes(x, y, label = lab), size = 2.8, colour = "#191919", seed = 3, box.padding = .3) +
    coord_equal() + labs(title = tag, x = paste("Δ", glab[a], "(SD)"), y = paste("Δ", glab[b], "(SD)")) + th }
v1 <- lapply(seq_along(traj), function(i) tplot(traj[[i]], "G1", "G3", paste0(LETTERS[i], "  ", traj[[i]]$name))) |>
  c(lapply(seq_along(traj), function(i) tplot(traj[[i]], "G2", "G3", paste0(LETTERS[i + 3], "  as ", LETTERS[i], ", G2 × G3"))))
fig <- wrap_plots(v1, nrow = 2) + plot_annotation(caption = "Adjusted mean position relative to the reference group (open circle), adjusted for age, sex, education, BMI category, smoking (not in C/F), diet and healthcare-contact intensity.\nArrows follow time since exposure from most recent to oldest and back to the reference. Shaded: standard-error ellipses (radius 1 SE, 300 bootstrap resamples; a 95% region is 2.45 times wider).",
  theme = theme(plot.caption = element_text(size = 8.5, hjust = 0, colour = "#444444")))
ggsave(file.path(od, "V1_trajectories.png"), fig, width = 16, height = 10.5, dpi = 200, bg = "white")
saveRDS(lapply(traj, function(s) list(name = s$name, terms = s$terms, lab = s$lab, ref = s$ref, est = s$J$est)), "reanalysis/out/12_trajectories.rds")
cat("V1 done\n")

## ---- V2 adjusted effect vectors (model C) -------------------------------------------------------------------
fC <- ~ log_raw + dna_log + age10 + sex + educ + bmi_cat + smoking + alcohol + pa_mets + diet + digestive + hypertension + diabetes + hyperchol + cvd + cancer +
  autoimm + respir + abx + ppi + laxative + probiotic + bristol + fit   # dna_log, fit: REDCap 2026-12
dC <- dd[complete.cases(dd[, c(all.vars(fC), "G1")]), ]
tm <- c(`abx<=1m` = "Antibiotics ≤1 m", `abx1-3m` = "Antibiotics 1-3 m", laxative = "Laxative", ppi = "Acid suppressant", bmi_catobese = "Obese",
        smokingcurrent = "Current smoker", diet = "Diet score +1 SD", bristol = "Bristol +1 type", sexMale = "Male", age10 = "Age +10 y",
        hypertension = "Hypertension", diabetes = "Diabetes", digestive = "Digestive disease", respir = "Respiratory disease", alcoholnever = "Never drinker")
mmC <- colnames(model.matrix(fC, dC)); tm <- tm[names(tm) %in% mmC]
JC <- joint(fC, dC, names(tm))
vplot <- function(a, b, tag) {
  v <- data.frame(term = names(tm), lab = tm, x = JC$est[names(tm), a], y = JC$est[names(tm), b])
  el <- do.call(rbind, lapply(names(tm), function(t) cbind(ell(draws(JC, t, a, b)), term = t)))
  ggplot() + geom_hline(yintercept = 0, colour = "#d0d0d0", linewidth = .3) + geom_vline(xintercept = 0, colour = "#d0d0d0", linewidth = .3) +
    geom_polygon(data = el, aes(x, y, group = term), fill = "#f47230", alpha = .10, colour = "#f6a77d", linewidth = .25) +
    geom_segment(data = v, aes(0, 0, xend = x, yend = y), colour = "#d45a1a", linewidth = .55, arrow = arrow(length = unit(1.6, "mm"))) +
    geom_text_repel(data = v, aes(x, y, label = lab), size = 2.8, colour = "#191919", seed = 4, box.padding = .35, max.overlaps = 30) +
    coord_equal() + labs(title = tag, x = paste("Δ", glab[a], "(SD)"), y = paste("Δ", glab[b], "(SD)")) + th }
fig <- (vplot("G1", "G3", "A  G1 × G3") | vplot("G2", "G3", "B  G2 × G3") | vplot("G1", "G2", "C  G1 × G2")) +
  plot_annotation(caption = "Mutually adjusted effects (model C: all host, lifestyle, disease, medication and stool-form covariates) on the three gradients, in SD units; arrows comparable in length.\nShaded: standard-error ellipses (radius 1 SE, 300 bootstrap resamples; a 95% region is 2.45 times wider).",
                  theme = theme(plot.caption = element_text(size = 8.5, hjust = 0, colour = "#444444")))
ggsave(file.path(od, "V2_effect_vectors.png"), fig, width = 17, height = 6.8, dpi = 200, bg = "white")
cat("V2 done\n")

## ---- V3 exposure surfaces --------------------------------------------------------------------------------
ex <- list(`Antibiotics (3 m)` = as.integer(cv$abx != "none"), `Infection episode ≤1 y` = as.integer(dd$inf_win %in% c("0-3m", "3-6m", "6-12m")),
           `Acid suppressant` = cv$ppi, Laxative = cv$laxative, Obese = as.integer(cv$bmi_cat == "obese"), `Current smoker` = as.integer(cv$smoking == "current"),
           Hypertension = cv$hypertension, Diabetes = cv$diabetes, `Digestive disease` = cv$digestive,
           `Bristol type` = cv$bristol, `Diet score (stool q.)` = cv$diet, `Prudent diet (FFQ)` = dd$prudent)
DIV <- c("#1757ac", "#6aabf1", "#e9e9e9", "#f08a8b", "#c42a2b")
surf <- function(a, b) {
  gr <- expand.grid(x = seq(-2.8, 2.8, length.out = 70), y = seq(-2.8, 2.8, length.out = 70))
  far <- exclude.too.far(gr$x, gr$y, S[, a], S[, b], dist = .06)
  do.call(rbind, lapply(names(ex), function(nm) { y <- ex[[nm]]; ok <- !is.na(y); bin <- all(y[ok] %in% 0:1)
    D0 <- data.frame(y = y[ok], x = S[ok, a], z = S[ok, b])   # plain columns so predict() can find them
    m <- gam(y ~ s(x, z, k = 30), data = D0, family = if (bin) binomial() else gaussian(), method = "REML")
    p <- as.numeric(predict(m, newdata = data.frame(x = gr$x, z = gr$y), type = "response"))
    ref <- mean(y[ok]); rel <- if (bin) p / ref else (p - ref) / sd(y[ok])           # relative prevalence, or SD difference for numeric
    data.frame(gr, var = nm, val = ifelse(far, NA, if (bin) log2(rel) else rel), bin = bin) })) }
splot <- function(a, b, file) {
  D <- surf(a, b); D$var <- factor(D$var, levels = names(ex))
  pts <- data.frame(x = S[, a], y = S[, b])
  p <- ggplot(D, aes(x, y)) + geom_raster(aes(fill = pmax(pmin(val, 1), -1))) +
    geom_point(data = pts, aes(x, y), inherit.aes = FALSE, size = .15, colour = "#191919", alpha = .12) + facet_wrap(~ var, ncol = 4) +
    scale_fill_gradientn(colours = DIV, limits = c(-1, 1), na.value = "white",
                         name = "binary: log2(local prevalence / overall)    numeric: local mean − overall (SD)", breaks = c(-1, -.5, 0, .5, 1)) +
    coord_equal(xlim = c(-2.8, 2.8), ylim = c(-2.8, 2.8)) + labs(x = glab[a], y = glab[b], title = paste("Exposure surfaces over the", a, "×", b, "plane (GAM smooths; colour clipped at ±1)")) +
    th + theme(legend.key.width = unit(1.6, "cm"), strip.text = element_text(face = "bold"))
  ggsave(file.path(od, file), p, width = 13, height = 10.5, dpi = 200, bg = "white") }
splot("G1", "G3", "V3_surfaces_G1xG3.png"); splot("G2", "G3", "V3_surfaces_G2xG3.png"); splot("G1", "G2", "V3_surfaces_G1xG2.png")
cat("V3 done\n")

## ---- V4 composition along the gradients ------------------------------------------------------------------
rel <- core$otu / rowSums(core$otu); Gr <- t(rowsum(t(rel), gmap$Genus[match(colnames(rel), gmap$species)]))
# genera that change most along any gradient (top vs bottom decile, mean >= 0.5%), not the most abundant: those are stable and hide the change
dec <- sapply(c("G1", "G2", "G3"), function(g) { q <- quantile(S[, g], c(.1, .9)); abs(colMeans(Gr[S[, g] >= q[2], ]) - colMeans(Gr[S[, g] <= q[1], ])) })
top <- names(sort(apply(dec[colMeans(Gr) >= .005, ], 1, max), decreasing = TRUE))[1:8]
cols7 <- c("#257de0", "#f47230", "#00b894", "#f2a600", "#ee7fac", "#008a17", "#6a4ce2", "#ec4647")
roll <- function(v, w = 75) as.numeric(stats::filter(v, rep(1 / w, w), sides = 2))
comp <- do.call(rbind, lapply(c("G1", "G2", "G3"), function(g) { o <- order(S[, g]); M <- cbind(Gr[o, top], Other = 1 - rowSums(Gr[o, top]))
  do.call(rbind, lapply(colnames(M), function(k) data.frame(gradient = glab[g], pos = seq_len(n) / n * 100, genus = k, ab = roll(M[, k])))) }))
comp$genus <- factor(comp$genus, levels = c("Other", top))   # Other stacked on top, out of the way
p4a <- ggplot(comp[!is.na(comp$ab), ], aes(pos, 100 * ab, fill = genus)) + geom_area(colour = "white", linewidth = .15) + facet_wrap(~ gradient, ncol = 3) +
  scale_fill_manual(values = c(Other = "#e6e6e6", setNames(cols7, top)), breaks = c(top, "Other"), name = NULL) + labs(title = "A  Genus composition along each gradient (8 genera changing most; participants ordered by score; running mean of 75)",
  x = "participant percentile along the gradient (low → high)", y = "relative abundance (%)") + th + guides(fill = guide_legend(nrow = 1, override.aes = list(colour = NA)))
Z <- cmultRepl(Gr[, colMeans(Gr > 0) >= .5 & colMeans(Gr) >= 1e-4], method = "CZM", output = "p-counts", z.warning = 1, suppress.print = TRUE)
Gc <- log(Z) - rowMeans(log(Z))
key <- intersect(c("Bacteroides", "Prevotella", "Bifidobacterium", "Faecalibacterium", "Akkermansia", "Streptococcus", "Methanobrevibacter", "CAG-269", "CAG-83", "Alistipes"), colnames(Gc))
rc <- do.call(rbind, lapply(key, function(k) do.call(rbind, lapply(c("G1", "G2", "G3"), function(g) { m <- gam(y ~ s(x, k = 6), data = data.frame(y = Gc[, k], x = S[, g]))
  xs <- seq(quantile(S[, g], .01), quantile(S[, g], .99), length.out = 60); pr <- predict(m, newdata = data.frame(x = xs), se.fit = TRUE)
  data.frame(genus = k, gradient = g, x = xs, fit = pr$fit, lo = pr$fit - 1.96 * pr$se.fit, hi = pr$fit + 1.96 * pr$se.fit) }))))
rc$genus <- factor(rc$genus, levels = key)
p4b <- ggplot(rc, aes(x, fit)) + geom_ribbon(aes(ymin = lo, ymax = hi), fill = "#84b9f3", alpha = .4) + geom_line(colour = "#1757ac", linewidth = .6) +
  facet_grid(genus ~ gradient, scales = "free_y") + labs(title = "B  Genus response curves (CLR, GAM smooth, 95% CI; 1st-99th percentile of the gradient)", x = "gradient score (SD)", y = "genus CLR") +
  th + theme(strip.text.y = element_text(angle = 0, face = "italic"))
ggsave(file.path(od, "V4a_composition_along_gradients.png"), p4a, width = 15, height = 5.2, dpi = 200, bg = "white")
ggsave(file.path(od, "V4b_genus_response_curves.png"), p4b, width = 10, height = 14, dpi = 200, bg = "white")
## V4c/V4d host characteristics along each gradient and along the diagonal H = (G1 - G3)/sqrt(2), which collects the lifestyle signal
## (RDA1 ~ G3 - G1). GAM smooths with 95% CI; binary variables on the % scale (logistic GAM), numeric as means.
Hd <- (S[, "G1"] - S[, "G3"]) / sqrt(2)
SS <- cbind(S, H = Hd); clab <- c(G1 = "G1", G2 = "G2", G3 = "G3", H = "H = (G1 − G3)/√2")
hv <- list(`Shannon diversity` = ax$mk$shannon, `Richness (species)` = ax$mk$richness, `Bristol type` = cv$bristol, BMI = cv$bmi, `Age (y)` = cv$age10 * 10,
  `Diet score (stool q., SD)` = cv$diet, `Prudent diet (FFQ, SD)` = dd$prudent, `Physical activity (METs)` = cv$pa_mets,
  `Male %` = as.integer(cv$sex == levels(cv$sex)[2]), `University %` = as.integer(cv$educ == "university"), `Obese %` = as.integer(cv$bmi_cat == "obese"),
  `Current smoker %` = as.integer(cv$smoking == "current"), `Antibiotics 3 m %` = as.integer(cv$abx != "none"),
  `Infection ≤1 y (EHR) %` = as.integer(!is.na(h$inf_last_yrs) & h$inf_last_yrs <= 1), `Acid suppressant %` = as.integer(cv$ppi == 1),
  `Laxative %` = as.integer(cv$laxative == 1), `Hypertension %` = as.integer(cv$hypertension == 1), `Diabetes %` = as.integer(cv$diabetes == 1),
  `Digestive disease %` = as.integer(cv$digestive == 1))
hc <- do.call(rbind, lapply(names(hv), function(v) do.call(rbind, lapply(colnames(SS), function(g) { y <- hv[[v]]; ok <- !is.na(y); bin <- all(y[ok] %in% 0:1)
  m <- gam(y ~ s(x, k = 6), data = data.frame(y = y[ok], x = SS[ok, g]), family = if (bin) binomial() else gaussian(), method = "REML")
  xs <- seq(quantile(SS[, g], .01), quantile(SS[, g], .99), length.out = 60); pr <- predict(m, newdata = data.frame(x = xs), se.fit = TRUE)
  tr <- if (bin) function(z) 100 * plogis(z) else identity
  data.frame(var = v, gradient = clab[g], x = xs, fit = tr(pr$fit), lo = tr(pr$fit - 1.96 * pr$se.fit), hi = tr(pr$fit + 1.96 * pr$se.fit),
             ref = if (bin) 100 * mean(y[ok]) else mean(y[ok]), bin = bin) }))))
hc$var <- factor(hc$var, levels = names(hv)); hc$gradient <- factor(hc$gradient, levels = clab)
rho <- sapply(colnames(SS), function(g) sapply(hv, function(y) cor(y, SS[, g], method = "spearman", use = "complete.obs")))
rl <- data.frame(var = factor(rep(names(hv), 4), levels = names(hv)), gradient = factor(rep(clab, each = length(hv)), levels = clab), r = as.vector(rho))
hplot <- function(D, title) { R <- rl[rl$var %in% unique(D$var), ]
  ggplot(D, aes(x, fit)) + geom_hline(aes(yintercept = ref), colour = "#9c9c9c", linewidth = .3, linetype = 2) +
    geom_ribbon(aes(ymin = lo, ymax = hi, fill = gradient), alpha = .25) + geom_line(aes(colour = gradient), linewidth = .6) +
    geom_text(data = R, aes(x = Inf, y = Inf, label = sprintf("ρ %.2f", r)), hjust = 1.1, vjust = 1.4, size = 2.7, colour = "#444444", inherit.aes = FALSE) +
    facet_grid(var ~ gradient, scales = "free_y", switch = "y") +
    scale_colour_manual(values = c("#1757ac", "#d45a1a", "#008a17", "#6a4ce2"), guide = "none") + scale_fill_manual(values = c("#84b9f3", "#f6a77d", "#7fd08b", "#b7a8f2"), guide = "none") +
    labs(title = title, x = "score (SD)", y = NULL) + th + theme(strip.text.y.left = element_text(angle = 0, hjust = 1), strip.placement = "outside", strip.text.x = element_text(face = "bold")) }
p4c <- hplot(hc[!hc$bin, ], "C  Diversity and numeric host characteristics along the gradients (GAM, 95% CI; dashed = overall mean; ρ = Spearman)")
p4d <- hplot(hc[hc$bin, ], "D  Prevalence (%) of binary characteristics along the gradients (logistic GAM, 95% CI; dashed = overall %; ρ = Spearman)")
ggsave(file.path(od, "V4c_host_numeric_along_gradients.png"), p4c, width = 12, height = 11, dpi = 200, bg = "white")
ggsave(file.path(od, "V4d_host_binary_along_gradients.png"), p4d, width = 12, height = 14.5, dpi = 200, bg = "white")
write.csv(data.frame(variable = names(hv), round(rho, 3)), "reanalysis/out/12_host_rho.csv", row.names = FALSE)
cat("V4 done\n")

## ---- V6 constrained ordination (RDA) ------------------------------------------------------------------------
fR <- ~ age10 + sex + educ + bmi_cat + smoking + alcohol + pa_mets + diet + digestive + hypertension + diabetes + hyperchol + cvd + cancer + autoimm +
  respir + abx + ppi + laxative + probiotic + bristol + fit
# genus CLR (as in V4b): readable labels; species MGYG/CAG names were uninterpretable in the triplot
ok <- complete.cases(dd[, all.vars(fR)]); Xc <- scale(Gc[ok, ], scale = FALSE); E <- dd[ok, ]
r <- rda(Xc ~ ., data = model.frame(fR, E), scale = FALSE)
cat("RDA constrained proportion:", round(r$CCA$tot.chi / r$tot.chi, 4), "\n")
ev <- r$CCA$eig / r$tot.chi
plab <- c(bristol = "Bristol type", sexMale = "Male", age10 = "Age", diet = "Diet score", bmi_catobese = "Obese", bmi_catoverweight = "Overweight",
  smokingcurrent = "Current smoker", smokingformer = "Former smoker", ppi = "Acid suppressant", laxative = "Laxative", probiotic = "Probiotic",
  `abx<=1m` = "Antibiotics ≤1 m", `abx1-3m` = "Antibiotics 1-3 m", digestive = "Digestive disease", hypertension = "Hypertension", diabetes = "Diabetes",
  educuniversity = "University", educsecondary = "Secondary educ.", alcoholnever = "Never drinker", alcoholhigh = "High alcohol", alcoholformer = "Former drinker", pa_mets = "Physical activity",
  respir = "Respiratory disease", autoimm = "Autoimmune", cvd = "CVD", cancer = "Cancer", hyperchol = "Hypercholesterolaemia")
st <- scores(r, display = c("lc", "bp", "species"), choices = 1:3, scaling = 2)
sites <- as.data.frame(scores(r, display = "lc", choices = 1:3, scaling = 2)); bp <- as.data.frame(st$biplot); spp <- as.data.frame(st$species)
# wa scores = projection of the data on the RDA axes (lc scores are fitted values, bounded by the covariates' R2)
cor_rg <- cor(scores(r, display = "wa", choices = 1:4, scaling = 2), S[ok, ]); print(round(cor_rg, 2))
tri <- function(a, b, tag) {
  mult <- max(abs(sites[, c(a, b)])) / max(abs(bp[, c(a, b)])) * .9
  bpp <- bp[order(-(bp[[a]]^2 + bp[[b]]^2)), ][1:12, ]; bpp$lab <- ifelse(rownames(bpp) %in% names(plab), plab[rownames(bpp)], rownames(bpp))
  sp <- spp[order(-(spp[[a]]^2 + spp[[b]]^2)), ][1:10, ]; sm <- max(abs(sites[, c(a, b)])) / max(abs(sp[, c(a, b)])) * .8
  sp$lab <- rownames(sp)
  ggplot() + geom_point(data = sites, aes(.data[[a]], .data[[b]]), colour = "#bdbdbd", size = .4, alpha = .4) +
    geom_segment(data = sp, aes(0, 0, xend = .data[[a]] * sm, yend = .data[[b]] * sm), colour = "#257de0", linewidth = .4, arrow = arrow(length = unit(1.4, "mm"))) +
    geom_text_repel(data = sp, aes(.data[[a]] * sm, .data[[b]] * sm, label = lab), size = 2.5, fontface = "italic", colour = "#191919", seed = 5, max.overlaps = 30) +
    geom_segment(data = bpp, aes(0, 0, xend = .data[[a]] * mult, yend = .data[[b]] * mult), colour = "#d45a1a", linewidth = .6, arrow = arrow(length = unit(1.6, "mm"))) +
    geom_text_repel(data = bpp, aes(.data[[a]] * mult, .data[[b]] * mult, label = lab), size = 2.7, fontface = "bold", colour = "#191919", seed = 6, max.overlaps = 30) +
    labs(title = tag, x = sprintf("%s (%.2f%% of total variance)", a, 100 * ev[a]), y = sprintf("%s (%.2f%% of total variance)", b, 100 * ev[b])) + coord_equal() + th }
hm <- data.frame(expand.grid(rda = rownames(cor_rg), g = colnames(cor_rg)), r = as.vector(cor_rg))
p6c <- ggplot(hm, aes(g, rda, fill = r)) + geom_tile(colour = "white", linewidth = 1.5) + geom_text(aes(label = sprintf("%.2f", r), colour = I(ifelse(abs(r) > .5, "white", "#191919"))), size = 3.2) +
  scale_fill_gradientn(colours = DIV, limits = c(-1, 1), guide = "none") + scale_y_discrete(limits = rev) + labs(title = "C  RDA axes vs gradients (r)", x = NULL, y = NULL) +
  th + theme(panel.grid.major = element_blank())
fig <- (tri("RDA1", "RDA2", "A  RDA1 × RDA2") | tri("RDA1", "RDA3", "B  RDA1 × RDA3") | p6c) + plot_layout(widths = c(1, 1, .45)) +
  plot_annotation(caption = sprintf("Redundancy analysis of the genus CLR constrained by the model-C covariates (n = %d); host characteristics explain %.1f%% of total genus CLR variance (panel C: r of the data projected on each RDA axis with G1-G3).\nOrange: covariates (biplot scores); blue: 10 genera with the largest scores in the plane; grey: participants (linear-combination scores). Scaling 2.", sum(ok), 100 * r$CCA$tot.chi / r$tot.chi),
                  theme = theme(plot.caption = element_text(size = 8.5, hjust = 0, colour = "#444444")))
ggsave(file.path(od, "V6a_RDA_triplots.png"), fig, width = 18, height = 7, dpi = 200, bg = "white")
# variance partitioning of the whole CLR by four covariate blocks (adjusted R2)
blk <- list(Lifestyle = c("smoking", "alcohol", "pa_mets", "diet", "bmi_cat"), Medication = c("abx", "ppi", "laxative", "probiotic"),
            Disease = c("digestive", "hypertension", "diabetes", "hyperchol", "cvd", "cancer", "autoimm", "respir"), `Stool form` = c("bristol", "fit"))
mfb <- lapply(blk, function(v) model.matrix(reformulate(v), E)[, -1, drop = FALSE])
vp <- varpart(Xc, mfb[[1]], mfb[[2]], mfb[[3]], mfb[[4]])
png(file.path(od, "V6b_variance_partitioning.png"), width = 1600, height = 1300, res = 200)
plot(vp, Xnames = names(blk), bg = c("#257de0", "#f47230", "#00b894", "#f2a600"), alpha = 60, digits = 3, cutoff = 0.0005)
title(sub = "Adjusted R² of the genus CLR (fractions < 0.0005 not shown); residual = unexplained", cex.sub = .8)
dev.off()
saveRDS(list(rda_prop = r$CCA$tot.chi / r$tot.chi, ev = ev, cor_rg = cor_rg, vp = vp$part), "reanalysis/out/12_rda.rds")
print(vp$part$indfract)
cat("V6 done\n")
