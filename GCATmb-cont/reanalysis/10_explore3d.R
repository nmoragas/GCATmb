# Phase G: the 3D gradient space as a map of people.
# (1) export scores + covariates for an interactive 3D view (paper-v8/interactive/)
# (2) evaluate "octants" (high/low on each of G1-G3 = 8 groups): sizes, reproducibility across split halves,
#     share of people near a cut, host information versus continuous gradients and v6 clusters, descriptive profiles.
suppressMessages({library(pROC); library(jsonlite)})
source("reanalysis/00_covars.R")
set.seed(2030)
core <- readRDS("audit/out/02_core.rds"); d <- readRDS("reanalysis/out/01_dat.rds"); ax <- readRDS("reanalysis/out/02d_axes.rds")
h <- readRDS("reanalysis/out/03_history.rds"); di <- readRDS("reanalysis/out/09_diet.rds"); cv <- mkcov(d)
S <- ax$S; n <- nrow(S); X <- scale(core$clr, scale = FALSE)

## 4th (exploratory) axis: the new axis of the k = 4 varimax solution
p4 <- prcomp(X, rank. = 4); v4 <- varimax(p4$rotation %*% diag(p4$sdev[1:4]))
S4 <- scale(p4$x %*% diag(1 / p4$sdev[1:4]) %*% v4$rotmat); i4 <- which.min(apply(abs(cor(S4, S)), 1, max))
G4 <- S4[, i4] * sign(cor(S4[, i4], ax$mk$Bifidobacterium, method = "spearman"))   # positive = Bifidobacterium-rich
cat("G4 max |r| with G1-G3:", round(max(abs(cor(G4, S))), 2), "\n")

## octants (median split; gradients have median ~0)
sgn <- function(M) sweep(M, 2, apply(M, 2, median)) > 0
oct_lab <- function(B) apply(B, 1, function(b) paste0("G1", ifelse(b[1], "+", "-"), " G2", ifelse(b[2], "+", "-"), " G3", ifelse(b[3], "+", "-")))
oct <- oct_lab(sgn(S)); print(table(oct))
near <- mean(apply(abs(sweep(S, 2, apply(S, 2, median))) < 0.25, 1, any))
cat("share within 0.25 SD of at least one cut:", round(near, 3), "\n")
# reproducibility: varimax loadings from each half applied to everyone; agreement of octants between halves
rot3 <- function(Xh) { p <- prcomp(Xh, rank. = 3); v <- varimax(p$rotation %*% diag(p$sdev[1:3])); list(W = p$rotation %*% diag(1 / p$sdev[1:3]) %*% v$rotmat) }
align <- function(Sh) { r <- cor(Sh, S); o <- apply(abs(r), 2, which.max); Sh <- Sh[, o]; sweep(Sh, 2, sign(diag(cor(Sh, S))), "*") }
rep_oct <- t(replicate(50, { a <- sample(n, n %/% 2)
  SA <- align(X %*% rot3(X[a, ])$W); SB <- align(X %*% rot3(X[-a, ])$W)
  c(score_r_min = min(diag(cor(SA, SB))), octant_agree = mean(oct_lab(sgn(SA)) == oct_lab(sgn(SB)))) }))
cat("split-half: min score correlation, octant agreement (median, range):\n"); print(apply(rep_oct, 2, quantile, c(.05, .5, .95)), digits = 3)

## host information: octants (7 df) vs continuous G1-G3 (3 df) vs v6 clusters (2 df), age/sex adjusted, 10 x 5-fold CV
D <- data.frame(age10 = cv$age10, sex = cv$sex, S, oct = factor(oct), cl = core$cl, diet = cv$diet, bristol = cv$bristol,
  obese = as.integer(cv$bmi_cat == "obese"), current_smk = as.integer(cv$smoking == "current"), abx3m = as.integer(cv$abx != "none"), ppi = cv$ppi,
  digestive = cv$digestive, hypertension = cv$hypertension, diabetes = cv$diabetes, university = as.integer(cv$educ == "university"))
outc <- c(diet = "gaussian", bristol = "gaussian", obese = "binomial", current_smk = "binomial", abx3m = "binomial", ppi = "binomial",
          digestive = "binomial", hypertension = "binomial", diabetes = "binomial", university = "binomial")
repsI <- list(gradients_3 = c("G1", "G2", "G3"), octants_8 = "oct", clusters_v6 = "cl")
info <- do.call(rbind, lapply(names(outc), function(y) { fam <- outc[[y]]; dat <- D[complete.cases(D[, c(y, "age10", "sex")]), ]
  folds <- replicate(10, sample(rep(1:5, length.out = nrow(dat))), simplify = FALSE)
  base <- glm(reformulate(c("age10", "sex"), y), family = fam, data = dat)
  do.call(rbind, lapply(names(repsI), function(r) { f <- reformulate(c("age10", "sex", repsI[[r]]), y); m <- glm(f, family = fam, data = dat)
    cvv <- sapply(folds, function(fo) { pr <- numeric(nrow(dat)); for (q in 1:5) pr[fo == q] <- predict(glm(f, family = fam, data = dat[fo != q, ]), dat[fo == q, ], type = "response")
      if (fam == "gaussian") 1 - sum((dat[[y]] - pr)^2) / sum((dat[[y]] - mean(dat[[y]]))^2) else as.numeric(auc(dat[[y]], pr, quiet = TRUE)) })
    data.frame(outcome = y, metric = ifelse(fam == "gaussian", "CV R2", "CV AUC"), representation = r, dAIC = AIC(base) - AIC(m), cv = mean(cvv)) })) }))
print(reshape(info[, c("outcome", "representation", "cv")], idvar = "outcome", timevar = "representation", direction = "wide"), digits = 3)
print(reshape(info[, c("outcome", "representation", "dAIC")], idvar = "outcome", timevar = "representation", direction = "wide"), digits = 3)

## descriptive octant profiles
inf1y <- as.integer(!is.na(h$inf_last_yrs) & h$inf_last_yrs <= 1)
P <- data.frame(n = 1, age = cv$age10 * 10, male = as.integer(cv$sex == levels(cv$sex)[2]), bristol = cv$bristol, laxative = cv$laxative,
  abx_3m = as.integer(cv$abx != "none"), infection_1y = inf1y, ppi = cv$ppi, obese = as.integer(cv$bmi_cat == "obese"),
  current_smoker = as.integer(cv$smoking == "current"), diet_score = cv$diet, prudent_diet = di$DI$prudent, hypertension = cv$hypertension,
  diabetes = cv$diabetes, digestive = cv$digestive, shannon = ax$mk$shannon, G4_bifido = G4)
prof <- aggregate(P[, -1], list(octant = oct), mean, na.rm = TRUE); prof$n <- as.vector(table(oct)[prof$octant])
write.csv(prof, "reanalysis/out/10_octant_profiles.csv", row.names = FALSE); print(prof, digits = 2)
write.csv(info, "reanalysis/out/10_octant_info.csv", row.names = FALSE)
saveRDS(list(oct = oct, rep_oct = rep_oct, near = near, info = info, prof = prof, G4 = G4), "reanalysis/out/10_explore3d.rds")

## k-means partitions (k = 3..6) on the 502-species CLR, for visual comparison with the continuous gradients
set.seed(31); km <- sapply(3:6, function(k) kmeans(X, k, nstart = 50, iter.max = 100)$cluster)
ari <- function(a, b) { t <- table(a, b); s2 <- function(x) sum(choose(x, 2)); e <- s2(rowSums(t)) * s2(colSums(t)) / choose(sum(t), 2)
  (s2(t) - e) / (0.5 * (s2(rowSums(t)) + s2(colSums(t))) - e) }
cat("ARI k-means k=3 vs v6 clusters:", round(ari(km[, 1], core$cl), 2), "\n")
# label groups by size (1 = largest) so colours follow a stable order
kml <- apply(km, 2, function(v) { o <- order(-table(v)); paste0("group ", match(v, as.integer(names(table(v))[o]))) })
colnames(kml) <- paste0("kmeans_k", 3:6)
cat("R2 of each gradient explained by k-means groups:\n"); print(round(sapply(1:4, function(j) sapply(1:3, function(g) summary(lm(S[, g] ~ factor(km[, j])))$r.squared)), 2))

## export for the interactive view
lvl <- function(x, l) as.character(factor(x, labels = l))
E <- data.frame(G1 = round(S[, 1], 3), G2 = round(S[, 2], 3), G3 = round(S[, 3], 3),
  octant = oct, kml, cluster_v6 = as.character(core$cl), sex = as.character(cv$sex), age = round(cv$age10 * 10, 1), bmi_cat = as.character(cv$bmi_cat),
  bristol = round(cv$bristol, 2), antibiotics = as.character(cv$abx), infection_last_years = round(h$inf_last_yrs, 2),
  acid_suppressant = lvl(cv$ppi, c("no", "yes")), laxative = lvl(cv$laxative, c("no", "yes")), smoking = as.character(cv$smoking),
  diet_score = round(cv$diet, 2), prudent_diet = round(di$DI$prudent, 2), hypertension = lvl(cv$hypertension, c("no", "yes")),
  diabetes = lvl(cv$diabetes, c("no", "yes")), digestive_disease = lvl(cv$digestive, c("no", "yes")),
  shannon = round(ax$mk$shannon, 2), log10_Prevotella_Bacteroides = round(ax$mk$log_Prev_Bact, 2), G4_Bifidobacterium = round(G4, 2))
dir.create("paper-v8/interactive", showWarnings = FALSE)
write_json(E, "reanalysis/out/10_points.json", dataframe = "columns", na = "null", digits = NA)
cat("plotly.js:", list.files(system.file("htmlwidgets/lib/plotlyjs", package = "plotly"), full.names = TRUE), "\n")
