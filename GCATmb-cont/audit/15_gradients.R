# Explicable compositional gradients at genus level.
# Same compositional chain as the manuscript (genome-length-normalised
# relative abundances -> filter >0.1% in >=5% -> cmultRepl SQ -> CLR), but at
# genus level because named genera are interpretable and less sparse.
# Compared representations (all log-ratio based, i.e. Aitchison geometry):
#  a) PCA on CLR (= Aitchison PCA) and its varimax rotation (5 axes)
#  b) principal balances (Martin-Fernandez 2018; coda.base, constrained PCA-based)
#  c) greedy pairwise log-ratios explaining most CLR variance (Greenacre 2019)
#  d) RPCA scores (gemelli, rclr without imputation; audit/15b_rpca.py) if present
#  e) UMAP / t-SNE for visualisation only (+ HDBSCAN: does UMAP show islands?)
# then: covariate models and information about exposures, as in 13_scores.R.
suppressMessages({library(phyloseq); library(zCompositions); library(coda.base)
  library(uwot); library(Rtsne); library(dbscan); library(mclust)
  library(sandwich); library(lmtest); library(car)})
P <- "/mnt/nas-0/hydra/ubs/shared/projects/microbiome/GCATmb"
core <- readRDS("audit/out/02_core.rds"); otu <- core$otu; sd <- core$sd
cl <- factor(core$cl, labels = c("HD", "ID", "LD"))
tt <- as.data.frame(tax_table(readRDS(file.path(P, "1_preprocessing/6_post_kraken/GCAT_phyloseqobject_BEC_net.rds"))))
gen <- t(rowsum(t(otu), tt$Genus[match(colnames(otu), tt$Species)]))
rel <- gen / rowSums(gen)
G <- gen[, colMeans(rel > 0.001) >= 0.05]
cat("genera kept:", ncol(G), " share of abundance:", round(median(rowSums(G) / rowSums(gen)), 3),
    " zeros:", round(mean(G == 0), 3), "\n")
Z <- as.matrix(cmultRepl(G, output = "p-counts", method = "SQ", z.warning = 0.95, suppress.print = TRUE))
L <- log(Z); X <- L - rowMeans(L)                 # genus CLR
Xc <- scale(X, scale = FALSE); TV <- sum(Xc^2)    # total Aitchison variance (x n-1)
K <- 5
top <- function(w, n = 4) { o <- order(w); list(neg = colnames(X)[head(o, n)], pos = colnames(X)[rev(tail(o, n))]) }
n50 <- function(w) which(cumsum(sort(w^2, decreasing = TRUE)) / sum(w^2) >= .5)[1]  # genera for half the loading

## a) PCA + varimax -------------------------------------------------------------
pc <- prcomp(X)
pcv <- pc$sdev^2 / sum(pc$sdev^2)
Lpc <- pc$rotation[, 1:K] %*% diag(pc$sdev[1:K])
vm <- varimax(Lpc, normalize = TRUE)
Lrc <- unclass(vm$loadings)
RC <- scale(pc$x[, 1:K]) %*% vm$rotmat              # rotated (standardised) scores
# orient each rotated axis so that its largest loading is positive
sgn <- apply(Lrc, 2, function(w) sign(w[which.max(abs(w))])); Lrc <- sweep(Lrc, 2, sgn, "*"); RC <- sweep(RC, 2, sgn, "*")
rcv <- colSums(Lrc^2) / sum(pc$sdev^2)               # share of total variance per rotated axis
colnames(RC) <- paste0("RC", 1:K); PCs <- pc$x[, 1:K]; colnames(PCs) <- paste0("PC", 1:K)
axes <- list(
  PC = lapply(1:K, function(j) c(top(pc$rotation[, j]), var = pcv[j], n50 = n50(pc$rotation[, j]))),
  RC = lapply(1:K, function(j) c(top(Lrc[, j]), var = rcv[j], n50 = n50(Lrc[, j]))))

## b) principal balances ----------------------------------------------------------
B <- pb_basis(Z, method = "constrained")
PB <- coordinates(Z, B)[, 1:K]; colnames(PB) <- paste0("PB", 1:K)
pbv <- apply(coordinates(Z, B), 2, var) / sum(apply(X, 2, var))
axes$PB <- lapply(1:K, function(j) { b <- B[, j]
  list(num = colnames(X)[b > 0], den = colnames(X)[b < 0], var = pbv[j], n50 = sum(b != 0)) })

## c) greedy pairwise log-ratios (Greenacre criterion: variance of all CLR explained) ---
# candidate v = x_i - x_j; explained = ||Xr' v||^2 / ||v_res||^2, with Xr the CLR
# residualised on the ratios already chosen (vectorised over all pairs).
Gm <- crossprod(Xc); D <- ncol(Xc); ij <- which(upper.tri(Gm), arr.ind = TRUE)
Xr <- Xc; Q <- NULL; sel <- NULL; cum <- c()
for (s in 1:K) {
  H <- crossprod(Xr, Xc)                              # D x D, column i = Xr' x_i
  num <- colSums((H[, ij[, 1]] - H[, ij[, 2]])^2)
  den <- Gm[ij] * -2 + diag(Gm)[ij[, 1]] + diag(Gm)[ij[, 2]]
  if (!is.null(Q)) { A <- crossprod(Q, Xc); den <- den - colSums((A[, ij[, 1], drop = FALSE] - A[, ij[, 2], drop = FALSE])^2) }
  crit <- num / den; crit[den < 1e-8 * max(den)] <- 0   # ratios already spanned: residual ~0
  b <- which.max(crit); sel <- rbind(sel, ij[b, ])
  v <- Xc[, ij[b, 1]] - Xc[, ij[b, 2]]
  if (!is.null(Q)) v <- v - Q %*% crossprod(Q, v)
  q <- v / sqrt(sum(v^2)); Q <- cbind(Q, q)
  Xr <- Xc - Q %*% crossprod(Q, Xc); cum[s] <- 1 - sum(Xr^2) / TV
}
LR <- sapply(1:K, function(s) L[, sel[s, 1]] - L[, sel[s, 2]])
lrn <- sapply(1:K, function(s) paste0("log(", colnames(X)[sel[s, 1]], "/", colnames(X)[sel[s, 2]], ")"))
colnames(LR) <- paste0("LR", 1:K)
axes$LR <- lapply(1:K, function(s) list(name = lrn[s], cumvar = cum[s]))
cumvar <- data.frame(k = 1:K, PCA = cumsum(pcv[1:K]), Balances = cumsum(pbv[1:K]), LogRatios = cum)
print(cumvar, digits = 3)

## d) RPCA (python, optional) -----------------------------------------------------
RP <- NULL
if (file.exists("audit/out/15b_rpca_samples.tsv")) {
  RP <- as.matrix(read.delim("audit/out/15b_rpca_samples.tsv", row.names = 1, check.names = FALSE)[rownames(X), ])
  colnames(RP) <- paste0("RPCA", seq_len(ncol(RP)))
}

## e) UMAP / t-SNE -------------------------------------------------------------------
set.seed(42)
um <- lapply(c(15, 50, 200), function(nn) umap(X, n_neighbors = nn, min_dist = 0.1, metric = "euclidean", n_threads = 4, seed = 42))
names(um) <- c("nn15", "nn50", "nn200")
ts <- Rtsne(X, perplexity = 30, pca = TRUE, initial_dims = 50, check_duplicates = FALSE, num_threads = 4)$Y
hd <- hdbscan(um$nn15, minPts = 25)
hdb <- list(n_clusters = length(setdiff(unique(hd$cluster), 0)), noise = mean(hd$cluster == 0),
            sizes = table(hd$cluster), ari = adjustedRandIndex(hd$cluster, cl))
km_umap <- kmeans(um$nn15, 3, nstart = 25)$cluster
hdb$ari_kmeans_umap <- adjustedRandIndex(km_umap, cl)
print(hdb)

## covariate models (same design as 13_scores.R) -----------------------------------
d <- data.frame(Age10 = sd$Age / 10, Sex = relevel(factor(sd$Sex), "Female"),
  BMI = relevel(factor(sd$bmi), "Normal / Underweight"),
  Education = relevel(factor(as.character(sd$Studies)), "Without / Primary studies"),
  CVD = factor(sd$Cardiobascular_disease_rv24), Digestive = factor(sd$Digestive_disease_rv24),
  Hypertension = factor(sd$HTA_rv24),
  PhysAct_SD = sd$phyA_mets_week_rv / sd(sd$phyA_mets_week_rv, na.rm = TRUE),
  Smoking = relevel(factor(sd$smoking_habit_rv), "non smoker"),
  Diet_SD = sd$diet_score_weighted / sd(sd$diet_score_weighted, na.rm = TRUE),
  Medication = relevel(factor(as.character(sd$med_category)), "No medication"))
covs <- names(d)
sets <- list(`PC1-5` = PCs, `Varimax RC1-5` = RC, `Balances PB1-5` = PB, `Log-ratios LR1-5` = LR)
if (!is.null(RP)) sets$`RPCA 1-3` = RP
allS <- do.call(cbind, sets)
fit_scores <- function(S) {
  co <- list(); gl <- list(); r2 <- c()
  for (s in colnames(S)) {
    m <- lm(y ~ ., cbind(y = as.numeric(scale(S[, s])), d))
    ct <- coeftest(m, vcov = vcovHC(m, "HC3")); ci <- coefci(m, vcov = vcovHC(m, "HC3"))
    co[[s]] <- data.frame(score = s, term = rownames(ct)[-1], beta = ct[-1, 1], lo = ci[-1, 1], hi = ci[-1, 2], p = ct[-1, 4])
    a <- Anova(m, type = 2, white.adjust = "hc3"); ss <- Anova(m, type = 2)
    gl[[s]] <- data.frame(score = s, covariate = covs, p = a[covs, "Pr(>F)"],
      partialR2 = ss[covs, "Sum Sq"] / (ss[covs, "Sum Sq"] + ss["Residuals", "Sum Sq"]))
    r2[s] <- summary(m)$r.squared
  }
  co <- do.call(rbind, co); co$fdr <- p.adjust(co$p, "BH")
  gl <- do.call(rbind, gl); gl$fdr <- p.adjust(gl$p, "BH")
  list(coefs = co, glob = gl, r2 = r2)
}
fits <- lapply(sets, fit_scores)
# information about exposures: AIC gain over age+sex, per representation (5 df each)
D <- data.frame(d, cl = cl)
expo <- list(`Current smoker` = D$Smoking == "smoker", Antibiotics = D$Medication == "Antibiotics",
  `Digestive disease` = D$Digestive == "Yes", Hypertension = D$Hypertension == "Yes",
  Obesity = D$BMI == "Obese", `University education` = D$Education == "University studies",
  `Diet score` = D$Diet_SD, Age = D$Age10)
reps <- c(list(Clusters = model.matrix(~cl)[, -1]), sets)
cmp <- do.call(rbind, lapply(names(expo), function(e) {
  y <- expo[[e]]; fam <- if (is.logical(y)) binomial() else gaussian()
  base <- if (e == "Age") D["Sex"] else D[c("Age10", "Sex")]
  m0 <- glm(y ~ ., fam, data = data.frame(y = y, base))
  do.call(rbind, lapply(names(reps), function(r) {
    m1 <- glm(y ~ ., fam, data = data.frame(y = y, base, reps[[r]]))
    data.frame(exposure = e, representation = r, df = ncol(as.matrix(reps[[r]])), dAIC = AIC(m0) - AIC(m1))
  }))
}))
print(reshape(cmp[, c("exposure", "representation", "dAIC")], idvar = "exposure", timevar = "representation", direction = "wide"), digits = 3)
# agreement between representations: canonical correlations PC1-5 vs others
cc <- sapply(sets[-1], function(S) round(cancor(PCs, S)$cor, 2))
print(cc)
fam <- tapply(tt$Family, tt$Genus, function(f) names(sort(table(f), decreasing = TRUE))[1])[colnames(X)]
saveRDS(list(genera = colnames(X), family = fam, Lrc = Lrc, rot = pc$rotation[, 1:K], B = B[, 1:K], axes = axes, cumvar = cumvar, pcv = pcv, rcv = rcv, pbv = pbv,
  scores = allS, um = um, ts = ts, hdb = hdb, fits = fits, cmp = cmp, cancor = cc, cl = cl,
  shannon = vegan::diversity(otu, "shannon")), "audit/out/15_gradients.rds")
# genus count table for RPCA (python)
write.table(t(G), ".tmp/alt/genus_counts_filtered.tsv", sep = "\t", quote = FALSE, col.names = NA)
cat("done\n")
