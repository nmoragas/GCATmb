# Phase F: how many gradients? 2 vs 3 vs 4-5 on five criteria
#  (A) eigenvalue gaps with bootstrap (where is the largest gap after PC1?)
#  (B) split-half stability of varimax solutions k=2..6 (minimum-axis congruence; from 02c, extended to k=6)
#  (C) hierarchy ("bass-ackwards", Goldberg 2006): how axes at k+1 derive from axes at k
#  (D) robustness of each axis of k=4/5 to representation (residual, genus, prevalence filters)
#  (E) host information gained by each extra axis (model-C R2 of the new axis vs permutation null; CV over 10 host traits)
suppressMessages({library(zCompositions); library(pROC)})
source("reanalysis/00_covars.R")
set.seed(2027)
core <- readRDS("audit/out/02_core.rds"); d <- readRDS("reanalysis/out/01_dat.rds"); ax <- readRDS("reanalysis/out/02d_axes.rds")
X <- scale(core$clr, scale = FALSE); n <- nrow(X)
rot <- function(X, k) { p <- prcomp(X, rank. = k); L <- p$rotation[, 1:k, drop = FALSE] %*% diag(p$sdev[1:k], k)
  if (k == 1) return(list(S = scale(p$x[, 1, drop = FALSE]), L = L))
  v <- varimax(L); list(S = scale(p$x[, 1:k] %*% diag(1 / p$sdev[1:k]) %*% v$rotmat), L = unclass(v$loadings)) }
ks <- 1:6; sol <- lapply(ks, function(k) rot(X, k))
# label every axis by its best match to G1-G3 (or "new")
lab <- lapply(sol, function(s) { r <- cor(s$S, ax$S); apply(r, 1, function(v) { i <- which.max(abs(v)); if (abs(v[i]) > 0.8) colnames(ax$S)[i] else "new" }) })

## (A) eigen gaps
ev <- prcomp(X)$sdev^2
gap <- function(e) e[2:7] / e[3:8]            # ratio lambda_k / lambda_k+1 for k = 2..7
g0 <- gap(ev)
gb <- replicate(200, gap(prcomp(X[sample(n, replace = TRUE), ], rank. = 8)$sdev^2))
gapA <- data.frame(k = 2:7, ratio = g0, lo = apply(gb, 1, quantile, .025), hi = apply(gb, 1, quantile, .975),
                   p_largest = tabulate(apply(gb, 2, which.max), 6) / 200)
cat("(A) eigenvalue ratio lambda_k/lambda_k+1 and bootstrap share where it is the largest gap:\n"); print(gapA, digits = 3)

## (B) split-half stability of varimax k = 2..6
tucker <- function(a, b) sum(a * b) / sqrt(sum(a^2) * sum(b^2))
match_cong <- function(LA, LB) { C <- abs(outer(1:ncol(LA), 1:ncol(LB), Vectorize(function(i, j) tucker(LA[, i], LB[, j]))))
  out <- numeric(ncol(LA)); for (s in seq_along(out)) { ij <- which(C == max(C), arr.ind = TRUE)[1, ]; out[ij[1]] <- C[ij[1], ij[2]]; C[ij[1], ] <- -1; C[, ij[2]] <- -1 }; out }
spl <- replicate(100, sample(n, n %/% 2), simplify = FALSE)
stabB <- do.call(rbind, lapply(2:6, function(k) { cg <- sapply(spl, function(a) sort(match_cong(rot(X[a, ], k)$L, rot(X[-a, ], k)$L)))
  data.frame(k = k, weakest_median = median(cg[1, ]), weakest_p05 = quantile(cg[1, ], .05), n_axes_p05_ge_0.85 = sum(apply(cg, 1, quantile, .05) >= .85),
             n_axes_p05_ge_0.95 = sum(apply(cg, 1, quantile, .05) >= .95)) }))
rownames(stabB) <- NULL
cat("(B) split-half stability by k:\n"); print(stabB, digits = 3)

## (C) hierarchy: correlations of axes at level k with axes at level k+1
hier <- do.call(rbind, lapply(1:5, function(k) { r <- cor(sol[[k]]$S, sol[[k + 1]]$S)
  do.call(rbind, lapply(1:ncol(r), function(j) data.frame(level = k + 1, axis = j, label = lab[[k + 1]][j],
    parent = which.max(abs(r[, j])), parent_label = lab[[k]][which.max(abs(r[, j]))], r_parent = round(max(abs(r[, j])), 2)))) }))
cat("(C) hierarchy:\n"); print(hier)
for (k in 4:5) { L <- sol[[k]]$L; j <- which(lab[[k]] == "new")
  for (jj in j) { l <- sort(L[, jj] * sign(sum(L[, jj]^3))); cat("k =", k, "new axis", jj, "top species: -", paste(names(head(l, 6)), collapse = ", "), "| +", paste(names(tail(l, 6)), collapse = ", "), "\n") } }

## (D) robustness of k=3,4,5 axes to representation
clr_of <- function(M) { Z <- cmultRepl(M, method = "CZM", output = "p-counts", z.warning = 1, suppress.print = TRUE); Lg <- log(Z); Lg - rowMeans(Lg) }
gmap <- read.csv("reanalysis/out/00_genus_map.csv"); gen_of <- function(sp) gmap$Genus[match(sp, gmap$species)]   # lineage genus (00_genus_map.R)
rel <- core$otu / rowSums(core$otu); genus <- gen_of(colnames(rel)); prev <- colMeans(rel >= 0.001)
G <- t(rowsum(t(rel), genus)); G <- G[, colMeans(G > 0) >= 0.5 & colMeans(G) >= 1e-4]
reps <- list(residual_age_sex = core$res, genus_clr = clr_of(G), prev1pct = clr_of(rel[, prev >= 0.01]), prev25pct = clr_of(rel[, prev >= 0.25]))
robD <- do.call(rbind, lapply(3:5, function(k) { S <- sol[[k]]$S
  m <- sapply(reps, function(R) apply(abs(cor(S, rot(R, k)$S)), 1, max))
  data.frame(k = k, axis = 1:k, label = lab[[k]], round(m, 3), min_r = round(apply(m, 1, min), 3)) }))
cat("(D) robustness (best |r| with same-k axes of alternative representations):\n"); print(robD)

## (E) host information
cv <- mkcov(d)
fC <- ~ log_raw + dna_log + age10 + sex + educ + bmi_cat + smoking + alcohol + pa_mets + diet + digestive + hypertension + diabetes + hyperchol + cvd + cancer +
  autoimm + respir + abx + ppi + laxative + probiotic + bristol + fit   # dna_log, fit: REDCap 2026-12
dd <- cbind(cv, log_raw = d$log_raw); cc <- complete.cases(dd[, all.vars(fC)])
r2C <- function(y) summary(lm(update(fC, y ~ .), data = cbind(dd, y = y)[cc, ]))$r.squared
nullC <- replicate(200, r2C(sample(sol[[3]]$S[, 1])))   # permutation null (same for any standardised axis)
axR2 <- do.call(rbind, lapply(2:6, function(k) data.frame(k = k, axis = 1:k, label = lab[[k]], r2_modelC = sapply(1:k, function(j) r2C(sol[[k]]$S[, j])))))
cat("(E1) model-C R2 of each axis; permutation null mean", round(mean(nullC), 3), "p95", round(quantile(nullC, .95), 3), "\n"); print(axR2, digits = 3)
D <- data.frame(age10 = cv$age10, sex = cv$sex, diet = cv$diet, bristol = cv$bristol, obese = as.integer(cv$bmi_cat == "obese"),
  current_smk = as.integer(cv$smoking == "current"), abx3m = as.integer(cv$abx != "none"), ppi = cv$ppi, digestive = cv$digestive,
  hypertension = cv$hypertension, diabetes = cv$diabetes, university = as.integer(cv$educ == "university"))
outc <- c(diet = "gaussian", bristol = "gaussian", obese = "binomial", current_smk = "binomial", abx3m = "binomial", ppi = "binomial",
          digestive = "binomial", hypertension = "binomial", diabetes = "binomial", university = "binomial")
infoE <- do.call(rbind, lapply(names(outc), function(y) { fam <- outc[[y]]
  ok <- complete.cases(D[, c(y, "age10", "sex")]); folds <- replicate(10, sample(rep(1:5, length.out = sum(ok))), simplify = FALSE)
  do.call(rbind, lapply(1:6, function(k) { dat <- data.frame(D[ok, c(y, "age10", "sex")], sol[[k]]$S[ok, , drop = FALSE]); f <- reformulate(setdiff(names(dat), y), y)
    m <- glm(f, family = fam, data = dat)
    cvv <- sapply(folds, function(fo) { pr <- numeric(nrow(dat)); for (q in 1:5) pr[fo == q] <- predict(glm(f, family = fam, data = dat[fo != q, ]), dat[fo == q, ], type = "response")
      if (fam == "gaussian") 1 - sum((dat[[y]] - pr)^2) / sum((dat[[y]] - mean(dat[[y]]))^2) else as.numeric(auc(dat[[y]], pr, quiet = TRUE)) })
    data.frame(outcome = y, k = k, AIC = AIC(m), cv = mean(cvv)) })) }))
infoE$dAIC_vs_prev <- ave(infoE$AIC, infoE$outcome, FUN = function(a) c(NA, -diff(a)))   # >0: adding the k-th axis improved AIC
infoE$dcv_vs_prev <- ave(infoE$cv, infoE$outcome, FUN = function(a) c(NA, diff(a)))
cat("(E2) gain from going k-1 -> k axes (sum dAIC; number of traits improved by >2 AIC; mean CV change):\n")
summE <- do.call(rbind, lapply(2:6, function(k) { x <- infoE[infoE$k == k, ]
  data.frame(k = k, sum_dAIC = round(sum(x$dAIC_vs_prev), 1), traits_improved = sum(x$dAIC_vs_prev > 2), mean_dcv = round(mean(x$dcv_vs_prev), 4)) }))
print(summE)
saveRDS(list(gapA = gapA, gb = gb, stabB = stabB, hier = hier, lab = lab, robD = robD, axR2 = axR2, nullC = nullC, infoE = infoE, summE = summE),
        "reanalysis/out/02e_dimensionality.rds")
