# Phase D1: how many reproducible gradients does the species CLR space contain?
#  (1) parallel analysis: eigenvalues vs column-permuted data (each species shuffled independently)
#  (2) split-half replication: PCA in two random halves; Tucker congruence of matched loadings (100 splits)
#  (3) varimax solutions with k = 2, 3, 4 axes: split-half congruence of rotated loadings
#  (4) robustness of the retained rotated axes to representation (genus CLR, prevalence filters, age/sex residuals)
#  (5) unimodality of each retained axis score (Hartigan dip) and of the plane (already in audit: continuous)
suppressMessages({library(zCompositions); library(diptest)})
set.seed(2026)
core <- readRDS("audit/out/02_core.rds"); X <- scale(core$clr, scale = FALSE); n <- nrow(X)
ev <- prcomp(X)$sdev^2; ve <- ev / sum(ev)
# (1) parallel analysis
pa <- replicate(50, { Xp <- apply(X, 2, sample); prcomp(Xp)$sdev[1:15]^2 / sum(ev) })
pa95 <- apply(pa, 1, quantile, 0.95)
cat("var% PC1-10:", round(100 * ve[1:10], 2), "\n95% perm null:", round(100 * pa95[1:10], 2), "\n")
cat("PCs above parallel-analysis null:", sum(cumprod(ve[1:15] > pa95)), "\n")
bs <- rev(cumsum(1 / (ncol(X):1))) / ncol(X); cat("broken-stick exceeded by PCs:", sum(cumprod(ve[1:15] > bs[1:15])), "\n")
# helpers
tucker <- function(a, b) sum(a * b) / sqrt(sum(a^2) * sum(b^2))
rot_load <- function(Xs, k) { p <- prcomp(Xs); L <- p$rotation[, 1:k, drop = FALSE] %*% diag(p$sdev[1:k], k)
  if (k == 1) return(L); varimax(L)$loadings[, 1:k] }
match_cong <- function(LA, LB) { k <- ncol(LA); C <- abs(sapply(1:k, function(j) sapply(1:k, function(i) tucker(LA[, i], LB[, j]))))
  if (k <= 5) { pp <- as.matrix(expand.grid(rep(list(1:k), k))); pp <- pp[apply(pp, 1, function(r) length(unique(r)) == k), , drop = FALSE]
    best <- pp[which.max(apply(pp, 1, function(r) sum(C[cbind(1:k, r)]))), ]; C[cbind(1:k, best)] } else diag(C) }
# (2)+(3) split-half
spl <- lapply(1:100, function(i) { a <- sample(n, n %/% 2); list(A = X[a, ], B = X[-a, ]) })
pcs_cong <- sapply(spl, function(s) { pA <- prcomp(s$A)$rotation[, 1:8]; pB <- prcomp(s$B)$rotation[, 1:8]
  sapply(1:8, function(j) max(abs(sapply(1:8, function(i) tucker(pA[, j], pB[, i]))))) })
cat("unrotated PC split-half congruence (median, p05):\n"); print(round(rbind(med = apply(pcs_cong, 1, median), p05 = apply(pcs_cong, 1, quantile, .05)), 3))
rot_cong <- lapply(2:5, function(k) sapply(spl, function(s) sort(match_cong(rot_load(s$A, k), rot_load(s$B, k)), decreasing = TRUE)))
names(rot_cong) <- paste0("k", 2:5)
for (k in names(rot_cong)) { r <- rot_cong[[k]]; if (is.null(dim(r))) r <- matrix(r, 1)
  cat("varimax", k, "congruence per axis (median / p05):", round(apply(r, 1, median), 3), "/", round(apply(r, 1, quantile, .05), 3), "\n") }
saveRDS(list(ve = ve, pa95 = pa95, pcs_cong = pcs_cong, rot_cong = rot_cong), "reanalysis/out/02c_axes.rds")
