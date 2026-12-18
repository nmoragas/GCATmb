# Phase F3: (1) uncapped BCV and MAP; (2) rotation-free robustness of the leading k-dim subspace to representation:
# smallest canonical correlation between the first k PC scores of each representation and of the main CLR (k = 1..6).
suppressMessages({library(zCompositions); library(vegan); library(parallel)})
set.seed(2029)
src <- readLines("reanalysis/02f_ndim_criteria.R"); eval(parse(text = src[1:grep("^bcG <-", src) - 1]))   # reuse representations and libraries
eval(parse(text = src[grep("^map <-", src):(grep("^pa <-", src) - 1)]))                                     # reuse map() and bcv()
bcG <- { Dm <- as.matrix(vegdist(rel_all[, prev >= 0.05], "bray")); J <- diag(nrow(Dm)) - 1 / nrow(Dm); -0.5 * J %*% (Dm^2) %*% J }
pcs <- lapply(reps, function(X) prcomp(X, rank. = 6)$x)
pcs$bray_curtis_pcoa <- eigen(bcG, symmetric = TRUE)$vectors[, 1:6]
sub <- t(sapply(pcs, function(P) sapply(1:6, function(k) min(cancor(pcs$clr_cov[, 1:k, drop = FALSE], P[, 1:k, drop = FALSE])$cor))))
colnames(sub) <- paste0("k", 1:6)
cat("smallest canonical r between leading k-dim subspaces (each representation vs CLR covariance):\n"); print(round(sub, 3))
cap <- do.call(rbind, mclapply(c("clr_cov", "clr_cor", "genus_clr", "species_prev25pct"), function(nm) { X <- scale(reps[[nm]], scale = FALSE)
  data.frame(representation = nm, BCV = bcv(X, kmax = 60, reps = 5), MAP = map(cor(X), M = 80)) }, mc.cores = 4))
print(cap)
write.csv(round(sub, 3), "reanalysis/out/02g_subspace_cancor.csv"); write.csv(cap, "reanalysis/out/02g_bcv_map.csv", row.names = FALSE)
