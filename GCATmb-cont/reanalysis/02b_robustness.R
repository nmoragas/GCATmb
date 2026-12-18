# Phase D1: robustness of the triangular (3-archetype) structure.
#  (1) bootstrap stability of archetypes in the main space (species CLR PC1-10)
#  (2) alternative representations: genus CLR, species prevalence>=1% and >=25% filters, Bray-Curtis PCoA,
#      age/sex-residualised CLR (v6 input). For each: t-ratio vs permutation null (PC1-2), AA k=3 weights and
#      their agreement with the main weights (after matching archetypes).
suppressMessages({library(archetypes); library(zCompositions); library(vegan)})
set.seed(7)
source(".tmp/re/tri_fun.R")                 # hull_area, tri_from_angles, tri_area, min_tri, tratio, trim (copied from 02)
core <- readRDS("audit/out/02_core.rds"); p <- readRDS("reanalysis/out/02_patterns.rds")
W0 <- p$W
fitAA <- function(S, nrep = 10) bestModel(stepArchetypes(S, k = 3, nrep = nrep, verbose = FALSE)[[1]])
# match columns of W to W0 by maximal correlation (Hungarian on 3x3 by brute force)
perms <- rbind(c(1,2,3), c(1,3,2), c(2,1,3), c(2,3,1), c(3,1,2), c(3,2,1))
match_w <- function(W) { C <- cor(W, W0); s <- apply(perms, 1, function(pp) sum(diag(C[pp, ]))); W[, perms[which.max(s), ]] }

# (1) bootstrap: refit on resampled individuals, predict weights for everyone
B <- 100
boot <- replicate(B, { i <- sample(nrow(p$S), replace = TRUE); a <- fitAA(p$S[i, ], nrep = 3)
  Wb <- match_w(predict(a, p$S)); diag(cor(Wb, W0)) })
cat("bootstrap weight correlation with full-data weights (median, 5th pct) per archetype:\n")
print(round(rbind(median = apply(boot, 1, median), p05 = apply(boot, 1, quantile, 0.05)), 3))

# (2) alternative representations
rel <- core$otu / rowSums(core$otu)
clr_of <- function(M) { Z <- cmultRepl(M, method = "CZM", output = "p-counts", z.warning = 1, suppress.print = TRUE); L <- log(Z); L - rowMeans(L) }
prev <- colMeans(rel >= 0.001)
genus <- sub("_.*", "", colnames(rel))
G <- t(rowsum(t(rel), genus)); G <- G[, colMeans(G > 0) >= 0.5 & colMeans(G) >= 1e-4]
reps <- list(
  species_502_main = core$clr,
  species_residual_age_sex = core$res,
  genus_clr = clr_of(G),
  species_prev1pct = clr_of(rel[, prev >= 0.01]),
  species_prev25pct = clr_of(rel[, prev >= 0.25]))
cat("dims:", sapply(reps, ncol), "\n")
pcs <- lapply(reps, function(X) prcomp(X)$x[, 1:10])
bc <- vegdist(rel[, prev >= 0.05], "bray"); pco <- cmdscale(bc, k = 10, eig = TRUE)
pcs$bray_curtis_pcoa <- pco$points
out <- t(sapply(names(pcs), function(nm) { S <- pcs[[nm]]; P2 <- scale(S[, 1:2], scale = FALSE)
  to <- tratio(trim(P2)); tn <- replicate(200, tratio(trim(cbind(P2[, 1], sample(P2[, 2])))))
  a <- fitAA(S); Wm <- match_w(coef(a, "alphas"))
  c(t_ratio = to, null_mean = mean(tn), p_perm = (1 + sum(tn >= to)) / 201, r_w1 = cor(Wm[, 1], W0[, 1]),
    r_w2 = cor(Wm[, 2], W0[, 2]), r_w3 = cor(Wm[, 3], W0[, 3]), agree_dominant = mean(max.col(Wm) == max.col(W0))) }))
print(round(out, 3))
saveRDS(list(boot = boot, rob = out), "reanalysis/out/02b_robustness.rds")
