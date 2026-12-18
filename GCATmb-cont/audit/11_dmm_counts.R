# Option 2: Dirichlet-multinomial mixtures on integer (ConQuR-corrected) read
# counts, as in Holmes 2012 / Flemish Gut Flora Project. Earlier fit (05_dmm.R)
# used genome-length-normalised pseudo-counts and was unreliable.
# k = 1..8, 3 seeds each; choose k by Laplace; soft memberships.
suppressMessages({library(DirichletMultinomial); library(parallel); library(mclust)})
inp <- readRDS("audit/out/09_inputs.rds")
cnt <- inp$cnt
# DMM likelihood scales with depth; reads in the 1e7 range make every
# difference "significant" and fits slow, so rescale each sample to 10,000
# counts (multinomial subsample), as FGFP rarefied to 10,000 reads (Falony 2016)
set.seed(1)
cnt <- t(apply(cnt, 1, function(v) rmultinom(1, 10000, v / sum(v))))
colnames(cnt) <- colnames(inp$cnt); rownames(cnt) <- inp$ids

grid <- expand.grid(k = 1:8, seed = 1:3)
fits <- mclapply(seq_len(nrow(grid)), function(i)
  dmn(cnt, grid$k[i], seed = grid$seed[i]), mc.cores = 24)
fitstat <- cbind(grid,
  laplace = sapply(fits, laplace), AIC = sapply(fits, AIC), BIC = sapply(fits, BIC))
print(fitstat[order(fitstat$k, fitstat$seed), ])

best_by_k <- sapply(1:8, function(k) {
  j <- which(grid$k == k); j[which.min(fitstat$laplace[j])] })
kbest <- which.min(fitstat$laplace[best_by_k])
cat("best k by Laplace:", kbest, " by BIC:", which.min(fitstat$BIC[best_by_k]), "\n")

summ <- function(f) {
  p <- mixture(f); lab <- apply(p, 1, which.max)
  list(post = p, lab = lab, ari = adjustedRandIndex(lab, inp$cl),
       tab = table(DMM = lab, published = inp$cl),
       conf80 = mean(apply(p, 1, max) > 0.8),
       mix = mixturewt(f), means = fitted(f, scale = TRUE))
}
# label agreement across seeds at the chosen k (do seeds converge?)
seed_ari <- function(k) { j <- which(grid$k == k)
  labs <- lapply(fits[j], function(f) apply(mixture(f), 1, which.max))
  combn(3, 2, function(a) adjustedRandIndex(labs[[a[1]]], labs[[a[2]]])) }

out <- list(fitstat = fitstat, kbest = kbest,
            k3 = summ(fits[[best_by_k[3]]]), kb = summ(fits[[best_by_k[kbest]]]),
            seed_ari_k3 = seed_ari(3), seed_ari_kb = seed_ari(kbest))
cat("k=3 ARI vs published:", out$k3$ari, " conf>0.8:", out$k3$conf80, "\n")
print(out$k3$tab)
cat("k=", kbest, " ARI vs published:", out$kb$ari, " conf>0.8:", out$kb$conf80, "\n")
print(out$kb$tab)
cat("seed agreement k3:", out$seed_ari_k3, " kbest:", out$seed_ari_kb, "\n")
saveRDS(out, "audit/out/11_dmm_counts.rds")
