# Phase C3: population structure of the 502-species CLR space.
# Hypothesis: a triangle (3 end-members/archetypes, individuals = mixtures) rather than
# 3 discrete clusters (v6) or 2 orthogonal axes (agy). Tests:
#  (a) is PC1 a zero-imputation artefact? (b) triangularity t-ratio vs permutation null (Shoval 2012 / ParTI),
#  (c) archetypal analysis k=1..6, (d) mapping to v6 clusters and agy dims, (e) corner taxa.
suppressMessages({library(archetypes); library(mclust)})
set.seed(20261209)
core <- readRDS("audit/out/02_core.rds")
d <- readRDS("reanalysis/out/01_dat.rds")
X <- core$clr                                   # unadjusted CLR, 1292 x 502
pc <- prcomp(X, center = TRUE, scale. = FALSE)
ve <- pc$sdev^2 / sum(pc$sdev^2)
cat("PC var % 1-6:", round(100 * ve[1:6], 2), "\n")
S <- pc$x[, 1:10]

# (a) zero artefact: share of imputed zeros among the 502 species, and full richness
nz <- rowSums(core$filt == 0)
rich <- rowSums(core$otu > 0)
sh <- vegan::diversity(core$otu, "shannon")
cat("zeros among 502 sp: median", median(nz), "range", range(nz), "\n")
print(round(cor(cbind(PC1 = S[, 1], PC2 = S[, 2], PC3 = S[, 3]), cbind(nzero = nz, richness = rich, shannon = sh)), 3))
# PCA restricted to species present in >=90% samples (few zeros): do PC1/PC2 survive?
prev <- colMeans(core$filt > 0)
Xc <- X[, prev >= 0.9]; Xc <- Xc - rowMeans(Xc)   # re-centre CLR within the subset
pc90 <- prcomp(Xc)
cat("species with prevalence>=90%:", ncol(Xc), "\n")
cc <- cancor(S[, 1:2], pc90$x[, 1:2]); cat("cancor PC1-2 all vs PC1-2 core(prev>=90%):", round(cc$cor, 3), "\n")

# (b) triangularity: t-ratio = area(convex hull) / area(minimal enclosing triangle)
hull_area <- function(P) { h <- chull(P); Q <- P[h, ]; abs(sum(Q[, 1] * c(Q[-1, 2], Q[1, 2]) - c(Q[-1, 1], Q[1, 1]) * Q[, 2])) / 2 }
tri_from_angles <- function(th, H) {
  n <- cbind(cos(th), sin(th)); h <- apply(H %*% t(n), 2, max)
  V <- t(sapply(list(c(1, 2), c(2, 3), c(3, 1)), function(ij) solve(n[ij, ], h[ij])))
  V }
tri_area <- function(V) abs((V[2, 1] - V[1, 1]) * (V[3, 2] - V[1, 2]) - (V[3, 1] - V[1, 1]) * (V[2, 2] - V[1, 2])) / 2
min_tri <- function(P) {
  H <- P[chull(P), ]
  f <- function(th) { s <- sort(th %% (2 * pi)); g <- diff(c(s, s[1] + 2 * pi)); if (any(g >= pi - 1e-6)) return(1e12); tri_area(tri_from_angles(s, H)) }
  g <- seq(0, 2 * pi, length.out = 37)[-37]
  best <- c(Inf, NA, NA, NA)
  for (a in g[g < 2 * pi / 3]) for (b in g[g > a & g < a + pi]) for (cc in g[g > b & g > a + pi - 1e-9 & g < a + 2 * pi]) {
    v <- f(c(a, b, cc)); if (v < best[1]) best <- c(v, a, b, cc) }
  o <- optim(best[2:4], f, method = "Nelder-Mead", control = list(reltol = 1e-10, maxit = 2000))
  s <- sort(o$par %% (2 * pi)); list(area = o$value, V = tri_from_angles(s, H)) }
tratio <- function(P) hull_area(P) / min_tri(P)$area
# robust variant: drop the 2.5% most outlying points (Mahalanobis) so single outliers don't drive the hull
trim <- function(P, q = 0.975) { m <- mahalanobis(P, colMeans(P), cov(P)); P[m <= quantile(m, q), ] }
P2 <- scale(S[, 1:2], scale = FALSE)
t_obs <- c(all = tratio(P2), trim = tratio(trim(P2)))
nperm <- 1000
t_null <- t(replicate(nperm, { Q <- cbind(P2[, 1], sample(P2[, 2])); c(tratio(Q), tratio(trim(Q))) }))
# second null: Gaussian with the same covariance (unimodal, elliptical)
t_gaus <- t(replicate(200, { Q <- MASS::mvrnorm(nrow(P2), c(0, 0), cov(P2)); c(tratio(Q), tratio(trim(Q))) }))
p_perm <- (1 + colSums(t(t(t_null) >= t_obs))) / (nperm + 1)
p_gaus <- (1 + colSums(t(t(t_gaus) >= t_obs))) / (200 + 1)
cat("t-ratio obs:", round(t_obs, 3), " perm null mean:", round(colMeans(t_null), 3), " p:", signif(p_perm, 3),
    " | gaussian null mean:", round(colMeans(t_gaus), 3), " p:", signif(p_gaus, 3), "\n")
tri <- min_tri(trim(P2))

# (c) archetypal analysis on the first 10 PCs (k = 1..6), RSS elbow
aa <- stepArchetypes(S, k = 1:6, nrep = 10, verbose = FALSE)
rss <- sapply(1:6, function(k) min(sapply(aa[[k]], function(a) a$rss)))
cat("AA RSS k=1..6:", round(rss, 4), "\n")
a3 <- bestModel(aa[[3]])
W <- coef(a3, "alphas"); A <- parameters(a3)        # weights (n x 3), archetype coordinates (3 x 10 PCs)
# order archetypes by PC1 then name after biology later
dom <- max.col(W)
cat("archetype dominant counts:", table(dom), " ARI vs v6 clusters:", round(adjustedRandIndex(dom, core$cl), 3), "\n")
print(table(v6 = core$cl, AA3 = dom))
cat("max weight quantiles:", round(quantile(apply(W, 1, max), c(.1, .25, .5, .75, .9)), 3),
    "  share max>0.8:", round(mean(apply(W, 1, max) > 0.8), 3), "  share max<0.5:", round(mean(apply(W, 1, max) < 0.5), 3), "\n")

# archetype species profiles back in CLR space; corner taxa = largest loadings of each archetype relative to the mean
Aclr <- A %*% t(pc$rotation[, 1:10])               # 3 x 502 (centred CLR)
corner <- lapply(1:3, function(k) { v <- sort(Aclr[k, ], decreasing = TRUE); list(top = head(v, 15), bottom = tail(v, 10)) })
for (k in 1:3) { cat("== archetype", k, "top species:\n"); print(round(corner[[k]]$top, 2)) }

# weights vs simple markers
gmap <- read.csv("reanalysis/out/00_genus_map.csv"); gen_of <- function(sp) gmap$Genus[match(sp, gmap$species)]   # lineage genus (00_genus_map.R)
genus <- gen_of(colnames(core$otu))
rel <- core$otu / rowSums(core$otu)
gsum <- function(g) rowSums(rel[, genus %in% g, drop = FALSE])
mk <- data.frame(shannon = sh, richness = rich, nzero = nz,
                 Prevotella = gsum("Prevotella"), Bacteroides_Phocaeicola = gsum(c("Bacteroides", "Phocaeicola")),
                 Faecalibacterium = gsum("Faecalibacterium"), Methanobrevibacter = gsum("Methanobrevibacter"),
                 Akkermansia = gsum("Akkermansia"), bristol = d$bristol)
print(round(cor(W, mk, use = "pairwise", method = "spearman"), 3))

saveRDS(list(pc = pc, ve = ve, S = S, nz = nz, rich = rich, sh = sh, cc90 = cc$cor, t_obs = t_obs, t_null = t_null, t_gaus = t_gaus,
             p_perm = p_perm, p_gaus = p_gaus, tri = tri, rss = rss, W = W, A = A, Aclr = Aclr, dom = dom, mk = mk, aa = aa),
        "reanalysis/out/02_patterns.rds")
