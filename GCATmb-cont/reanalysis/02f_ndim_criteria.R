# Phase F2: number of dimensions by formal criteria, across data representations (transformation / scaling / feature set),
# and choice of rotation. Answers: is "3" a property of the data or of CLR + an elbow read by eye?
# Criteria (each returns a number of dimensions):
#  gap      largest eigenvalue ratio lambda_k/lambda_k+1 (k = 1..10); share of 50 bootstraps agreeing
#  ED       Onatski (2010) edge-distribution estimator: eigenvalue differences larger than the bulk edge
#  BCV      bi-cross-validation (Owen & Perry 2009): rank minimising prediction error of held-out blocks (2x2 folds x 10)
#  MAP      Velicer minimum average partial (1976, squared partials) on the correlation matrix
#  EKC      empirical Kaiser criterion (Braeken & van Assen 2017), sample-size corrected reference eigenvalues
#  IC2      Bai & Ng (2002) IC_p2 for approximate factor models (large n, large p)
#  split    split-half: largest k whose varimax axes all replicate (5th percentile Tucker congruence >= 0.85, 50 splits)
#  PA       Horn parallel analysis (column permutation): reported to show it is uninformative here
# Representations: CLR (CZM zero replacement) on covariance and correlation scale, CLR with a fixed pseudocount, log relative
# abundance, Hellinger, genus CLR, species at 1% and 25% prevalence, Bray-Curtis PCoA (eigen-based criteria only).
suppressMessages({library(zCompositions); library(vegan); library(parallel)})
set.seed(2028)
core <- readRDS("audit/out/02_core.rds"); ax <- readRDS("reanalysis/out/02d_axes.rds")
clr_of <- function(M) { Z <- cmultRepl(M, method = "CZM", output = "p-counts", z.warning = 1, suppress.print = TRUE); Lg <- log(Z); Lg - rowMeans(Lg) }
gmap <- read.csv("reanalysis/out/00_genus_map.csv"); gen_of <- function(sp) gmap$Genus[match(sp, gmap$species)]   # lineage genus (00_genus_map.R)
rel_all <- core$otu / rowSums(core$otu); genus <- gen_of(colnames(rel_all)); prev <- colMeans(rel_all >= 0.001)
F <- core$filt; relF <- F / rowSums(F)
G <- t(rowsum(t(rel_all), genus)); G <- G[, colMeans(G > 0) >= 0.5 & colMeans(G) >= 1e-4]
lp <- log(relF + min(relF[relF > 0]) / 2)                  # fixed pseudocount: half the smallest non-zero proportion
reps <- list(
  clr_cov = core$clr, clr_cor = scale(core$clr), clr_pseudocount = lp - rowMeans(lp), log_rel = log10(relF + 1e-6),
  hellinger = sqrt(relF), genus_clr = clr_of(G), species_prev1pct = clr_of(rel_all[, prev >= 0.01]), species_prev25pct = clr_of(rel_all[, prev >= 0.25]))
bcG <- { Dm <- as.matrix(vegdist(rel_all[, prev >= 0.05], "bray")); J <- diag(nrow(Dm)) - 1 / nrow(Dm); -0.5 * J %*% (Dm^2) %*% J }

## criteria on eigenvalues
gapk <- function(e) which.max(e[1:10] / e[2:11])
ed <- function(e, kmax = 12) { j <- kmax + 1; for (it in 1:20) { y <- e[j:(j + 4)]; x <- (j + (-1:3))^(2 / 3)
  dl <- 2 * abs(coef(lm(y ~ x))[2]); k <- max(c(0, which(e[1:kmax] - e[2:(kmax + 1)] >= dl))); if (k + 1 == j) break; j <- k + 1 }; k }
ic2 <- function(e, n, p, kmax = 20) { V <- sapply(0:kmax, function(k) sum(e[(k + 1):length(e)])); which.min(log(V / (n * p)) + (0:kmax) * (n + p) / (n * p) * log(min(n, p))) - 1 }
ekc <- function(l, n, p) { ref <- sapply(seq_along(l), function(j) max((p - sum(l[seq_len(j - 1)])) / (p - j + 1) * (1 + sqrt(p / n))^2, 1)); sum(cumprod(l > ref)) }
map <- function(R, M = 15) { e <- eigen(R, symmetric = TRUE); f <- function(C) { d <- 1 / sqrt(diag(C)); P <- C * outer(d, d); (sum(P^2) - nrow(P)) / (nrow(P) * (nrow(P) - 1)) }
  v <- c(f(R), sapply(1:M, function(m) { A <- e$vectors[, 1:m, drop = FALSE] %*% diag(sqrt(e$values[1:m]), m); f(R - A %*% t(A)) })); which.min(v) - 1 }
bcv <- function(X, kmax = 10, reps = 10) { err <- matrix(0, reps, kmax + 1)
  for (r in 1:reps) { ri <- sample(rep(1:2, length.out = nrow(X))); ci <- sample(rep(1:2, length.out = ncol(X)))
    for (a in 1:2) for (b in 1:2) { I <- ri == a; Jc <- ci == b; A <- X[I, Jc]; B <- X[I, !Jc]; C <- X[!I, Jc]; s <- svd(X[!I, !Jc], nu = kmax, nv = kmax)
      err[r, 1] <- err[r, 1] + sum(A^2)
      for (k in 1:kmax) { Dp <- s$v[, 1:k, drop = FALSE] %*% diag(1 / s$d[1:k], k) %*% t(s$u[, 1:k, drop = FALSE]); err[r, k + 1] <- err[r, k + 1] + sum((A - B %*% Dp %*% C)^2) } } }
  which.min(colMeans(err)) - 1 }
pa <- function(X, ev) { p95 <- apply(replicate(20, { Xp <- apply(X, 2, sample); svd(Xp, nu = 0, nv = 0)$d[1:30]^2 }), 1, quantile, .95); sum(cumprod(ev[1:30] > p95)) }
tucker <- function(a, b) sum(a * b) / sqrt(sum(a^2) * sum(b^2))
rotL <- function(X, k) { s <- svd(X, nu = 0, nv = k); L <- s$v %*% diag(s$d[1:k], k); unclass(varimax(L)$loadings) }
mcong <- function(LA, LB) { C <- abs(outer(1:ncol(LA), 1:ncol(LB), Vectorize(function(i, j) tucker(LA[, i], LB[, j])))); out <- numeric(ncol(LA))
  for (s in seq_along(out)) { ij <- which(C == max(C), arr.ind = TRUE)[1, ]; out[ij[1]] <- C[ij[1], ij[2]]; C[ij[1], ] <- -1; C[, ij[2]] <- -1 }; min(out) }
split_k <- function(X, nspl = 50) { n <- nrow(X); spl <- replicate(nspl, sample(n, n %/% 2), simplify = FALSE)
  p05 <- sapply(2:6, function(k) quantile(sapply(spl, function(a) mcong(rotL(scale(X[a, ], scale = FALSE), k), rotL(scale(X[-a, ], scale = FALSE), k))), .05))
  list(k = max(c(1, (2:6)[cumprod(p05 >= 0.85) == 1])), p05 = p05) }
# varimax k=3 axes of each representation vs the main G1-G3 (rotation robustness)
axes_match <- function(X) { s <- svd(X, nu = 3, nv = 3); S <- s$u %*% varimax(s$v %*% diag(s$d[1:3]))$rotmat; apply(abs(cor(ax$S, S)), 1, max) }

one <- function(nm) { X <- scale(reps[[nm]], scale = FALSE); n <- nrow(X); p <- ncol(X)
  ev <- svd(X, nu = 0, nv = 0)$d^2 / (n - 1)
  gb <- replicate(50, { Xb <- scale(X[sample(n, replace = TRUE), ], scale = FALSE); gapk(svd(Xb, nu = 0, nv = 0)$d^2) })
  R <- cor(X); lr <- eigen(R, symmetric = TRUE, only.values = TRUE)$values
  sk <- split_k(X)
  data.frame(representation = nm, n_features = p, var_pc1_5 = paste(round(100 * ev[1:5] / sum(ev), 1), collapse = "/"),
             gap = gapk(ev), gap_boot_agree = mean(gb == gapk(ev)), ED = ed(ev), BCV = bcv(X), MAP = map(R), EKC = ekc(lr, n, p),
             IC2 = ic2(ev, n, p), split = sk$k, split_p05_k2_6 = paste(round(sk$p05, 2), collapse = "/"), PA = pa(X, ev * (n - 1)),
             match_G1_G3 = paste(round(axes_match(X), 2), collapse = "/")) }
res <- do.call(rbind, mclapply(names(reps), one, mc.cores = length(reps)))
# Bray-Curtis PCoA: eigen-based criteria on the Gower-centred matrix (positive eigenvalues)
eb <- eigen(bcG, symmetric = TRUE, only.values = TRUE)$values; eb <- eb[eb > 1e-10]
res <- rbind(res, data.frame(representation = "bray_curtis_pcoa", n_features = NA, var_pc1_5 = paste(round(100 * eb[1:5] / sum(eb), 1), collapse = "/"),
  gap = gapk(eb), gap_boot_agree = NA, ED = ed(eb), BCV = NA, MAP = NA, EKC = NA, IC2 = NA, split = NA, split_p05_k2_6 = NA, PA = NA,
  match_G1_G3 = paste(round(ax$rob["bray_curtis_pcoa_cancor", ], 2), collapse = "/")))
print(res, right = FALSE)
write.csv(res, "reanalysis/out/02f_ndim_criteria.csv", row.names = FALSE)

## rotation: varimax vs quartimax vs oblique (oblimin, promax) for k = 3 on the main representation
suppressMessages(library(GPArotation))
X <- scale(core$clr, scale = FALSE); s <- svd(X, nu = 3, nv = 3); L0 <- s$v %*% diag(s$d[1:3]) / sqrt(nrow(X) - 1); Z0 <- s$u * sqrt(nrow(X) - 1)
rots <- list(unrotated = list(loadings = L0, Th = diag(3), Phi = diag(3)), varimax = Varimax(L0), quartimax = quartimax(L0), oblimin = oblimin(L0), promax = promax(L0))
complexity <- function(L) mean(rowSums(L^2)^2 / rowSums(L^4))      # Hoffman complexity: 1 = each species loads on one axis
rotab <- do.call(rbind, lapply(names(rots), function(r) { o <- rots[[r]]; Th <- if (is.null(o$Th)) o$rotmat else o$Th
  Sc <- if (r == "promax") Z0 %*% o$rotmat else Z0 %*% t(solve(Th))                 # factor scores for orthogonal/oblique rotations
  m <- abs(cor(ax$S, Sc)); Phi <- if (is.null(o$Phi)) cor(Sc) else o$Phi
  data.frame(rotation = r, best_r_with_G1_G2_G3 = paste(round(apply(m, 1, max), 3), collapse = "/"), complexity = round(complexity(unclass(o$loadings)), 3),
             max_abs_axis_cor = round(max(abs(Phi[upper.tri(Phi)])), 2)) }))
print(rotab, right = FALSE)
write.csv(rotab, "reanalysis/out/02f_rotation.csv", row.names = FALSE)
saveRDS(list(res = res, rotab = rotab), "reanalysis/out/02f_ndim.rds")
