# Control: are bootstrap stability / prediction strength also high in structureless Gaussian data
# with the same covariance? If yes, stability is not evidence of discrete clusters.
suppressPackageStartupMessages({library(parallel); library(mclust)})
RNGkind("L'Ecuyer-CMRG"); set.seed(7)
k3 <- readRDS("audit/out/03_kstab.rds"); core <- readRDS("audit/out/02_core.rds")
pc <- prcomp(core$res); n <- nrow(core$res); NC <- 12
km <- function(x, k, ns=10) kmeans(x, k, nstart=ns, iter.max=100)
nearest <- function(cen, Y) { d <- sapply(1:nrow(cen), function(j) colSums((t(Y) - cen[j, ])^2)); max.col(-d) }
boot_ari <- function(Y, k, B=50) { ref <- km(Y, k, 25)$cluster
  unlist(mclapply(1:B, function(b) { idx <- sample(n, n, TRUE); f <- km(Y[idx, ], k); adjustedRandIndex(ref, nearest(f$centers, Y)) }, mc.cores=NC)) }
ps_k <- function(Y, k, R=20) mean(unlist(mclapply(1:R, function(i) { idx <- sample(n); a <- idx[1:(n/2)]; b <- idx[(n/2+1):n]
  fa <- km(Y[a, ], k); fb <- km(Y[b, ], k); pred <- nearest(fa$centers, Y[b, ])
  min(sapply(1:k, function(j) { m <- which(fb$cluster==j); pr <- outer(pred[m], pred[m], "=="); (sum(pr)-length(m))/(length(m)*(length(m)-1)) })) }, mc.cores=NC)))
res <- do.call(rbind, lapply(1:5, function(r) {
  Z <- matrix(rnorm(n*ncol(pc$x)), n) %*% diag(pc$sdev)
  do.call(rbind, lapply(2:5, function(k) data.frame(rep=r, k=k, boot_ari_median=median(boot_ari(Z, k)), pred_strength=ps_k(Z, k)))) }))
agg <- aggregate(cbind(boot_ari_median, pred_strength) ~ k, res, mean)
agg$obs_boot_ari_median <- k3$boot_sum$ari_median; agg$obs_pred_strength <- k3$pstab$prediction_strength[1:4]
print(round(agg, 3))
saveRDS(list(res=res, agg=agg), "audit/out/03b_nullstab.rds")
