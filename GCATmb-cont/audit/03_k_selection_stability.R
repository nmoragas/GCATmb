# Robustness of k-means k=3 on age/sex-adjusted CLR residuals:
# (1) k-selection indices, (2) null models without cluster structure,
# (3) bootstrap stability (clusterboot-style Jaccard), (4) prediction strength.
suppressPackageStartupMessages({library(cluster); library(parallel); library(clue); library(mclust)})
RNGkind("L'Ecuyer-CMRG"); set.seed(2026)
core <- readRDS("audit/out/02_core.rds")
X <- core$res; n <- nrow(X); cl0 <- as.integer(core$cl)   # 1=HD 2=ID 3=LD
NC <- 12
D <- dist(X)
km <- function(x, k, ns=25) kmeans(x, k, nstart=ns, iter.max=100)
sil <- function(lab, d=D) mean(silhouette(lab, d)[, 3])
ch  <- function(fit) (fit$betweenss/(length(fit$size)-1)) / (fit$tot.withinss/(sum(fit$size)-length(fit$size)))

## 1. k selection
ks <- 2:8
fits <- mclapply(ks, function(k) km(X, k), mc.cores=NC)
ksel <- data.frame(k=ks, wss=sapply(fits, `[[`, "tot.withinss"),
                   bss_tss=sapply(fits, function(f) f$betweenss/f$totss),
                   sil=sapply(fits, function(f) sil(f$cluster)), CH=sapply(fits, ch))
ksel <- rbind(data.frame(k=1, wss=sum(scale(X, scale=FALSE)^2), bss_tss=0, sil=NA, CH=NA), ksel)
gap <- clusGap(X, FUNcluster=function(x, k) km(x, k, 10), K.max=8, B=30, d.power=2, spaceH0="scaledPCA")
ksel$gap <- gap$Tab[, "gap"]; ksel$gap_se <- gap$Tab[, "SE.sim"]
ksel$gap_k_Tibs2001 <- maxSE(gap$Tab[, "gap"], gap$Tab[, "SE.sim"], method="Tibs2001SEmax")
print(ksel)

## 2. null models: same covariance (Gaussian) and independent PC-score permutation
pc <- prcomp(X, center=TRUE, scale.=FALSE)
null_stats <- function(Y) { f <- km(Y, 3, 10); c(bss_tss=f$betweenss/f$totss, sil=mean(silhouette(f$cluster, dist(Y))[, 3]), CH=ch(f)) }
nullG <- do.call(rbind, mclapply(1:40, function(i) {
  Z <- matrix(rnorm(n*ncol(pc$x)), n) %*% diag(pc$sdev); null_stats(Z) }, mc.cores=NC))
nullP <- do.call(rbind, mclapply(1:40, function(i) {
  Z <- apply(pc$x, 2, sample); null_stats(Z) }, mc.cores=NC))
obs <- c(bss_tss=fits[[2]]$betweenss/fits[[2]]$totss, sil=ksel$sil[ksel$k==3], CH=ksel$CH[ksel$k==3])
null_tab <- rbind(observed=obs, gauss_mean=colMeans(nullG), gauss_max=apply(nullG, 2, max),
                  perm_mean=colMeans(nullP), perm_max=apply(nullP, 2, max))
print(round(null_tab, 4))

## 3. bootstrap stability for k=3 (and k=2,4)
match_lab <- function(ref, lab, k) { tb <- table(factor(ref, 1:k), factor(lab, 1:k)); p <- solve_LSAP(tb, maximum=TRUE); order(as.integer(p))[lab] }  # inverse permutation: lab cluster p[i] -> ref cluster i
boot_k <- function(k, B=200) {
  ref <- km(X, k)$cluster
  if (k == 3) ref <- cl0
  cen0 <- t(sapply(1:k, function(j) colMeans(X[ref==j, , drop=FALSE])))
  res <- mclapply(1:B, function(b) {
    idx <- sample(n, n, replace=TRUE); f <- km(X[idx, ], k, 10)
    # assign all samples to nearest bootstrap centroid, then align labels to reference
    dd <- as.matrix(dist(rbind(f$centers, X)))[-(1:k), 1:k]; lab <- max.col(-dd)
    lab <- match_lab(ref, lab, k)
    jac <- sapply(1:k, function(j) { a <- unique(idx[ref[idx]==j]); bb <- unique(idx[lab[idx]==j]); length(intersect(a, bb))/length(union(a, bb)) })
    list(lab=lab, jac=jac, ari=adjustedRandIndex(ref, lab))
  }, mc.cores=NC)
  list(ref=ref, lab=sapply(res, `[[`, "lab"), jac=t(sapply(res, `[[`, "jac")), ari=sapply(res, `[[`, "ari"))
}
bs <- lapply(2:5, boot_k); names(bs) <- paste0("k", 2:5)
boot_sum <- do.call(rbind, lapply(names(bs), function(nm) data.frame(k=nm, ari_median=median(bs[[nm]]$ari),
  ari_p05=quantile(bs[[nm]]$ari, .05), jac_min_cluster_mean=min(colMeans(bs[[nm]]$jac)))))
print(boot_sum); cat("k=3 mean Jaccard per cluster (HD, ID, LD):", round(colMeans(bs$k3$jac), 3), "\n")
# per-sample assignment stability for k=3
stab <- rowMeans(bs$k3$lab == cl0)
cat("per-sample stability k=3: quantiles\n"); print(quantile(stab, c(.05,.1,.25,.5)))
cat("fraction samples assigned to own cluster in >=90% bootstraps:", mean(stab >= .9), "\n")

## 4. prediction strength (Tibshirani & Walther 2005)
ps_one <- function(k) {
  idx <- sample(n); a <- idx[1:(n/2)]; b <- idx[(n/2+1):n]
  fa <- km(X[a, ], k, 10); fb <- km(X[b, ], k, 10)
  pred <- max.col(-as.matrix(dist(rbind(fa$centers, X[b, ])))[-(1:k), 1:k])
  min(sapply(1:k, function(j) { m <- which(fb$cluster==j); if (length(m) < 2) return(NA)
    pr <- outer(pred[m], pred[m], "=="); (sum(pr) - length(m))/(length(m)*(length(m)-1)) }))
}
psk <- sapply(2:6, function(k) mean(unlist(mclapply(1:20, function(i) ps_one(k), mc.cores=NC)), na.rm=TRUE))
pstab <- data.frame(k=2:6, prediction_strength=psk); print(pstab)

## silhouette per sample at k=3 (published labels)
s3 <- silhouette(cl0, D)
cat("silhouette k=3 by cluster:\n"); print(tapply(s3[, 3], cl0, mean)); cat("fraction negative silhouette:", mean(s3[, 3] < 0), "\n")

saveRDS(list(ksel=ksel, gap=gap, null_tab=null_tab, nullG=nullG, nullP=nullP, boot=bs, boot_sum=boot_sum,
             stab=stab, pstab=pstab, sil3=s3[, 3], pc=list(x=pc$x[, 1:10], sdev=pc$sdev, rot=pc$rotation[, 1:5])),
        "audit/out/03_kstab.rds")
