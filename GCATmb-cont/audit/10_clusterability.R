# Option 1: formal clusterability tests on the clustering input
# (age/sex-residualised CLR, 1292 x 502), against cluster-free nulls.
#  - SigClust: is a 2-means split stronger than in a single Gaussian with the
#    same eigenvalue spectrum? whole data + each pair of published clusters
#  - Hartigan dip test on leading PCs (unimodality)
#  - M3C: consensus k-means vs reference-PCA null; RCSI and Monte Carlo p per k
suppressMessages({library(sigclust); library(diptest); library(M3C)})
inp <- readRDS("audit/out/09_inputs.rds")
X <- inp$res; cl <- inp$cl
part <- "audit/out/10_part_sig_dip.rds"   # SigClust/dip cached: M3C step reruns alone
if (file.exists(part)) out <- readRDS(part) else {
out <- list()
set.seed(123)

# SigClust whole data (k-means split vs Gaussian null), 1000 simulations
sc <- sigclust(X, nsim = 1000, nrep = 5, icovest = 1)
out$sig_all <- c(CI = sc@xcindex, p_norm = sc@pvalnorm, p_emp = sc@pval)
cat("SigClust whole data:", round(out$sig_all, 4), "\n")

# pairwise, using the published labels (CI of given labels vs null optimum)
lv <- levels(cl); prs <- combn(lv, 2, simplify = FALSE)
out$sig_pair <- do.call(rbind, lapply(prs, function(p) {
  i <- cl %in% p
  s <- sigclust(X[i, ], nsim = 1000, labflag = 1, label = as.integer(cl[i] == p[1]) + 1, icovest = 1)
  data.frame(pair = paste(p, collapse = " vs "), n = sum(i), CI = s@xcindex,
             null_CI_median = median(s@simcindex), p_norm = s@pvalnorm, p_emp = s@pval)
}))
print(out$sig_pair)

# dip test on PCs 1-5
pc <- prcomp(X, center = TRUE, scale. = FALSE)
out$dip <- do.call(rbind, lapply(1:5, function(j) {
  d <- dip.test(pc$x[, j])
  data.frame(PC = j, var_pct = 100 * pc$sdev[j]^2 / sum(pc$sdev^2), D = unname(d$statistic), p = d$p.value)
}))
print(out$dip)
out$pc12 <- pc$x[, 1:2]
out$sig_all_sim <- sc@simcindex
saveRDS(out, part)
}

# M3C: consensus k-means with Monte Carlo reference (cluster-free) datasets
# M3C mangles non-syntactic sample IDs ("-1003029293") and then fails to find them
Xm <- t(X); colnames(Xm) <- paste0("S", seq_len(ncol(Xm)))
m3 <- M3C(Xm, cores = 16, iters = 25, maxK = 8, repsref = 100, repsreal = 100,
          clusteralg = "km", ref_method = "reverse-pca", seed = 123,
          objective = "PAC", removeplots = TRUE, silent = TRUE)
out$m3c <- m3$scores
out$m3c_k3 <- m3$realdataresults[[3]]$assignments
out$m3c_cons3 <- m3$realdataresults[[3]]$consensus_matrix
print(m3$scores)
saveRDS(out, "audit/out/10_clusterability.rds")
cat("done\n")
