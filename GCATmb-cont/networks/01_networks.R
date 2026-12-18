# Co-abundance networks at six taxonomic ranks, positive and negative associations beyond chance, and communities.
# (1) aggregate batch-corrected counts to the rank; keep taxa with mean relative abundance >= 0.05% and > 0.01% in >= 50% of participants;
#     the rest pooled as "other" so the CLR is taken over the whole composition; CLR residualised on batch and log DNA yield (technical)
# (2) marginal network: Pearson correlation of residual CLR. Null = permutation-renormalisation (each taxon's counts permuted independently,
#     CLR recomputed), so the compositional artefact (CLR correlations are pushed towards -1/p) sits in the null, not in the edges.
#     Edge = BH q < 0.001 against the null AND |r| >= 0.2 AND 95% bootstrap interval excludes 0. |r| >= 0.2 is an effect-size floor:
#     with n = 1,292 even |r| = 0.1 is "significant".
# (3) conditional network: partial correlations (inverse of the CLR correlation matrix), i.e. links not explained by the other taxa.
#     n (1,292) >> p (<= 182), so no penalised graphical lasso (SPIEC-EASI) is needed; the CLR covariance of the full composition
#     (kept taxa + "other") is singular, so its Moore-Penrose inverse is used (SPIEC-EASI rationale: CLR precision ~ basis precision).
#     Residual closure bias (few parts) is handled by testing against the same permutation-renormalisation null. Direct edge = BH q < 0.001 vs null AND |pcor| >= 0.1 AND pcor on the same side of the null mean.
# (4) communities: Leiden (modularity) on the positive marginal network; modularity vs degree-preserving rewiring; stability by bootstrap
# (5) phylogenetic assortativity of edges, cross-rank concordance, community scores vs the gradients G1-G3 and H
suppressMessages({library(data.table); library(igraph); library(parallel); library(mclust)})
source("reanalysis/00_covars.R")
set.seed(2041)
NC <- 24; B <- 200; NPERM <- 200; RMIN <- 0.2; PMIN <- 0.1; QMAX <- 1e-3
core <- readRDS("audit/out/02_core.rds"); d <- readRDS("reanalysis/out/01_dat.rds"); ax <- readRDS("reanalysis/out/02d_axes.rds")
lin <- read.csv("networks/out/00_lineage.csv", stringsAsFactors = FALSE); cv <- mkcov(d)
S <- ax$S[, c("G1", "G2", "G3")]; H <- (S[, "G1"] - S[, "G3"]) / sqrt(2); S <- cbind(S, H = H / sd(H))
ranks <- c("Phylum", "Class", "Order", "Family", "Genus", "Species")
n <- nrow(core$otu)
# technical covariates removed from CLR before correlating (data already batch-corrected; this is a safeguard)
dna <- cv$dna_log; dna[is.na(dna)] <- mean(dna, na.rm = TRUE)
Z <- cbind(1, batch = as.integer(d$batch == "B2"), dna)
resid <- function(X) X - Z %*% qr.coef(qr(Z), X)
clr <- function(A) { L <- log(A + 1); L - rowMeans(L) }
prep <- function(A, keep, other = FALSE) { X <- resid(clr(cbind(A[, keep, drop = FALSE], other = rowSums(A[, !keep, drop = FALSE]))))
  if (other) X else X[, colnames(X) != "other", drop = FALSE] }

## Leiden on positive edges with r >= thr; isolated nodes and singletons -> community 0; best modularity of 20 starts
comm <- function(R, thr = RMIN, nstart = 20) {
  A <- R * (R >= thr); diag(A) <- 0
  g <- graph_from_adjacency_matrix(A, mode = "undirected", weighted = TRUE)
  if (ecount(g) == 0) return(list(m = setNames(rep(0, nrow(R)), rownames(R)), Q = NA, g = g))
  best <- NULL
  for (s in seq_len(nstart)) { set.seed(s); cl <- cluster_leiden(g, objective_function = "modularity", weights = E(g)$weight, n_iterations = -1)
    if (is.null(best) || modularity(g, membership(cl), weights = E(g)$weight) > best$Q) best <- list(m = membership(cl), Q = modularity(g, membership(cl), weights = E(g)$weight)) }
  m <- best$m; tb <- table(m); m[m %in% as.integer(names(tb)[tb == 1])] <- 0
  # relabel by size (1 = largest)
  sz <- sort(table(m[m > 0]), decreasing = TRUE); m2 <- match(m, as.integer(names(sz))); m2[is.na(m2)] <- 0
  list(m = setNames(m2, rownames(R)), Q = best$Q, g = g)
}

abind2 <- function(a, b) array(c(a, b), c(dim(a), 2))
# partial correlations among kept taxa from the pseudo-inverse of the full CLR covariance (last column = "other")
pcor <- function(Xo) { W <- MASS::ginv(cov(Xo)); P <- -cov2cor(W); diag(P) <- 1; k <- ncol(Xo) - 1; P[1:k, 1:k] }

res <- list()
for (rk in ranks) {
  cat("\n==", rk, "==\n")
  A <- t(rowsum(t(core$otu), lin[[rk]][match(colnames(core$otu), lin$Species)]))
  Rel <- A / rowSums(A)
  keep <- colMeans(Rel) >= 5e-4 & colMeans(Rel > 1e-4) >= .5
  X <- prep(A, keep); p <- ncol(X); tx <- colnames(X)
  R <- cor(X)
  # permutation-renormalisation null: Fisher z of each pair across permutations
  # (null array: [, , 1] marginal r, [, , 2] partial r; Fisher z)
  nul <- simplify2array(mclapply(seq_len(NPERM), function(i) { set.seed(1000 + i); Ap <- apply(A, 2, sample); Xo <- prep(Ap, keep, TRUE)
    atanh(pmin(abind2(cor(Xo[, -ncol(Xo)]), pcor(Xo)), .999999)) }, mc.cores = NC))
  mu0 <- apply(nul[, , 1, ], 1:2, mean); sd0 <- apply(nul[, , 1, ], 1:2, sd)
  mp0 <- apply(nul[, , 2, ], 1:2, mean); sp0 <- apply(nul[, , 2, ], 1:2, sd)
  zz <- (atanh(pmin(R, .999999)) - mu0) / sd0; pv <- 2 * pnorm(-abs(zz))
  # bootstrap of participants
  bt <- simplify2array(mclapply(seq_len(B), function(i) { set.seed(5000 + i); cor(X[sample(n, n, TRUE), ]) }, mc.cores = NC))
  lo <- apply(bt, 1:2, quantile, .025); hi <- apply(bt, 1:2, quantile, .975)
  ut <- which(upper.tri(R), arr.ind = TRUE)
  ed <- data.table(a = tx[ut[, 1]], b = tx[ut[, 2]], r = R[ut], null_mean = tanh(mu0[ut]), null_sd = sd0[ut], z = zz[ut], p = pv[ut], lo = lo[ut], hi = hi[ut])
  ed[, q := p.adjust(p, "BH")]
  ed[, edge := q < QMAX & abs(r) >= RMIN & sign(lo) == sign(hi) & sign(r) == sign(r - null_mean)]
  cat(p, "taxa;", nrow(ed), "pairs; null mean r =", round(mean(ed$null_mean), 3), "; edges +", ed[edge & r > 0, .N], "/ -", ed[edge & r < 0, .N],
      "; q<0.001 regardless of |r|:", ed[q < QMAX, .N], "\n")

  # conditional network
  PR <- pcor(prep(A, keep, TRUE)); dimnames(PR) <- dimnames(R); zp <- (atanh(PR) - mp0) / sp0
  ed[, pcor_raw := PR[ut]]; ed[, pcor_null := tanh(mp0[ut])]; ed[, q_pcor := p.adjust(2 * pnorm(-abs(zp[ut])), "BH")]
  ed[, pcor := fifelse(q_pcor < QMAX & abs(pcor_raw) >= PMIN & sign(pcor_raw) == sign(pcor_raw - pcor_null), pcor_raw, 0)]
  Pd <- matrix(0, p, p, dimnames = list(tx, tx)); Pd[ut] <- ed$pcor; Pd <- Pd + t(Pd); diag(Pd) <- 1
  cat("partial r null mean", round(mean(ed$pcor_null), 3), "; direct edges +", ed[pcor > 0, .N], "/ -", ed[pcor < 0, .N], "\n")

  # communities on the edge-filtered positive network
  Re <- R; Re[!(abs(R) >= RMIN)] <- 0
  Ee <- matrix(FALSE, p, p, dimnames = list(tx, tx)); Ee[cbind(match(ed[edge == TRUE, a], tx), match(ed[edge == TRUE, b], tx))] <- TRUE; Ee <- Ee | t(Ee)
  Rf <- R * Ee
  cm <- comm(Rf, thr = 1e-9)
  # modularity null: degree-preserving rewiring of the positive graph, weights shuffled
  g <- cm$g; Qnull <- if (ecount(g) > 3) unlist(mclapply(1:100, function(i) { set.seed(9000 + i); gr <- rewire(g, keeping_degseq(niter = 20 * ecount(g)))
    E(gr)$weight <- sample(E(g)$weight); max(sapply(1:5, function(s) { set.seed(s); modularity(gr, membership(cluster_leiden(gr, objective_function = "modularity", weights = E(gr)$weight, n_iterations = -1)), weights = E(gr)$weight) })) }, mc.cores = NC)) else NA
  # bootstrap stability of communities (bootstrap r, same |r| floor, positive edges)
  bm <- simplify2array(mclapply(seq_len(min(B, 100)), function(i) comm(bt[, , i] * (abs(bt[, , i]) >= RMIN), thr = 1e-9, nstart = 5)$m, mc.cores = NC))
  co <- matrix(0, p, p, dimnames = list(tx, tx)); for (i in seq_len(ncol(bm))) co <- co + outer(bm[, i], bm[, i], "==") * outer(bm[, i] > 0, bm[, i] > 0)
  co <- co / ncol(bm)
  ari <- apply(bm, 2, function(m) adjustedRandIndex(m, cm$m))
  stab <- sapply(seq_len(p), function(i) { s <- which(cm$m == cm$m[i] & seq_len(p) != i); if (cm$m[i] == 0 || !length(s)) NA else mean(co[i, s]) })
  # conditional-network communities, for comparison
  cmc <- comm(Pd, thr = 1e-9)
  cat("communities:", max(cm$m), "; Q =", round(cm$Q, 3), "; null Q =", round(mean(Qnull), 3), "+-", round(sd(Qnull), 3),
      "; bootstrap ARI median", round(median(ari), 2), "; ARI marginal vs conditional", round(adjustedRandIndex(cm$m, cmc$m), 2), "\n")

  # node table: abundance, lineage, degree, hub roles (within-module z, participation; Guimera & Amaral 2005), gradient correlations
  li <- unique(lin[, ranks[seq_len(match(rk, ranks))], drop = FALSE]); li <- li[match(tx, li[[rk]]), , drop = FALSE]
  pos <- Rf * (Rf > 0); neg <- -Rf * (Rf < 0)
  kin <- sapply(seq_len(p), function(i) sum(pos[i, cm$m == cm$m[i] & cm$m > 0]))
  zw <- ave(kin, cm$m, FUN = function(x) if (length(x) > 1 && sd(x) > 0) (x - mean(x)) / sd(x) else 0); zw[cm$m == 0] <- NA
  Pc <- 1 - sapply(seq_len(p), function(i) { k <- sum(pos[i, ]); if (k == 0) NA else sum(tapply(pos[i, ], cm$m, sum)^2) / k^2 })
  gpos <- graph_from_adjacency_matrix(pos, mode = "undirected", weighted = TRUE); E(gpos)$weight <- 1 - E(gpos)$weight
  nd <- data.table(taxon = tx, li[, setdiff(names(li), rk), drop = FALSE], mean_pct = 100 * colMeans(Rel[, tx]), prev = colMeans(Rel[, tx] > 1e-4),
                   community = cm$m, stability = stab, community_cond = cmc$m,
                   deg_pos = rowSums(pos > 0), deg_neg = rowSums(neg > 0), strength_pos = rowSums(pos), strength_neg = rowSums(neg),
                   betweenness = betweenness(gpos, normalized = TRUE), within_z = zw, participation = Pc,
                   deg_direct_pos = rowSums(Pd > 0) - 1, deg_direct_neg = rowSums(Pd < 0))
  nd[, role := fifelse(is.na(within_z), "unassigned", fifelse(within_z >= 2.5, "module hub", fifelse(participation > .62, "connector", "peripheral")))]
  for (k in colnames(S)) nd[, (paste0("r_", k)) := as.numeric(cor(X, S[, k]))]

  # community scores (mean standardised residual CLR of members) vs gradients
  cs <- if (max(cm$m) > 0) sapply(seq_len(max(cm$m)), function(k) rowMeans(scale(X[, cm$m == k, drop = FALSE]))) else NULL
  if (!is.null(cs)) { cs <- matrix(cs, nrow = n); colnames(cs) <- paste0("C", seq_len(ncol(cs))) }
  cg <- if (!is.null(cs)) cor(cs, S) else NULL
  # between-community mean r (negative = antagonistic blocks)
  K <- max(cm$m); bmr <- if (K > 1) outer(seq_len(K), seq_len(K), Vectorize(function(i, j) { if (i == j) { x <- R[cm$m == i, cm$m == i]; mean(x[upper.tri(x)]) } else mean(R[cm$m == i, cm$m == j]) })) else NULL
  bneg <- if (K > 1) outer(seq_len(K), seq_len(K), Vectorize(function(i, j) sum(Rf[cm$m == i, cm$m == j] < 0) / ifelse(i == j, 2, 1))) else NULL

  # phylogenetic assortativity: share of edges joining taxa of the same higher rank vs label permutation
  up <- setdiff(names(li), rk)
  asr <- rbindlist(lapply(up, function(u) { lab <- li[[u]]
    rbindlist(lapply(c("positive", "negative", "direct positive"), function(ty) {
      e <- switch(ty, positive = ed[edge & r > 0], negative = ed[edge & r < 0], `direct positive` = ed[pcor > 0])
      if (nrow(e) < 5) return(NULL)
      ia <- match(e$a, tx); ib <- match(e$b, tx); obs <- mean(lab[ia] == lab[ib])
      nl <- replicate(2000, { l2 <- sample(lab); mean(l2[ia] == l2[ib]) })
      data.table(level = rk, by = u, type = ty, n_edges = nrow(e), obs = obs, exp = mean(nl), ratio = obs / mean(nl), p = (1 + sum(nl >= obs)) / 2001, p_low = (1 + sum(nl <= obs)) / 2001) })) }))

  res[[rk]] <- list(tx = tx, R = R, P = Pd, X = X, ed = ed, nd = nd, Q = cm$Q, Qnull = Qnull, ari_boot = ari, coassign = co,
                    ari_cond = adjustedRandIndex(cm$m, cmc$m), cs = cs, cg = cg, bmr = bmr, bneg = bneg, asr = asr)
  fwrite(ed[edge | pcor != 0], sprintf("networks/out/01_edges_%s.csv", rk))
  fwrite(nd, sprintf("networks/out/01_nodes_%s.csv", rk))
}

## Align community labels and colours across ranks, with genus as the reference (C1-C5).
## Overlap = mean-abundance-weighted share of a community's species (via lineage) that falls in each genus community.
## Finer rank (species): many-to-one, each community takes the label of its best genus match (>= 25% share); splits get
##   suffixes (C4a, C4b, ...) in shades of the genus colour, ordered by abundance.
## Coarser ranks: their communities merge genus communities, so the label lists every genus community with >= 25% share
##   ("C1+4"), coloured by the largest; communities with < 3 taxa are not aligned.
## Unmatched communities get neutral labels N1, N2, ...
## Internal ids are renumbered to label order (nd$community, cs, cg, bmr, bneg permuted accordingly).
ref <- "Genus"; gpal <- c("#e6a23c", "#2e9e6a", "#3b6fd1", "#c2477d", "#7a5bc7")
npal <- c("#8c8c8c", "#a6896b", "#6b8ca6", "#9a7aa0", "#7d9a6b")
shade <- function(col, k) { if (k == 1) return(col); f <- c(0, .45, -.3, .65, -.5, .8)[seq_len(k)]
  sapply(f, function(x) { v <- col2rgb(col)[, 1]; v <- if (x >= 0) v + (255 - v) * x else v * (1 + x); rgb(v[1], v[2], v[3], maxColorValue = 255) }) }
wsp <- colMeans(core$otu / rowSums(core$otu))[lin$Species]
memb <- function(rk) { nd <- res[[rk]]$nd; m <- nd$community[match(lin[[rk]], nd$taxon)]; m[m == 0] <- NA; m }
abund <- function(rk, k) sum(res[[rk]]$nd[community == k, mean_pct])
align <- function(rk) {
  nd <- res[[rk]]$nd; K <- max(nd$community); if (K == 0) return(NULL)
  a <- memb(rk); g <- memb(ref); ok <- !is.na(a) & !is.na(g)
  M <- matrix(0, K, 5); tb <- tapply(wsp[ok], list(a[ok], g[ok]), sum); tb[is.na(tb)] <- 0
  M[as.integer(rownames(tb)), as.integer(colnames(tb))] <- tb; M <- M / pmax(rowSums(M), 1e-12)
  sz <- tabulate(nd$community, K)
  cm <- data.table(old = seq_len(K), n = sz, pct = sapply(seq_len(K), function(k) abund(rk, k)), best = max.col(M, "first"), share = apply(M, 1, max))
  cm[, comp := sapply(old, function(k) paste(sprintf("C%d %.0f%%", seq_len(5), 100 * M[k, ])[M[k, ] >= .05], collapse = ", "))]
  if (rk == ref) { cm[, `:=`(label = paste0("C", old), colour = gpal[old])]; cm[, key := old] }
  else if (match(rk, ranks) > match(ref, ranks)) {
    cm[, matched := share >= .25]
    cm[matched == TRUE, ord := rank(-pct, ties.method = "first"), by = best]
    cm[matched == TRUE, nsub := .N, by = best]
    cm[matched == TRUE, label := ifelse(nsub == 1, paste0("C", best), paste0("C", best, letters[ord]))]
    cm[matched == TRUE, colour := shade(gpal[best[1]], nsub[1])[ord], by = best]
    cm[matched == TRUE, key := best * 100 + ord]
  } else {
    cm[, matched := n >= 3 & share >= .25]
    cm[matched == TRUE, label := sapply(old, function(k) paste0("C", paste(which(M[k, ] >= .25), collapse = "+")))]
    cm[matched == TRUE, colour := gpal[best]]; cm[matched == TRUE, key := best * 100 + seq_len(.N)]
  }
  if (rk != ref) { um <- cm[matched == FALSE | is.na(matched), which = TRUE]
    if (length(um)) { o <- um[order(-cm$pct[um])]; cm[o, `:=`(label = paste0("N", seq_along(o)), colour = npal[(seq_along(o) - 1) %% 5 + 1], key = 1e4 + seq_along(o))] } }
  cm[, new := rank(key, ties.method = "first")]
  cm[order(new)]
}
for (rk in ranks) { cm <- align(rk); if (is.null(cm)) next
  r <- res[[rk]]; p <- setNames(cm$new, cm$old); inv <- cm$old[order(cm$new)]
  r$nd[community > 0, community := p[as.character(community)]]
  if (!is.null(r$cs)) { r$cs <- r$cs[, inv, drop = FALSE]; colnames(r$cs) <- cm$label[order(cm$new)] }
  if (!is.null(r$cg)) { r$cg <- r$cg[inv, , drop = FALSE]; rownames(r$cg) <- cm$label[order(cm$new)] }
  if (!is.null(r$bmr)) { r$bmr <- r$bmr[inv, inv]; dimnames(r$bmr) <- rep(list(cm$label[order(cm$new)]), 2); r$bneg <- r$bneg[inv, inv] }
  r$cmap <- cm[, .(id = new, label, colour, n, mean_pct = pct, genus_match = comp)]
  r$nd[, community_label := c("none", r$cmap$label)[community + 1]]
  res[[rk]] <- r; fwrite(r$nd, sprintf("networks/out/01_nodes_%s.csv", rk))
  cat("\n", rk, "communities aligned to genus:\n"); print(r$cmap)
}

## one fixed layout per rank (Fruchterman-Reingold on positive edges), shared by every static and interactive map.
## Community-aware weights (within x4, between x0.3) so each community occupies its own region and the hulls do not overlap.
## Genus is laid out first; every other rank starts from its taxa's genus positions (abundance-weighted mean of member genera)
## and is then rotated/reflected/scaled onto them (Procrustes), so all ranks share the genus orientation.
fr <- function(r, init = NULL) { ep <- r$ed[edge & r > 0]; cm <- setNames(r$nd$community, r$nd$taxon)
  ep[, w := r^2 * ifelse(cm[a] == cm[b] & cm[a] > 0, 4, .3)]
  g <- graph_from_data_frame(ep[, .(a, b, w)], directed = FALSE, vertices = r$tx); set.seed(7)
  lay <- layout_with_fr(g, coords = init, weights = if (ecount(g)) E(g)$w * 3 else NULL, niter = 3000); dimnames(lay) <- list(r$tx, c("x", "y")); lay }
procrustes <- function(Y, X, w) { ok <- !is.na(X[, 1]); w <- w[ok] / sum(w[ok]); Yo <- Y[ok, ]; Xo <- X[ok, ]
  my <- colSums(Yo * w); mx <- colSums(Xo * w); Yc <- sweep(Yo, 2, my); Xc <- sweep(Xo, 2, mx)
  s <- svd(t(Xc * w) %*% Yc); Rm <- s$v %*% t(s$u); sc <- sum(s$d) / sum(w * Yc^2)
  out <- sweep(sweep(Y, 2, my) %*% Rm * sc, 2, mx, "+"); dimnames(out) <- dimnames(Y); out }
res[[ref]]$layout <- fr(res[[ref]]); GL <- res[[ref]]$layout
gpos <- GL[match(lin$Genus, rownames(GL)), , drop = FALSE]
for (rk in setdiff(ranks, ref)) { r <- res[[rk]]
  anc <- t(sapply(r$tx, function(t) { i <- which(lin[[rk]] == t & !is.na(gpos[, 1])); if (!length(i)) c(NA, NA) else colSums(gpos[i, , drop = FALSE] * wsp[i]) / sum(wsp[i]) }))
  set.seed(8); init <- anc; miss <- is.na(init[, 1]); init[miss, ] <- matrix(rnorm(2 * sum(miss), sd = sd(GL)), ncol = 2)
  init <- init + matrix(rnorm(length(init), sd = sd(GL) * .05), ncol = 2)  # separate taxa sharing a genus
  res[[rk]]$layout <- procrustes(fr(r, init), anc, r$nd$mean_pct) }

## cross-rank concordance: does the community of a child taxon match the community of its parent?
cross <- rbindlist(lapply(2:length(ranks), function(i) { ch <- ranks[i]; pa <- ranks[i - 1]
  ndc <- res[[ch]]$nd; ndp <- res[[pa]]$nd; m <- ndc[get(pa) %in% ndp$taxon & community > 0]
  if (nrow(m) < 3) return(NULL)
  pc <- ndp$community[match(m[[pa]], ndp$taxon)]; ok <- pc > 0
  data.table(child = ch, parent = pa, n = sum(ok), ARI = adjustedRandIndex(m$community[ok], pc[ok])) }))
cat("\ncross-rank ARI (child community vs parent's community):\n"); print(cross, digits = 2)

summ <- rbindlist(lapply(ranks, function(rk) { r <- res[[rk]]; e <- r$ed
  data.table(level = rk, taxa = length(r$tx), pairs = nrow(e), edges_pos = e[edge & r > 0, .N], edges_neg = e[edge & r < 0, .N],
             density = e[edge == TRUE, .N] / nrow(e), sig_any_r = e[q < QMAX, .N], direct_pos = e[pcor > 0, .N], direct_neg = e[pcor < 0, .N],
             both_pos = e[edge & r > 0 & pcor > 0, .N], both_neg = e[edge & r < 0 & pcor < 0, .N],
             communities = max(r$nd$community), unassigned = sum(r$nd$community == 0), Q = r$Q, Q_null = mean(r$Qnull), Q_null_sd = sd(r$Qnull),
             ARI_boot = median(r$ari_boot), ARI_cond = r$ari_cond) }))
print(summ, digits = 3)
fwrite(summ, "networks/out/01_summary.csv"); fwrite(rbindlist(lapply(res, `[[`, "asr")), "networks/out/01_assortativity.csv"); fwrite(cross, "networks/out/01_cross_rank.csv")
saveRDS(list(res = lapply(res, function(r) r[names(r) != "X"]), summ = summ, cross = cross, S = S), "networks/out/01_networks.rds")
