# Phase D1: define the three reproducible gradients (varimax k=3 on species CLR), name them from markers,
# test unimodality, relate them to agy's Dim1/Dim2 and the v6 clusters, and check robustness to representation
# (genus CLR, prevalence filters 1%/25%, age/sex-residualised CLR, Bray-Curtis PCoA).
suppressMessages({library(zCompositions); library(vegan); library(diptest)})
core <- readRDS("audit/out/02_core.rds"); d <- readRDS("reanalysis/out/01_dat.rds")
axes3 <- function(X, k = 3) { p <- prcomp(X); L <- p$rotation[, 1:k] %*% diag(p$sdev[1:k]); v <- varimax(L)
  S <- scale(p$x[, 1:k] %*% diag(1 / p$sdev[1:k]) %*% v$rotmat)          # standardised rotated scores
  list(S = S, L = unclass(v$loadings), ve = colSums(unclass(v$loadings)^2) / sum(p$sdev^2)) }
a <- axes3(core$clr)
gmap <- read.csv("reanalysis/out/00_genus_map.csv"); gen_of <- function(sp) gmap$Genus[match(sp, gmap$species)]   # lineage genus (00_genus_map.R)
rel <- core$otu / rowSums(core$otu); genus <- gen_of(colnames(rel))
gs <- function(g) rowSums(rel[, genus %in% g, drop = FALSE])
mk <- data.frame(richness = rowSums(core$otu > 0), shannon = vegan::diversity(core$otu, "shannon"),
  log_Prev_Bact = log10((gs("Prevotella") + 1e-5) / (gs(c("Bacteroides", "Phocaeicola")) + 1e-5)),
  Prevotella = gs("Prevotella"), Bacteroides_Phocaeicola = gs(c("Bacteroides", "Phocaeicola")),
  Faecalibacterium = gs("Faecalibacterium"), Methanobrevibacter = gs("Methanobrevibacter"), Akkermansia = gs("Akkermansia"),
  Bifidobacterium = gs("Bifidobacterium"), Enterocloster = gs("Enterocloster"), Ruminococcus = gs(c("Ruminococcus", "Ruminococcus_E")),
  Streptococcus = gs("Streptococcus"), Veillonella = gs("Veillonella"), Escherichia = gs("Escherichia"),
  bristol = d$bristol, log_depth = d$log_depth)
r <- cor(a$S, mk, method = "spearman", use = "pairwise")
# name/orient: axis most correlated with richness = Richness (positive = richer); with Prev/Bact = Prevotella (positive = Prevotella)
iR <- which.max(abs(r[, "richness"])); iP <- setdiff(1:3, iR)[which.max(abs(r[setdiff(1:3, iR), "log_Prev_Bact"]))]; i3 <- setdiff(1:3, c(iR, iP))
o <- c(iR, iP, i3); S <- a$S[, o]; L <- a$L[, o]; ve <- a$ve[o]
sg <- sign(c(r[iR, "richness"], r[iP, "log_Prev_Bact"], r[i3, "Bacteroides_Phocaeicola"])); S <- sweep(S, 2, sg, "*"); L <- sweep(L, 2, sg, "*")
colnames(S) <- colnames(L) <- c("G1", "G2", "G3")
cat("variance % per rotated axis:", round(100 * ve, 2), "\n")
print(round(cor(S, mk, method = "spearman", use = "pairwise"), 2))
for (k in 1:3) { l <- sort(L[, k]); cat("==", colnames(L)[k], "negative pole:\n"); print(round(head(l, 12), 3)); cat("positive pole:\n"); print(round(tail(l, 12), 3)) }
# genus-level aggregate loading (sum of species loadings by genus, top)
gl <- rowsum(L, gen_of(rownames(L)))
for (k in 1:3) { v <- sort(gl[, k]); cat("== genus sums", k, ":\n"); print(round(c(head(v, 8), tail(v, 8)), 2)) }
# unimodality
cat("dip test p:", sapply(1:3, function(k) signif(dip.test(S[, k])$p.value, 3)), "\n")
# agy Dim1/Dim2 (varimax k=2) and v6 clusters
a2 <- axes3(core$clr, 2)
cat("cor G vs agy-style 2-axis scores:\n"); print(round(cor(S, a2$S), 2))
cat("R2 of each G on PC1-2:", round(sapply(1:3, function(k) summary(lm(S[, k] ~ prcomp(core$clr)$x[, 1:2]))$r.squared), 3), "\n")
print(aggregate(S, list(cluster = core$cl), function(z) round(mean(z), 2)))
cat("R2 of G1-3 explained by v6 clusters:", round(sapply(1:3, function(k) summary(lm(S[, k] ~ core$cl))$r.squared), 3), "\n")
cat("cluster predicted from G1-3 (multinomial LDA accuracy):", round(mean(MASS::lda(core$cl ~ S, CV = TRUE)$class == core$cl), 3), "\n")
# robustness to representation
clr_of <- function(M) { Z <- cmultRepl(M, method = "CZM", output = "p-counts", z.warning = 1, suppress.print = TRUE); Lg <- log(Z); Lg - rowMeans(Lg) }
prev <- colMeans(rel >= 0.001)
G <- t(rowsum(t(rel), genus)); G <- G[, colMeans(G > 0) >= 0.5 & colMeans(G) >= 1e-4]
reps <- list(residual_age_sex = core$res, genus_clr = clr_of(G), species_prev1pct = clr_of(rel[, prev >= 0.01]),
             species_prev25pct = clr_of(rel[, prev >= 0.25]))
rob <- t(sapply(reps, function(X) { s <- axes3(X)$S; C <- abs(cor(S, s)); apply(C, 1, max) }))
bc <- cmdscale(vegdist(rel[, prev >= 0.05], "bray"), k = 3)
rob <- rbind(rob, bray_curtis_pcoa_cancor = cancor(S, bc)$cor)
cat("robustness: best |r| of each G with the k=3 axes of alternative representations (Bray-Curtis row = canonical r):\n"); print(round(rob, 3))
cat("ncol reps:", sapply(reps, ncol), "\n")
saveRDS(list(S = S, L = L, ve = ve, mk = mk, rob = rob, a2 = a2$S), "reanalysis/out/02d_axes.rds")
write.csv(data.frame(species = rownames(L), L), "reanalysis/out/02d_species_loadings_G1-3.csv", row.names = FALSE)
