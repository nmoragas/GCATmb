# Phase J: what G2 captures (Prevotella carriage, bimodality, variance explained by Prevotella / Bacteroides); numbers quoted in the exploration gallery
suppressMessages(library(zCompositions))
core <- readRDS("audit/out/02_core.rds"); ax <- readRDS("reanalysis/out/02d_axes.rds"); S <- ax$S
gmap <- read.csv("reanalysis/out/00_genus_map.csv"); rel <- core$otu / rowSums(core$otu)
G <- t(rowsum(t(rel), gmap$Genus[match(colnames(rel), gmap$species)]))
pv <- G[, "Prevotella"]; bc <- G[, "Bacteroides"] + G[, "Phocaeicola"]
cat("Prevotella rel. abundance quantiles:\n"); print(round(quantile(pv, c(.1,.25,.5,.75,.9,.95)), 4))
cat("share with Prevotella >1%:", round(mean(pv > .01), 3), " >5%:", round(mean(pv > .05), 3), "\n")
h <- hist(log10(pv + 1e-6), breaks = 30, plot = FALSE); cat("log10 Prevotella histogram counts:\n"); print(setNames(h$counts, round(h$mids, 1)))
car <- pv > .01
cat("G2 mean by Prevotella carriage (>1%):", round(tapply(S[, "G2"], car, mean), 2), "  R2:", round(summary(lm(S[, "G2"] ~ car))$r.squared, 3), "\n")
lp <- log10(pv + 1e-5); lb <- log10(bc + 1e-5)
cat("R2 of G2 on log Prevotella:", round(summary(lm(S[, "G2"] ~ lp))$r.squared, 3), " + log Bacteroides/Phocaeicola:", round(summary(lm(S[, "G2"] ~ lp + lb))$r.squared, 3), "\n")
cat("R2 of G3 on log Bacteroides/Phocaeicola:", round(summary(lm(S[, "G3"] ~ lb))$r.squared, 3), "\n")
cat("G2 within non-carriers (Prevotella<=1%): SD", round(sd(S[!car, "G2"]), 2), " within carriers:", round(sd(S[car, "G2"]), 2), "\n")
r <- cor(log(G[, colMeans(G) > 1e-3] + 1e-6), S[, "G2"], method = "spearman")[, 1]
cat("genera most correlated with G2:\n"); print(round(head(r[order(-abs(r))], 14), 2))
