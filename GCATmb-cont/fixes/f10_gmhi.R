# GMHI (Table 2 row, Results/Discussion), corrected.
# Fix: the rename for Clostridium hathewayi targeted "Hungatella_A_hathewayi_A", which does not exist in the GCAT
# table, so one health-scarce species was dropped (27 instead of 28 detected). The original code is reproduced
# exactly and then rerun with the name found in the data; GMHI constants (MH'=7, MN'=31) as in Gupta 2020.
suppressMessages({library(phyloseq)})
P <- "/mnt/nas-0/hydra/ubs/shared/projects/microbiome/GCATmb"
ps <- readRDS(file.path(P, "1_preprocessing/6_post_kraken/GCAT_phyloseqobject_BEC_net.rds"))
MH <- scan(file.path(P, "6_clusters/MH_species.txt"), what = "", sep = "\n", quiet = TRUE)
MN <- scan(file.path(P, "6_clusters/MN_species.txt"), what = "", sep = "\n", quiet = TRUE)
sp <- as.data.frame(otu_table(ps)); if (!taxa_are_rows(ps)) sp <- as.data.frame(t(sp))
sp <- sp[!grepl("unclassified|virus", rownames(sp)), ]
sp <- sweep(sp, 2, colSums(sp), "/"); sp[sp < 1e-5] <- 0
nm0 <- paste0("s__", sapply(strsplit(rownames(sp), ";"), function(x) tail(x, 1)))
ren <- c(Enterocloster_asparagiformis = "Clostridium_asparagiforme", Enterocloster_bolteae = "Clostridium_bolteae",
  Enterocloster_citroniae = "Clostridium_citroniae", Enterocloster_clostridioformis = "Clostridium_clostridioforme",
  Hungatella_A_hathewayi_A = "Clostridium_hathewayi", Erysipelatoclostridium_ramosum = "Clostridium_ramosum",
  Ligilactobacillus_salivarius = "Lactobacillus_salivarius", Ruminococcus_B_gnavus = "Ruminococcus_gnavus",
  Bulleidia_moorei = "Solobacterium_moorei", Streptococcus_infantis_I = "Streptococcus_infantis", Streptococcus_sanguinis_H = "Streptococcus_sanguinis")
gmhi <- function(ren) {
  nm <- nm0; for (k in names(ren)) nm[nm == paste0("s__", k)] <- paste0("s__", ren[[k]])
  a <- function(x) -sum(log(x[x > 0]) * x[x > 0])
  mh <- sp[nm %in% MH, ]; mn <- sp[nm %in% MN, ]
  psi_mh <- colSums(mh > 0) / 7 * apply(mh, 2, a); psi_mn <- colSums(mn > 0) / 31 * apply(mn, 2, a)
  list(g = log10((psi_mh + 1e-5) / (psi_mn + 1e-5)), n_mh = sum(nm %in% MH), n_mn = sum(nm %in% MN)) }
cat("hathewayi names in data:", grep("hathewayi", nm0, value = TRUE), "\n")
v6 <- gmhi(ren)
ren2 <- ren; names(ren2)[names(ren2) == "Hungatella_A_hathewayi_A"] <- sub("s__", "", grep("hathewayi", nm0, value = TRUE)[1])
fx <- gmhi(ren2)
saved <- readRDS(file.path(P, "6_clusters/GMHI_score_inGCAT.rds"))
core <- readRDS("audit/out/02_core.rds"); cl <- factor(core$cl, labels = c("HD", "ID", "LD")); ids <- rownames(core$clr)
cat("reproduces saved GMHI:", isTRUE(all.equal(unname(v6$g[ids]), saved[ids, "GMHI"])), "\n")
cat("species detected v6:", v6$n_mh, "/", v6$n_mn, "  fixed:", fx$n_mh, "/", fx$n_mn, "\n")
ms <- function(g) tapply(g[ids], cl, function(v) sprintf("%.2f ± %.2f", mean(v), sd(v)))
res <- rbind(v6 = ms(v6$g), fixed = ms(fx$g))
kw <- c(v6 = kruskal.test(v6$g[ids] ~ cl)$p.value, fixed = kruskal.test(fx$g[ids] ~ cl)$p.value)
pw <- pairwise.wilcox.test(fx$g[ids], cl, p.adjust.method = "BH")$p.value
saveRDS(list(by_cluster = res, kw = kw, pairwise_fixed = pw, cor = cor(v6$g[ids], fx$g[ids]), n = rbind(v6 = c(v6$n_mh, v6$n_mn), fixed = c(fx$n_mh, fx$n_mn))),
        "fixes/out/f10_gmhi.rds")
print(res); print(signif(kw, 3)); print(signif(pw, 3)); cat("cor v6 vs fixed:", round(cor(v6$g[ids], fx$g[ids]), 4), "\n")
