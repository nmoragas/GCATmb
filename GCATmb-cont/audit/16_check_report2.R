# Independent check of selected quantitative claims in report2.html (agy audit).
suppressMessages({library(phyloseq); library(vegan); library(sandwich); library(lmtest)})
P <- "/mnt/nas-0/hydra/ubs/shared/projects/microbiome/GCATmb"
core <- readRDS("audit/out/02_core.rds"); otu <- core$otu; sd <- core$sd
cl <- factor(core$cl, labels = c("HD", "ID", "LD"))
ps <- readRDS(file.path(P, "1_preprocessing/6_post_kraken/GCAT_phyloseqobject_BEC_net.rds"))
tt <- as.data.frame(tax_table(ps))
out <- list()

## 1. taxonomy of the 502 filtered species; phylum means
t5 <- tt[match(colnames(core$clr), tt$Species), ]
out$tax502 <- c(genera = length(unique(t5$Genus)), families = length(unique(t5$Family)), phyla = length(unique(t5$Phylum)))
rel <- otu / rowSums(otu)
ph <- t(rowsum(t(rel), tt$Phylum[match(colnames(otu), tt$Species)]))
out$phylum_mean_pct <- round(100 * sort(colMeans(ph), decreasing = TRUE)[1:6], 2)
gen <- t(rowsum(t(rel), tt$Genus[match(colnames(otu), tt$Species)]))
out$genus_by_cluster_pct <- round(100 * sapply(c("Mediterraneibacter", "Faecalibacterium", "Roseburia", "Agathobacter", "Bifidobacterium"),
                                              function(g) tapply(gen[, g], cl, mean)), 3)

## 2. varimax of species PC1-PC2 (unadjusted CLR) -> 2 scores
pc <- prcomp(core$clr)
L2 <- pc$rotation[, 1:2] %*% diag(pc$sdev[1:2])
vm <- varimax(L2)
S2 <- scale(pc$x[, 1:2]) %*% vm$rotmat
shan <- diversity(otu, "shannon"); rich <- rowSums(otu > 0)
lg <- log10(gen + 1e-6)
pb <- log10(gen[, "Prevotella"] + 1e-5) - log10(gen[, "Bacteroides"] + gen[, "Phocaeicola"] + 1e-5)
cr <- cor(S2, cbind(Shannon = shan, Richness = rich, logPB = pb, Prevotella = lg[, "Prevotella"]), method = "spearman")
# orient: score1 = diversity (+), score2 = Prevotella (+)
i1 <- which.max(abs(cr[, "Shannon"])); i2 <- setdiff(1:2, i1)
S2 <- cbind(Diversity = S2[, i1] * sign(cr[i1, "Shannon"]), Prevotella = S2[, i2] * sign(cr[i2, "logPB"]))
out$varimax2_cor <- round(cor(S2, cbind(Shannon = shan, Richness = rich, logPB = pb), method = "spearman"), 3)

## 3. read depth (real raw read pairs) vs scores
dep <- read.delim(file.path(P, "1_preprocessing/count_reads/raw_depth_results/per_sample_depth.tsv"))
dep$id <- gsub("[BC]$", "", dep$sample)
rp <- dep$read_pairs[match(rownames(core$clr), dep$id)]
out$depth_n <- sum(!is.na(rp))
out$depth_cor <- round(cor(cbind(S2, Shannon = shan, Richness = rich, normsum = rowSums(otu)), rp, method = "spearman", use = "pairwise"), 3)

## 4. covariate models for the 2 scores (same covariates as 13_scores.R)
d <- data.frame(Age10 = sd$Age / 10, Sex = relevel(factor(sd$Sex), "Female"),
  BMI = relevel(factor(sd$bmi), "Normal / Underweight"),
  Education = relevel(factor(as.character(sd$Studies)), "Without / Primary studies"),
  CVD = factor(sd$Cardiobascular_disease_rv24), Digestive = factor(sd$Digestive_disease_rv24),
  Hypertension = factor(sd$HTA_rv24),
  PhysAct_SD = sd$phyA_mets_week_rv / sd(sd$phyA_mets_week_rv, na.rm = TRUE),
  Smoking = relevel(factor(sd$smoking_habit_rv), "non smoker"),
  Diet_SD = sd$diet_score_weighted / sd(sd$diet_score_weighted, na.rm = TRUE),
  Medication = relevel(factor(as.character(sd$med_category)), "No medication"))
out$r2 <- sapply(colnames(S2), function(s) summary(lm(y ~ ., cbind(y = as.numeric(scale(S2[, s])), d)))$r.squared)
out$coefs <- lapply(colnames(S2), function(s) { m <- lm(y ~ ., cbind(y = as.numeric(scale(S2[, s])), d))
  ct <- coeftest(m, vcov = vcovHC(m, "HC3")); round(ct[ct[, 4] < 0.05, c(1, 4), drop = FALSE], 4) })
names(out$coefs) <- colnames(S2)

## 5. same-df comparison: 2 scores vs 3 clusters (2 df each), AIC gain over age+sex
D <- data.frame(d, cl = cl, S2)
expo <- list(Smoker = D$Smoking == "smoker", Antibiotics = D$Medication == "Antibiotics",
  Digestive = D$Digestive == "Yes", Hypertension = D$Hypertension == "Yes", Obesity = D$BMI == "Obese",
  University = D$Education == "University studies", Diet = D$Diet_SD)
out$aic <- t(sapply(expo, function(y) { fam <- if (is.logical(y)) binomial() else gaussian()
  m0 <- glm(y ~ Age10 + Sex, fam, data = cbind(D, y = y))
  c(clusters = AIC(m0) - AIC(glm(y ~ Age10 + Sex + cl, fam, data = cbind(D, y = y))),
    scores2 = AIC(m0) - AIC(glm(y ~ Age10 + Sex + Diversity + Prevotella, fam, data = cbind(D, y = y)))) }))

## 6. RDA of CLR on covariates
dd <- d; ok <- complete.cases(dd)
r <- rda(core$clr[ok, ] ~ ., data = dd[ok, ])
out$rda_r2 <- c(RsquareAdj(r)$r.squared, RsquareAdj(r)$adj.r.squared)
set.seed(1); out$rda_axes <- anova(r, by = "axis", permutations = 499)

## 7. k-means on PC1-PC2 only vs published
set.seed(123); out$ari_pc12 <- mclust::adjustedRandIndex(kmeans(pc$x[, 1:2], 3, nstart = 25)$cluster, cl)
saveRDS(list(out = out, S2 = S2), "audit/out/16_check_report2.rds")
print(out)
