# Option 4: continuous microbiome scores instead of (or alongside) clusters,
# and how they relate to covariates.
# Scores are built from the UNADJUSTED CLR (the clustering input had age/sex
# residualised out, which would hide their effects) and age + sex enter as
# covariates. Covariate set = published multinomial model + age + sex.
suppressMessages({library(vegan); library(phyloseq); library(sandwich); library(lmtest)
  library(car); library(nnet)})
P <- "/mnt/nas-0/hydra/ubs/shared/projects/microbiome/GCATmb"
core <- readRDS("audit/out/02_core.rds")
otu <- core$otu; sd <- core$sd; ids <- rownames(core$clr)
stopifnot(identical(rownames(otu), ids))
cl <- factor(core$cl, labels = c("HD", "ID", "LD"))

## scores ------------------------------------------------------------------
tt <- as.data.frame(tax_table(readRDS(file.path(P, "1_preprocessing/6_post_kraken/GCAT_phyloseqobject_BEC_net.rds"))))
gen <- t(rowsum(t(otu), tt$Genus[match(colnames(otu), tt$Species)]))
relg <- gen / rowSums(gen)
prev <- grepl("^Prevotella|^Segatella", colnames(relg)); bact <- colnames(relg) %in% c("Bacteroides", "Phocaeicola")
S <- data.frame(row.names = ids,
  Shannon = diversity(otu, "shannon"),
  logPB = log10(rowSums(relg[, prev, drop = FALSE]) + 1e-5) - log10(rowSums(relg[, bact, drop = FALSE]) + 1e-5))
pc <- prcomp(core$clr, center = TRUE)
S$PC1 <- pc$x[, 1]; S$PC2 <- pc$x[, 2]; S$PC3 <- pc$x[, 3]
pcvar <- round(100 * pc$sdev[1:3]^2 / sum(pc$sdev^2), 1)
# orient PC1 so that positive = more diverse (easier reading)
if (cor(S$PC1, S$Shannon) < 0) { S$PC1 <- -S$PC1; pc$rotation[, 1] <- -pc$rotation[, 1] }
es <- read.delim("audit/out/12_es_samples.tsv", row.names = 1, check.names = FALSE)
es <- es[ids, ]
for (e in c("ES_Bact", "ES_Firm", "ES_Prev", "ES_Bifi", "ES_Esch")) S[[e]] <- es[[e]]
scores <- names(S)

# interpretation of PCs: top loadings and correlation with named scores
load_top <- lapply(1:3, function(j) { l <- sort(pc$rotation[, j])
  list(neg = names(head(l, 6)), pos = names(rev(tail(l, 6)))) })
score_cor <- round(cor(S, method = "spearman"), 2)

## covariates (published coding and references) -------------------------------
d <- data.frame(row.names = ids,
  Age10 = sd$Age / 10, Sex = relevel(factor(sd$Sex), "Female"),
  BMI = relevel(factor(sd$bmi), "Normal / Underweight"),
  Education = relevel(factor(as.character(sd$Studies)), "Without / Primary studies"),
  CVD = factor(sd$Cardiobascular_disease_rv24), Digestive = factor(sd$Digestive_disease_rv24),
  Hypertension = factor(sd$HTA_rv24),
  PhysAct_SD = sd$phyA_mets_week_rv / sd(sd$phyA_mets_week_rv, na.rm = TRUE),
  Smoking = relevel(factor(sd$smoking_habit_rv), "non smoker"),
  Diet_SD = sd$diet_score_weighted / sd(sd$diet_score_weighted, na.rm = TRUE),
  Medication = relevel(factor(as.character(sd$med_category)), "No medication"))
cc <- complete.cases(d)
cat("complete cases:", sum(cc), "of", nrow(d), "\n")
d <- d[cc, ]; Sz <- scale(S[cc, ]); clc <- cl[cc]
covs <- names(d)

## 1. each score ~ all covariates (standardised score; HC3 robust SE) ---------
coefs <- list(); glob <- list(); r2 <- c()
for (s in scores) {
  dd <- cbind(y = Sz[, s], d)
  m <- lm(y ~ ., dd)
  ct <- coeftest(m, vcov = vcovHC(m, "HC3")); ci <- coefci(m, vcov = vcovHC(m, "HC3"))
  coefs[[s]] <- data.frame(score = s, term = rownames(ct)[-1], beta = ct[-1, 1],
                           lo = ci[-1, 1], hi = ci[-1, 2], p = ct[-1, 4])
  a <- Anova(m, type = 2, white.adjust = "hc3")
  ssr <- Anova(m, type = 2)               # sums of squares for partial R2
  glob[[s]] <- data.frame(score = s, covariate = covs, p = a[covs, "Pr(>F)"],
    partialR2 = ssr[covs, "Sum Sq"] / (ssr[covs, "Sum Sq"] + ssr["Residuals", "Sum Sq"]))
  r2[s] <- summary(m)$r.squared
}
coefs <- do.call(rbind, coefs); coefs$fdr <- p.adjust(coefs$p, "BH")
glob <- do.call(rbind, glob); glob$fdr <- p.adjust(glob$p, "BH")
print(round(r2, 3))
print(subset(glob, fdr < 0.05)[, c("score", "covariate", "partialR2", "fdr")])

## 2. how much of each score do the 3 clusters capture? -----------------------
r2_cluster <- sapply(scores, function(s) summary(lm(Sz[, s] ~ clc))$r.squared)
print(round(r2_cluster, 2))

## 3. which representation carries more information about each exposure? ------
# exposure ~ age + sex + representation; LR chi2 vs age+sex only, and AIC gain.
# Representations: 3 clusters (2 df), Shannon+logPB (2 df), PC1-3 (3 df),
# 5 ES (4 df; weights sum to 1, ES_Firm dropped as reference).
reps <- list(Clusters = "clc", `Shannon + P/B` = c("Shannon", "logPB"),
             `PC1-3` = c("PC1", "PC2", "PC3"),
             Enterosignatures = c("ES_Bact", "ES_Prev", "ES_Bifi", "ES_Esch"))
D <- data.frame(d, Sz, clc = clc)
expo <- list(
  `Current smoker` = list(y = D$Smoking == "smoker", fam = binomial()),
  `Antibiotics` = list(y = D$Medication == "Antibiotics", fam = binomial()),
  `Other medication` = list(y = D$Medication == "Non-antibiotic medication", fam = binomial()),
  `Digestive disease` = list(y = D$Digestive == "Yes", fam = binomial()),
  `Hypertension` = list(y = D$Hypertension == "Yes", fam = binomial()),
  `CVD` = list(y = D$CVD == "Yes", fam = binomial()),
  `Obesity` = list(y = D$BMI == "Obese", fam = binomial()),
  `University education` = list(y = D$Education == "University studies", fam = binomial()),
  `Diet score` = list(y = D$Diet_SD, fam = gaussian()),
  `Physical activity` = list(y = D$PhysAct_SD, fam = gaussian()),
  `Age` = list(y = D$Age10, fam = gaussian()))
cmp <- do.call(rbind, lapply(names(expo), function(e) {
  y <- expo[[e]]$y; fam <- expo[[e]]$fam
  base <- if (e == "Age") "Sex" else c("Age10", "Sex")
  m0 <- glm(reformulate(base, "y"), fam, data = cbind(D, y = y))
  do.call(rbind, lapply(names(reps), function(r) {
    m1 <- glm(reformulate(c(base, reps[[r]]), "y"), fam, data = cbind(D, y = y))
    lr <- anova(m0, m1, test = if (fam$family == "binomial") "Chisq" else "F")
    data.frame(exposure = e, representation = r, df = length(coef(m1)) - length(coef(m0)),
               dAIC = AIC(m0) - AIC(m1), p = tail(lr[, ncol(lr)], 1))
  }))
}))
print(cmp)

saveRDS(list(S = S, pcvar = pcvar, load_top = load_top, score_cor = score_cor,
             n = sum(cc), coefs = coefs, glob = glob, r2 = r2, r2_cluster = r2_cluster,
             cmp = cmp, cl = cl), "audit/out/13_scores.rds")
