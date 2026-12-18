# Phase C4: explain the population patterns with epidemiological data.
# Outcomes: the three reproducible gradients G1-G3 (standardised), agy's 2-axis dims (comparison) and Shannon. Nested models A (host/lifestyle/disease),
# B (+ current medication), C (+ Bristol stool form) to show how much stool form absorbs.
# Plus: share of covariate-explained CLR variance that lies in the PC1-2 / PC1-3 subspaces.
suppressMessages({library(sandwich); library(lmtest); library(vegan)})
source("reanalysis/00_covars.R")
core <- readRDS("audit/out/02_core.rds")
d <- readRDS("reanalysis/out/01_dat.rds")
p <- readRDS("reanalysis/out/02_patterns.rds")   # PCA object
cv <- mkcov(d)

# outcomes: the three reproducible gradients (02d), agy's two varimax axes (for comparison) and Shannon
ax <- readRDS("reanalysis/out/02d_axes.rds")
Y <- data.frame(ax$S, Dim1_agy = ax$a2[, 1] * sign(cor(ax$a2[, 1], ax$mk$richness)), Dim2_agy = ax$a2[, 2] * sign(cor(ax$a2[, 2], ax$mk$Prevotella)),
                Shannon = as.numeric(scale(ax$mk$shannon)))
cat("cor outcomes:\n"); print(round(cor(Y), 2))

fA <- ~ log_raw + dna_log + age10 + sex + educ + bmi_cat + smoking + alcohol + pa_mets + diet + digestive + hypertension + diabetes + hyperchol + cvd + cancer + autoimm + respir
# A0: lifestyle "total" associations, no adjustment for possible mediators (BMI, disease, medication, stool form)
fA0 <- ~ log_raw + dna_log + age10 + sex + educ + smoking + alcohol + pa_mets + diet
fB <- update(fA, ~ . + abx + ppi + laxative + probiotic)
fC <- update(fB, ~ . + bristol + fit)   # FIT (faecal haemoglobin), REDCap 2026-12
dd <- cbind(Y, cv, log_raw = d$log_raw)   # raw read pairs: technical covariate
cc <- complete.cases(dd[, all.vars(fC)])
cat("complete cases model C:", sum(cc), "\n")
fit_all <- function(f, y) { m <- lm(update(f, paste(y, "~ .")), data = dd[cc, ])
  ct <- coeftest(m, vcov = vcovHC(m, "HC3")); ci <- coefci(m, vcov. = vcovHC(m, "HC3"))
  data.frame(outcome = y, term = rownames(ct), est = ct[, 1], lo = ci[, 1], hi = ci[, 2], p = ct[, 4], r2 = summary(m)$r.squared) }
res <- do.call(rbind, lapply(c("A0", "A", "B", "C"), function(mn) { f <- get(paste0("f", mn))
  cbind(model = mn, do.call(rbind, lapply(names(Y), function(y) fit_all(f, y)))) }))
res <- res[res$term != "(Intercept)", ]
res <- res[!res$term %in% c("log_raw", "dna_log"), ]   # technical terms
# FDR across all outcomes and terms within a model (not per outcome)
res$q <- ave(res$p, res$model, FUN = function(x) p.adjust(x, "BH"))
write.csv(res, "reanalysis/out/04_coefs.csv", row.names = FALSE)
cat("R2 by model and outcome:\n"); print(round(tapply(res$r2, list(res$outcome, res$model), unique), 3))

# drop-one-block partial R2 in model C (blocks: fixed, lifestyle+BMI, disease, medication, stool form)
blocks <- list(technical = c("log_raw", "dna_log"), fixed = c("age10", "sex", "educ"), adiposity = "bmi_cat", lifestyle = c("smoking", "alcohol", "pa_mets", "diet"),
               disease = c("digestive", "hypertension", "diabetes", "hyperchol", "cvd", "cancer", "autoimm", "respir"),
               medication = c("abx", "ppi", "laxative", "probiotic"), stool_form = c("bristol", "fit"))
pr2 <- sapply(names(Y), function(y) { full <- summary(lm(update(fC, paste(y, "~ .")), data = dd[cc, ]))$r.squared
  sapply(blocks, function(b) { f <- reformulate(setdiff(all.vars(fC), b), y); full - summary(lm(f, data = dd[cc, ]))$r.squared }) })
cat("unique (drop-one) R2 by block, model C:\n"); print(round(pr2, 4))
# bootstrap CI of unique R2 and of total R2; permutation null of total R2 (outcome shuffled)
ucr2 <- function(dat, y) { full <- summary(lm(update(fC, paste(y, "~ .")), data = dat))$r.squared
  c(total = full, sapply(blocks, function(b) full - summary(lm(reformulate(setdiff(all.vars(fC), b), y), data = dat))$r.squared)) }
set.seed(11); D0 <- dd[cc, ]
bt <- lapply(c("G1", "G2", "G3", "Dim1_agy", "Shannon"), function(y) {
  b <- replicate(200, ucr2(D0[sample(nrow(D0), replace = TRUE), ], y))
  nul <- replicate(200, { Dp <- D0; Dp[[y]] <- sample(Dp[[y]]); summary(lm(update(fC, paste(y, "~ .")), data = Dp))$r.squared })
  data.frame(outcome = y, block = rownames(b), est = ucr2(D0, y), lo = apply(b, 1, quantile, .025), hi = apply(b, 1, quantile, .975),
             null_total_mean = mean(nul), null_total_p95 = quantile(nul, .95)) })
bt <- do.call(rbind, bt); print(bt, digits = 3)
# non-linearity of diet and physical activity (natural splines, 3 df) in model C
nl <- t(sapply(c("G1", "G2", "G3", "Dim1_agy", "Shannon"), function(y) { m0 <- lm(update(fC, paste(y, "~ .")), data = D0)
  c(diet = anova(m0, update(m0, . ~ . - diet + splines::ns(diet, 3)))$`Pr(>F)`[2],
    pa = anova(m0, update(m0, . ~ . - pa_mets + splines::ns(pa_mets, 3)))$`Pr(>F)`[2]) }))
cat("spline non-linearity p:\n"); print(signif(nl, 2))
# how well the PC1-PC2 plane carries the archetype weights

# omnibus: how much of the full 502-species CLR is explained by covariates, and how much of that fitted part lies in PC1-2
Xc <- scale(core$clr[cc, ], scale = FALSE)
mm <- model.matrix(fC, dd[cc, ])[, -1]
fit <- lm.fit(cbind(1, mm), Xc); Fh <- Xc - fit$residuals
tot <- sum(Xc^2); expl <- sum(Fh^2)
V3 <- p$pc$rotation[, 1:3]; in3 <- sum((Fh %*% V3)^2)
V2 <- p$pc$rotation[, 1:2]; in_plane <- sum((Fh %*% V2)^2)
V5 <- p$pc$rotation[, 1:5]; in5 <- sum((Fh %*% V5)^2)
cat(sprintf("covariates explain %.2f%% of total CLR variance (unadjusted R2); %.1f%% of that lies in PC1-2 plane (which holds %.1f%% of total variance); %.1f%% in PC1-3; %.1f%% in PC1-5\n",
            100 * expl / tot, 100 * in_plane / expl, 100 * sum(p$ve[1:2]), 100 * in3 / expl, 100 * in5 / expl))
# permutation-adjusted expectation: random covariate matrix of same rank
null_share <- replicate(50, { Fr <- Xc - lm.fit(cbind(1, mm[sample(nrow(mm)), ]), Xc)$residuals; c(sum(Fr^2) / tot, sum((Fr %*% V2)^2) / sum(Fr^2)) })
cat("null (permuted covariates): R2", round(100 * mean(null_share[1, ]), 2), "%, plane share", round(100 * mean(null_share[2, ]), 1), "%\n")
saveRDS(list(Y = Y, in3 = in3 / expl, res = res, pr2 = pr2, bt = bt, nl = nl, cc = cc, expl = expl / tot, in_plane = in_plane / expl, in5 = in5 / expl,
             null_share = null_share), "reanalysis/out/04_assoc.rds")
