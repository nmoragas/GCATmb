# Phase J3: the diagonal H = (G1 - G3)/sqrt(2) as an applied summary ("favourable-disturbed" score) for the manuscript.
# (1) model C associations of H (same covariates and HC3 errors as 04_associations.R); (2) participant profile by quintile of H.
suppressMessages({library(sandwich)})
source("reanalysis/00_covars.R")
d <- readRDS("reanalysis/out/01_dat.rds"); ax <- readRDS("reanalysis/out/02d_axes.rds"); h <- readRDS("reanalysis/out/03_history.rds")
di <- readRDS("reanalysis/out/09_diet.rds"); fa <- readRDS("reanalysis/out/14_functional_axes.rds")
cv <- mkcov(d); S <- ax$S; H <- (S[, "G1"] - S[, "G3"]) / sqrt(2)
cat("SD of H:", round(sd(H), 3), " r(H, G1), r(H, G3):", round(cor(H, S[, "G1"]), 2), round(cor(H, S[, "G3"]), 2), "\n")
dd <- data.frame(H = H / sd(H), S, cv, log_raw = d$log_raw)
fC <- H ~ log_raw + dna_log + age10 + sex + educ + bmi_cat + smoking + alcohol + pa_mets + diet + digestive + hypertension + diabetes + hyperchol + cvd + cancer +
  autoimm + respir + abx + ppi + laxative + probiotic + bristol + fit   # dna_log, fit: REDCap 2026-12
m <- lm(fC, data = dd); V <- vcovHC(m, type = "HC3"); b <- coef(m); se <- sqrt(diag(V))
tab <- data.frame(term = names(b), est = b, lo = b - 1.96 * se, hi = b + 1.96 * se, p = 2 * pnorm(-abs(b / se)))[-1, ]
tab <- tab[!tab$term %in% c("log_raw", "dna_log"), ]; tab$q <- p.adjust(tab$p, "BH")
cat("model C R2 for H (SD units):", round(summary(m)$r.squared, 3), "; n =", nobs(m), "\n"); print(tab[order(tab$p), ][1:14, -1], digits = 2)
# same model for G1-G3 and their R2, for comparison
cat("model C R2 G1, G2, G3:", round(sapply(c("G1", "G2", "G3"), function(y) summary(lm(update(fC, paste(y, "~ .")), data = dd))$r.squared), 3), "\n")
# without stool form: how much does H carry beyond transit?
cat("R2 without Bristol: H", round(summary(lm(update(fC, . ~ . - bristol), data = dd))$r.squared, 3),
    " G1", round(summary(lm(update(fC, G1 ~ . - bristol), data = dd))$r.squared, 3), "\n")
write.csv(tab, "reanalysis/out/15_H_modelC.csv", row.names = FALSE)

## quintile profile
q <- cut(H, quantile(H, 0:5 / 5), include.lowest = TRUE, labels = paste0("Q", 1:5))
P <- data.frame(`Richness (species)` = ax$mk$richness, `Shannon diversity` = ax$mk$shannon, `Bristol type` = cv$bristol, `BMI` = cv$bmi,
  `Obese (%)` = 100 * (cv$bmi_cat == "obese"), `Current smoker (%)` = 100 * (cv$smoking == "current"),
  `University (%)` = 100 * (cv$educ == "university"), `Diet score (SD)` = cv$diet, `Prudent diet, FFQ (SD)` = di$DI$prudent,
  `Antibiotics, 3 months (%)` = 100 * (cv$abx != "none"), `Infection episode ≤1 year, EHR (%)` = 100 * (!is.na(h$inf_last_yrs) & h$inf_last_yrs <= 1),
  `PPI / acid suppressant (%)` = 100 * cv$ppi, `Hypertension (%)` = 100 * cv$hypertension, `Diabetes (%)` = 100 * cv$diabetes,
  `Digestive disease (%)` = 100 * cv$digestive, `Gas-sink genes, FA3 (SD)` = fa$FA[, "FA3"], check.names = FALSE)
prof <- t(sapply(P, function(x) tapply(x, q, mean, na.rm = TRUE)))
ptrend <- sapply(P, function(x) cor.test(x, H, method = "spearman", exact = FALSE)$p.value)
out <- data.frame(characteristic = rownames(prof), round(prof, ifelse(grepl("Richness", rownames(prof)), 0, 2)), rho = round(sapply(P, function(x) cor(x, H, method = "spearman", use = "complete.obs")), 2),
                  p_trend = signif(ptrend, 2), check.names = FALSE)
print(out, row.names = FALSE)
cat("H quintile limits (SD units of H):", round(quantile(H / sd(H), 0:5 / 5), 2), "\n")
write.csv(out, "reanalysis/out/15_H_quintiles.csv", row.names = FALSE)
