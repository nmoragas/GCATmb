# Host, lifestyle, diet and gut/medication factors mapped onto the networks.
# For every taxon (residual CLR, as in 01_networks.R) and every community score: partial correlation with each factor, adjusted for
# age and sex (age adjusted for sex, sex for age). Partial r is scale-free, so binary and continuous factors share one colour scale.
# BH q across taxa x factors within each rank; community scores corrected separately.
suppressMessages({library(data.table)})
source("reanalysis/00_covars.R")
o <- readRDS("networks/out/01_networks.rds"); res <- o$res; S <- o$S
d <- readRDS("reanalysis/out/01_dat.rds"); cv <- mkcov(d); core <- readRDS("audit/out/02_core.rds")
lin <- read.csv("networks/out/00_lineage.csv", stringsAsFactors = FALSE)
di <- readRDS("reanalysis/out/09_diet.rds")$DI; sq <- readRDS("reanalysis/out/09b_diet_stool.rds")$SQ
ranks <- names(res)

## factor set: one numeric column each, sign = "more of"
FX <- data.frame(
  age = cv$age10 * 10, male = as.integer(cv$sex == "Male"), bmi = cv$bmi, education = as.integer(cv$educ),
  smoking_current = as.integer(cv$smoking == "current"), alcohol_5g = as.integer(cv$alcohol %in% c("moderate", "high")),
  physical_activity = cv$pa_mets,
  prudent_ffq = di$prudent, western_ffq = di$western, medas_sq = sq$medas_sq, hpdi_sq = sq$hpdi, upf_sq = sq$upf,
  fermented_sq = sq$fermented, fibre_plant_sq = sq$fibre_plant,
  antibiotics_3m = as.integer(cv$abx != "none"), ppi = cv$ppi, laxative = cv$laxative, bristol = cv$bristol, fit_positive = cv$fit)
grp <- c(age = "host", male = "host", bmi = "host", education = "host", smoking_current = "lifestyle", alcohol_5g = "lifestyle",
         physical_activity = "lifestyle", prudent_ffq = "diet", western_ffq = "diet", medas_sq = "diet", hpdi_sq = "diet", upf_sq = "diet",
         fermented_sq = "diet", fibre_plant_sq = "diet", antibiotics_3m = "gut/medication", ppi = "gut/medication", laxative = "gut/medication",
         bristol = "gut/medication", fit_positive = "gut/medication")
lab <- c(age = "Age", male = "Male sex", bmi = "BMI", education = "Education", smoking_current = "Current smoker", alcohol_5g = "Alcohol >= 5 g/d",
         physical_activity = "Physical activity", prudent_ffq = "Prudent diet (FFQ)", western_ffq = "Western diet (FFQ)", medas_sq = "MEDAS (stool q.)",
         hpdi_sq = "Healthy PDI (stool q.)", upf_sq = "Ultra-processed (stool q.)", fermented_sq = "Fermented foods (stool q.)",
         fibre_plant_sq = "Fibre-rich plants (stool q.)", antibiotics_3m = "Antibiotics <= 3 m", ppi = "PPI", laxative = "Laxative (last week)",
         bristol = "Bristol stool form", fit_positive = "FIT detectable")
cat("complete cases per factor:\n"); print(colSums(!is.na(FX)))

## partial r of every column of Y with factor x, adjusting for age/sex, on complete cases of x
pr <- function(Y, x, k) {
  Z <- if (k == "age") cbind(1, FX$male) else if (k == "male") cbind(1, FX$age) else cbind(1, FX$age, FX$male)
  ok <- !is.na(x) & complete.cases(Z); Zo <- Z[ok, ]; q <- qr(Zo)
  ry <- qr.resid(q, Y[ok, , drop = FALSE]); rx <- qr.resid(q, x[ok])
  r <- as.numeric(cor(ry, rx)); n <- sum(ok); df <- n - ncol(Zo) - 1
  data.table(r = r, p = 2 * pt(-abs(r * sqrt(df / (1 - r^2))), df), n = n) }

# residual CLR per rank, rebuilt exactly as in 01_networks.R (X is not stored)
dna <- cv$dna_log; dna[is.na(dna)] <- mean(dna, na.rm = TRUE)
Zt <- cbind(1, batch = as.integer(d$batch == "B2"), dna)
prepX <- function(rk, tx) { A <- t(rowsum(t(core$otu), lin[[rk]][match(colnames(core$otu), lin$Species)]))
  L <- log(cbind(A[, tx, drop = FALSE], other = rowSums(A[, !colnames(A) %in% tx, drop = FALSE])) + 1); X <- L - rowMeans(L)
  X <- X - Zt %*% qr.coef(qr(Zt), X); X[, tx, drop = FALSE] }

out <- list()
for (rk in ranks) {
  r <- res[[rk]]; X <- prepX(rk, r$tx)
  stopifnot(max(abs(cor(X) - r$R)) < 1e-8)  # same data as the networks
  tx_ass <- rbindlist(lapply(names(FX), function(k) cbind(taxon = r$tx, factor = k, pr(X, FX[[k]], k))))
  tx_ass[, q := p.adjust(p, "BH")]
  cs <- r$cs
  cm_ass <- if (!is.null(cs)) { a <- rbindlist(lapply(names(FX), function(k) cbind(community = colnames(cs), factor = k, pr(cs, FX[[k]], k)))); a[, q := p.adjust(p, "BH")]; a } else NULL
  # gradients for community scores too (plain r, as in 01), for one table
  out[[rk]] <- list(taxa = tx_ass, comm = cm_ass)
  fwrite(tx_ass, sprintf("networks/out/03_taxon_factors_%s.csv", rk))
  if (!is.null(cm_ass)) fwrite(cm_ass, sprintf("networks/out/03_community_factors_%s.csv", rk))
  cat(rk, ": taxon-factor pairs q < 0.05:", tx_ass[q < .05, .N], "of", nrow(tx_ass), "; community-factor q < 0.05:", if (is.null(cm_ass)) 0 else cm_ass[q < .05, .N], "\n")
}
cat("\nGenus communities: partial r with factors (q < 0.05 marked *):\n")
g <- out$Genus$comm; g[, v := sprintf("%+.2f%s", r, ifelse(q < .05, "*", " "))]; print(dcast(g, factor ~ community, value.var = "v")[match(names(FX), factor)])
saveRDS(list(out = out, grp = grp, lab = lab), "networks/out/03_factors.rds")
