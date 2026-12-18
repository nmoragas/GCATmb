# Phase D: how much host information do the competing representations carry?
# v6 clusters (2 df) vs agy 2 varimax axes (2 df) vs 3 reproducible gradients G1-G3 (3 df), all + age + sex.
# Delta-AIC over age+sex and repeated (10x) 5-fold CV: R2 for continuous, AUC for binary outcomes.
# Composite scores built from the same species (GMHI) or from lifestyle items (unhealthy score) are not used.
suppressMessages({library(pROC)})
source("reanalysis/00_covars.R")
core <- readRDS("audit/out/02_core.rds"); d <- readRDS("reanalysis/out/01_dat.rds"); a <- readRDS("reanalysis/out/04_assoc.rds")
cv <- mkcov(d); Y <- a$Y
D <- data.frame(age10 = cv$age10, sex = cv$sex, cl = core$cl, Y[, c("G1", "G2", "G3", "Dim1_agy", "Dim2_agy")],
  diet = cv$diet, bristol = cv$bristol, obese = as.integer(cv$bmi_cat == "obese"), current_smk = as.integer(cv$smoking == "current"),
  abx3m = as.integer(cv$abx != "none"), ppi = cv$ppi, digestive = cv$digestive, hypertension = cv$hypertension,
  diabetes = cv$diabetes, university = as.integer(cv$educ == "university"), laxative = cv$laxative)
outc <- c(diet = "gaussian", bristol = "gaussian", obese = "binomial", current_smk = "binomial", abx3m = "binomial", ppi = "binomial",
          digestive = "binomial", hypertension = "binomial", diabetes = "binomial", university = "binomial")
reps <- list(clusters_v6 = "cl", agy_2axes = c("Dim1_agy", "Dim2_agy"), gradients_3 = c("G1", "G2", "G3"))
set.seed(5)
res <- do.call(rbind, lapply(names(outc), function(y) {
  dat <- D[complete.cases(D[, c(y, "age10", "sex")]), ]; fam <- outc[[y]]
  base <- glm(reformulate(c("age10", "sex"), y), family = fam, data = dat)
  do.call(rbind, lapply(names(reps), function(r) {
    f <- reformulate(c("age10", "sex", reps[[r]]), y); m <- glm(f, family = fam, data = dat)
    cvv <- replicate(10, { fo <- sample(rep(1:5, length.out = nrow(dat)))
      pr <- numeric(nrow(dat)); for (k in 1:5) { mk <- glm(f, family = fam, data = dat[fo != k, ]); pr[fo == k] <- predict(mk, dat[fo == k, ], type = "response") }
      if (fam == "gaussian") 1 - sum((dat[[y]] - pr)^2) / sum((dat[[y]] - mean(dat[[y]]))^2) else as.numeric(auc(dat[[y]], pr, quiet = TRUE)) })
    data.frame(outcome = y, type = ifelse(fam == "gaussian", "CV R2", "CV AUC"), representation = r, df = length(coef(m)) - 3,
               dAIC = AIC(base) - AIC(m), cv = mean(cvv), cv_sd = sd(cvv), n = nrow(dat)) })) }))
# baseline (age+sex only) CV for reference
write.csv(res, "reanalysis/out/07_compare.csv", row.names = FALSE)
print(reshape(res[, c("outcome", "representation", "dAIC")], idvar = "outcome", timevar = "representation", direction = "wide"), digits = 3)
print(reshape(res[, c("outcome", "representation", "cv")], idvar = "outcome", timevar = "representation", direction = "wide"), digits = 3)
