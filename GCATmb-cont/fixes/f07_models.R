# Cluster association models (Fig 5, Supp Tables 7-8, LDA paragraph).
# ORs and multinomial tests recompute exactly (no change; regenerated here as the reference values).
# Fixes: (1) LDA between-group variance from the singular values (v6 reported score variance after varimax);
# (2) LDA with symmetric coding: factor dummies + standardised continuous variables (v6: -1/0.5/1 ordinal codes);
# (3) the third panel is ID vs LD with LD as reference (as fitted), wording fixed.
suppressMessages({library(MASS); library(nnet); library(car)})
P <- "/mnt/nas-0/hydra/ubs/shared/projects/microbiome/GCATmb/"
d <- readRDS(paste0(P, "6_clusters/data_sample_cluster.rds"))
f <- d[, c("Cluster_aju", "bmi", "Studies", "Digestive_disease_rv24", "HTA_rv24", "phyA_mets_week_rv", "diet_score_weighted", "smoking_habit_rv", "med_category")]
f$Cluster_aju <- factor(f$Cluster_aju, levels = c("High diversity", "Intermediate diversity", "Low diversity"), labels = c("HD", "ID", "LD"))
f$bmi <- factor(f$bmi, levels = c("Normal / Underweight", "Overweight", "Obese"))
f$smoking_habit_rv <- factor(f$smoking_habit_rv, levels = c("non smoker", "ex-smoker", "smoker"))
f$med_category <- factor(f$med_category, levels = c("No medication", "Non-antibiotic medication", "Antibiotics"))
f$Studies_trend <- as.numeric(factor(f$Studies, levels = c("Without / Primary studies", "Secondary / Professional studies", "University studies")))
f$phyA_mets_week_rv <- f$phyA_mets_week_rv / sd(f$phyA_mets_week_rv); f$diet_score_weighted <- f$diet_score_weighted / sd(f$diet_score_weighted)
vars <- c("bmi", "Digestive_disease_rv24", "HTA_rv24", "phyA_mets_week_rv", "smoking_habit_rv", "diet_score_weighted", "med_category", "Studies_trend")
fm <- as.formula(paste("y ~", paste(vars, collapse = "+")))
mn <- multinom(update(fm, Cluster_aju ~ .), data = f, trace = FALSE)
mn_test <- Anova(mn, type = "II")
mcf <- 1 - as.numeric(logLik(mn)) / as.numeric(logLik(multinom(Cluster_aju ~ 1, f, trace = FALSE)))
or <- function(ref, out) { df <- f[f$Cluster_aju %in% c(ref, out), ]; df$y <- as.integer(df$Cluster_aju == out)
  m <- glm(fm, data = df, family = binomial); ci <- suppressMessages(exp(confint(m)))
  data.frame(panel = paste(out, "vs", ref, "(ref)"), term = names(coef(m))[-1], OR = exp(coef(m))[-1], lo = ci[-1, 1], hi = ci[-1, 2], p = summary(m)$coef[-1, 4]) }
ors <- rbind(or("HD", "LD"), or("HD", "ID"), or("LD", "ID"))
## LDA as in v6 (asymmetric codes) and corrected
ld_v6 <- with(d, data.frame(Cluster_aju = f$Cluster_aju,
  smoking_num = c("non smoker" = -1, "ex-smoker" = .5, "smoker" = 1)[as.character(smoking_habit_rv)],
  bmi_num = c("Normal / Underweight" = -1, "Overweight" = .5, "Obese" = 1)[as.character(bmi)],
  med_num = c("No medication" = -1, "Non-antibiotic medication" = .5, "Antibiotics" = 1)[as.character(med_category)],
  digestive_num = ifelse(Digestive_disease_rv24 == "Yes", 1, -1), hta_num = ifelse(HTA_rv24 == "Yes", 1, -1),
  Studies_trend = scale(f$Studies_trend)[, 1], phyA = scale(phyA_mets_week_rv)[, 1], diet = scale(diet_score_weighted)[, 1]))
X <- model.matrix(as.formula(paste("~", paste(vars, collapse = "+"))), f)[, -1]; X <- scale(X)       # dummies, standardised
ld_new <- data.frame(Cluster_aju = f$Cluster_aju, X)
lda_sum <- function(dat) { l <- lda(Cluster_aju ~ ., dat); pr <- predict(l)
  rot <- varimax(l$scaling); sr <- pr$x %*% rot$rotmat; v <- apply(sr, 2, var)
  list(between_pct = round(100 * l$svd^2 / sum(l$svd^2), 1), v6_style_pct = round(100 * v / sum(v), 1),
       acc = mean(pr$class == dat$Cluster_aju), cv_acc = mean(lda(Cluster_aju ~ ., dat, CV = TRUE)$class == dat$Cluster_aju),
       pred_table = table(predicted = pr$class, observed = dat$Cluster_aju), scaling = round(l$scaling, 3)) }
lda_v6 <- lda_sum(ld_v6); lda_fix <- lda_sum(ld_new)
saveRDS(list(multinom = mn_test, mcfadden = mcf, ors = ors, lda_v6 = lda_v6, lda_fixed = lda_fix,
             majority = max(table(f$Cluster_aju)) / nrow(f)), "fixes/out/f07_models.rds")
openxlsx::write.xlsx(list(ORs = transform(ors, OR = round(OR, 2), lo = round(lo, 2), hi = round(hi, 2), p = signif(p, 2)),
                          multinomial = as.data.frame(mn_test)), "fixes/out/SuppTables7-8_models.xlsx")
print(mn_test); cat("McFadden R2:", round(mcf, 4), "\n")
cat("\nLDA v6 coding: between-group % (correct):", lda_v6$between_pct, " | v6-reported style:", lda_v6$v6_style_pct,
    " | acc", round(lda_v6$acc, 3), "CV", round(lda_v6$cv_acc, 3), "\n")
cat("LDA symmetric coding: between-group %:", lda_fix$between_pct, " | acc", round(lda_fix$acc, 3), "CV", round(lda_fix$cv_acc, 3),
    " | majority", round(max(table(f$Cluster_aju)) / nrow(f), 3), "\n")
print(lda_fix$pred_table); print(lda_fix$scaling)
