# Proposed new main analysis: two varimax-rotated species scores (Diversity, Prevotella) vs host covariates.
# Same covariates as the published multinomial model + age + sex; standardised scores; HC3 robust SE; one BH-FDR.
# Scores from audit/16_check_report2.R (varimax of PC1-PC2 of the unadjusted species CLR).
suppressMessages({library(sandwich); library(lmtest); library(car); library(ggplot2)})
r2 <- readRDS("audit/out/16_check_report2.rds"); S2 <- r2$S2
core <- readRDS("audit/out/02_core.rds"); sd <- core$sd
d <- data.frame(Age10 = sd$Age / 10, Sex = relevel(factor(sd$Sex), "Female"),
  BMI = factor(sd$bmi, levels = c("Normal / Underweight", "Overweight", "Obese")),
  Education = factor(as.character(sd$Studies), levels = c("Without / Primary studies", "Secondary / Professional studies", "University studies")),
  Digestive = factor(sd$Digestive_disease_rv24), Hypertension = factor(sd$HTA_rv24),
  PhysAct_SD = sd$phyA_mets_week_rv / sd(sd$phyA_mets_week_rv),
  Smoking = factor(sd$smoking_habit_rv, levels = c("non smoker", "ex-smoker", "smoker")),
  Diet_SD = sd$diet_score_weighted / sd(sd$diet_score_weighted),
  Medication = factor(as.character(sd$med_category), levels = c("No medication", "Non-antibiotic medication", "Antibiotics")))
res <- list(); glob <- list(); r2v <- c()
for (s in colnames(S2)) {
  m <- lm(y ~ ., cbind(y = as.numeric(scale(S2[, s])), d)); V <- vcovHC(m, "HC3")
  ct <- coeftest(m, vcov = V); ci <- coefci(m, vcov = V)
  res[[s]] <- data.frame(score = s, term = rownames(ct)[-1], beta = ct[-1, 1], lo = ci[-1, 1], hi = ci[-1, 2], p = ct[-1, 4])
  a <- Anova(m, type = 2, vcov. = V)
  glob[[s]] <- data.frame(score = s, variable = rownames(a)[-nrow(a)], df = a$Df[-nrow(a)], p_global = a[-nrow(a), "Pr(>F)"])
  r2v[s] <- summary(m)$r.squared
}
res <- do.call(rbind, res); glob <- do.call(rbind, glob)
res$q <- p.adjust(res$p, "BH"); glob$q_global <- p.adjust(glob$p_global, "BH")
saveRDS(list(coef = res, global = glob, r2 = r2v, aic = r2$out$aic, cor = r2$out$varimax2_cor), "fixes/out/f09_two_scores.rds")
openxlsx::write.xlsx(list(coefficients = transform(res, beta = round(beta, 3), lo = round(lo, 3), hi = round(hi, 3), p = signif(p, 2), q = signif(q, 2)),
                          global_tests = glob), "fixes/out/NewTable_two_scores.xlsx")
res$term <- factor(res$term, levels = rev(unique(res$term)))
g <- ggplot(res, aes(beta, term, colour = q < 0.05)) + geom_vline(xintercept = 0, colour = "#999999") +
  geom_errorbarh(aes(xmin = lo, xmax = hi), height = 0) + geom_point(size = 2) + facet_wrap(~score) +
  scale_colour_manual(values = c(`TRUE` = "#257de0", `FALSE` = "#9a9a9a"), labels = c(`TRUE` = "FDR<0.05", `FALSE` = "n.s."), name = NULL) +
  labs(title = "Microbiome scores and host factors (mutually adjusted)", x = "difference in score (SD) [95% CI, HC3]", y = NULL) +
  theme_minimal(base_size = 10) + theme(legend.position = "bottom", plot.title = element_text(face = "bold"))
ggsave("fixes/fig/NewFig_two_scores_forest.png", g, width = 9, height = 5.5, dpi = 150, bg = "white")
print(round(r2v, 3)); print(subset(res, q < 0.05)[, c("score", "term", "beta", "lo", "hi", "q")], digits = 2, row.names = FALSE)
