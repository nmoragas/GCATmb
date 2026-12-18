# Table 2 recomputed: same variables and tests as the manuscript (chi-square / Kruskal-Wallis, BH-FDR over rows).
# Fixes: medication rows labelled correctly; BMI counts current; continuous variables shown as median (IQR)
# (they are skewed and tested with Kruskal-Wallis); pairwise Wilcoxon for physical activity.
suppressMessages({library(openxlsx)})
P <- "/mnt/nas-0/hydra/ubs/shared/projects/microbiome/GCATmb"
d <- readRDS(file.path(P, "6_clusters/data_sample_cluster.rds"))
core <- readRDS("audit/out/02_core.rds")
stopifnot(identical(rownames(d), rownames(core$clr)))
cl <- factor(core$cl, labels = c("HD", "ID", "LD"))
d$GMHI <- readRDS(file.path(P, "6_clusters/GMHI_score_inGCAT.rds"))[rownames(d), "GMHI"]
d$Unhealthy <- readRDS(file.path(P, "5_healthy_mb/heatlhy_score.rds"))[rownames(d), "unheatlhy_score"]
catv <- c(Sex = "Sex", BMI = "bmi", Education = "Studies", Urbanisation = "Exposome_urbanization", Ethnicity = "Ethnicity",
  "Cardiovascular disease" = "Cardiobascular_disease_rv24", "Digestive disease" = "Digestive_disease_rv24", Diabetes = "Diabetes_rv24",
  "Autoimmune diseases" = "Autoimmune_diseases_rv24", "Respiratory diseases" = "Respiratory_diseases_rv24", Cancer = "cancer_rv24",
  Hypertension = "HTA_rv24", Hypercholesterolemia = "Hypercholesterolemia_rv24", Alcohol = "Alcohol_consumption",
  Smoking = "smoking_habit_rv", "Breast disease" = "Breast_disease_rv24", Prebiotic = "last_week_prebiotic",
  Probiotic = "last_week_probiotic", Medication = "med_category")
conv <- c(Age = "Age", "Physical activity (MET-h/week)" = "phyA_mets_week_rv", "Sedentary (h/day)" = "Sedentarisme_laborable_tiempo_fw",
  "Diet score" = "diet_score_weighted", "Unhealthy score" = "Unhealthy", GMHI = "GMHI")
f1 <- function(x) sprintf("%.1f", x)
rows <- list(); pv <- c()
for (k in names(catv)) {
  x <- factor(d[[catv[k]]]); tb <- table(x, cl)
  p <- suppressWarnings(chisq.test(tb))$p.value; pv[k] <- p
  rows[[k]] <- data.frame(variable = k, level = c("", rownames(tb)), HD = c("", sprintf("%d (%.1f%%)", tb[, 1], 100 * prop.table(tb, 2)[, 1])),
    ID = c("", sprintf("%d (%.1f%%)", tb[, 2], 100 * prop.table(tb, 2)[, 2])), LD = c("", sprintf("%d (%.1f%%)", tb[, 3], 100 * prop.table(tb, 2)[, 3])),
    p = c(p, rep(NA, nrow(tb))))
}
for (k in names(conv)) {
  x <- d[[conv[k]]]; p <- kruskal.test(x ~ cl)$p.value; pv[k] <- p
  s <- tapply(x, cl, function(v) sprintf("%s (%s) | mean %s", f1(median(v, na.rm = TRUE)), f1(IQR(v, na.rm = TRUE)), f1(mean(v, na.rm = TRUE))))
  rows[[k]] <- data.frame(variable = k, level = "median (IQR)", HD = s[1], ID = s[2], LD = s[3], p = p)
}
tab <- do.call(rbind, rows); rownames(tab) <- NULL
q <- p.adjust(pv, "BH"); tab$q <- ifelse(is.na(tab$p), NA, q[tab$variable])
tab$p <- signif(tab$p, 2); tab$q <- signif(tab$q, 2)
pa <- pairwise.wilcox.test(d$phyA_mets_week_rv, cl, p.adjust.method = "none")$p.value
saveRDS(list(tab = tab, pa_pairwise = pa, n = table(cl)), "fixes/out/f02_table2.rds")
write.xlsx(tab, "fixes/out/Table2_corrected.xlsx")
print(tab, row.names = FALSE); cat("\nPhysical activity pairwise Wilcoxon p:\n"); print(signif(pa, 2))
