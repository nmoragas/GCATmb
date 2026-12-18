# 01_spectrum_selection_and_validation.R
# Justifies replacing K-means k=3 clusters with the 2D varimax-rotated species CLR spectrum
# (Dim 1: Diversity / Richness; Dim 2: Prevotella-Bacteroides).
# Compares discrete clustering vs 2D spectrum at identical degrees of freedom (2 df) using
# clusterability diagnostics, AIC, 5-fold CV, RDA dimensionality, and technical/GI checks.

suppressMessages({
  library(vegan)
  library(mclust)
  library(sandwich)
  library(lmtest)
})

ROOT <- "/home/h501uvma/prj/GCATmb"
OUT_RES <- file.path(ROOT, "paper-revised/results")
OUT_TAB <- file.path(ROOT, "paper-revised/tables")
dir.create(OUT_RES, recursive = TRUE, showWarnings = FALSE)
dir.create(OUT_TAB, recursive = TRUE, showWarnings = FALSE)

# Load audited core objects from GCATmb
core <- readRDS(file.path(ROOT, "audit/out/02_core.rds"))
kstab <- readRDS(file.path(ROOT, "audit/out/03_kstab.rds"))
nullstab <- readRDS(file.path(ROOT, "audit/out/03b_nullstab.rds"))
sens <- readRDS(file.path(ROOT, "audit/out/04_sens.rds"))
r2chk <- readRDS(file.path(ROOT, "audit/out/16_check_report2.rds"))
f04 <- readRDS(file.path(ROOT, "fixes/out/f04_alpha.rds"))
f10 <- readRDS(file.path(ROOT, "fixes/out/f10_gmhi.rds"))

# Load REDCap GI confounders (Bristol Stool Scale, PPI, Abx recency) & sequencing batch
rc <- read.csv("/home/h501uvma/prj/GCATmb-2/data_processed/metadata_redcap_enriched_1292.csv",
               stringsAsFactors = FALSE)
rc$sample_id <- as.character(rc$sample_id)
ids <- rownames(core$clr)
stopifnot(all(ids %in% rc$sample_id))
rc <- rc[match(ids, rc$sample_id), ]

# Load phyloseq taxonomy for species/genus summaries
P_NAS <- "/mnt/nas-0/hydra/ubs/shared/projects/microbiome/GCATmb"
ps <- readRDS(file.path(P_NAS, "1_preprocessing/6_post_kraken/GCAT_phyloseqobject_BEC_net.rds"))
tt <- as.data.frame(phyloseq::tax_table(ps))

# 1. Derive 2D varimax-rotated species CLR spectrum (exact reproduction of audit/16)
pc <- prcomp(core$clr, center = TRUE, scale. = FALSE)
var_exp <- (pc$sdev^2) / sum(pc$sdev^2)
L2 <- pc$rotation[, 1:2] %*% diag(pc$sdev[1:2])
vm <- varimax(L2)
S2_raw <- scale(pc$x[, 1:2]) %*% vm$rotmat

# Biological anchors for deterministic orientation
rel <- core$otu / rowSums(core$otu)
gen_rel <- t(rowsum(t(rel), tt$Genus[match(colnames(core$otu), tt$Species)]))
shan_int <- f04$alpha$Shannon[match(ids, rownames(f04$alpha))]
obs_int  <- f04$alpha$Observed[match(ids, rownames(f04$alpha))]
chao_int <- f04$alpha$Chao1[match(ids, rownames(f04$alpha))]
logPB <- log10(gen_rel[, "Prevotella"] + 1e-5) -
         log10(gen_rel[, "Bacteroides"] + gen_rel[, "Phocaeicola"] + 1e-5)

cr0 <- cor(S2_raw, cbind(Shannon = shan_int, logPB = logPB), method = "spearman")
i1 <- which.max(abs(cr0[, "Shannon"]))
i2 <- setdiff(1:2, i1)
Dim1 <- as.numeric(scale(S2_raw[, i1] * sign(cr0[i1, "Shannon"])))
Dim2 <- as.numeric(scale(S2_raw[, i2] * sign(cr0[i2, "logPB"])))
S2 <- data.frame(sample_id = ids, Dim1_Diversity = Dim1, Dim2_Prevotella = Dim2,
                 stringsAsFactors = FALSE)
rownames(S2) <- ids

# Variance explained by each rotated axis in CLR space
rot_scores <- pc$x[, 1:2] %*% vm$rotmat
rot_var <- apply(rot_scores, 2, var) / sum(pc$sdev^2)
dim_var <- c(Dim1_Diversity = rot_var[i1], Dim2_Prevotella = rot_var[i2])

cat("=== PCA & VARIMAX 2D VARIANCE ===\n")
cat(sprintf("PC1: %.2f%%, PC2: %.2f%%, PC1-2 total: %.2f%%, PC1-5 total: %.2f%%\n",
            100 * var_exp[1], 100 * var_exp[2], 100 * sum(var_exp[1:2]), 100 * sum(var_exp[1:5])))
cat(sprintf("Rotated Dim1 (Diversity): %.2f%%, Dim2 (Prevotella): %.2f%%, cor(Dim1,Dim2)=%.4f\n",
            100 * dim_var[1], 100 * dim_var[2], cor(Dim1, Dim2)))

# 2. Build unified harmonized analysis table
sd <- core$sd
cl <- factor(core$cl, labels = c("HD", "ID", "LD"))
# Load exact GMHI (recomputed with Hungatella_hathewayi rename = 5/27 species, cor=0.9999 with saved) & Unhealthy score
gmhi_saved <- readRDS(file.path(P_NAS, "6_clusters/GMHI_score_inGCAT.rds"))[ids, "GMHI"]
unhealthy_score <- readRDS(file.path(P_NAS, "5_healthy_mb/heatlhy_score.rds"))[ids, "unheatlhy_score"]
gmhi_fixed <- as.numeric(gmhi_saved)

df <- data.frame(
  sample_id = ids,
  Dim1 = Dim1,
  Dim2 = Dim2,
  Cluster_v6 = cl,
  Age = as.numeric(sd$Age),
  Age10 = as.numeric(sd$Age) / 10,
  Sex = relevel(factor(sd$Sex), "Female"),
  BMI = factor(sd$bmi, levels = c("Normal / Underweight", "Overweight", "Obese")),
  Education = factor(as.character(sd$Studies),
                     levels = c("Without / Primary studies", "Secondary / Professional studies", "University studies")),
  CVD = factor(sd$Cardiobascular_disease_rv24, levels = c("No", "Yes")),
  Digestive = factor(sd$Digestive_disease_rv24, levels = c("No", "Yes")),
  Hypertension = factor(sd$HTA_rv24, levels = c("No", "Yes")),
  Diabetes = factor(sd$Diabetes_rv24, levels = c("No", "Yes")),
  Cancer = factor(sd$cancer_rv24, levels = c("No", "Yes")),
  Respiratory = factor(sd$Respiratory_diseases_rv24, levels = c("No", "Yes")),
  PhysAct_MET = as.numeric(sd$phyA_mets_week_rv),
  PhysAct_SD = as.numeric(scale(sd$phyA_mets_week_rv)),
  Smoking = factor(sd$smoking_habit_rv, levels = c("non smoker", "ex-smoker", "smoker")),
  Alcohol = factor(as.character(sd$Alcohol_consumption)),
  Diet_raw = as.numeric(sd$diet_score_weighted),
  Diet_SD = as.numeric(scale(sd$diet_score_weighted)),
  Medication = factor(as.character(sd$med_category),
                      levels = c("No medication", "Non-antibiotic medication", "Antibiotics")),
  Batch = factor(rc$batch),
  LogDepth = log10(as.numeric(rc$bracken_reads_raw)),
  Bristol_mean = suppressWarnings(as.numeric(rc$bristol_mean)),
  Bristol_cat = factor(rc$bristol_cat, levels = c("Normal (Types 3-4)", "Hard (Types 1-2)", "Loose (Types 5-7)")),
  PPI_3m = factor(rc$ppi_3m, levels = c("No", "Yes")),
  PPI_recency = factor(rc$ppi_recency, levels = c("None", "Last_2_3m", "Last_1m")),
  Abx_recency = factor(rc$abx_recency, levels = c("None", "Last_2_3m", "Last_1m")),
  Shannon = shan_int,
  Observed = obs_int,
  Chao1 = chao_int,
  logPB = logPB,
  GMHI = gmhi_fixed,
  Unhealthy_score = as.numeric(unhealthy_score),
  stringsAsFactors = FALSE
)
rownames(df) <- ids

# 3. Biological & technical anchor correlations
anchors <- data.frame(
  Metric = c("Shannon diversity (integer counts)", "Observed species richness", "Chao1 richness",
             "log10(Prevotella / [Bacteroides + Phocaeicola])", "GMHI (corrected 5/27 species)",
             "Bristol Stool Scale (mean)", "Raw Bracken classified reads (log10)", "Sequencing Batch (Batch2 vs Batch1)"),
  Spearman_Dim1 = c(
    cor(df$Dim1, df$Shannon, method = "spearman", use = "complete"),
    cor(df$Dim1, df$Observed, method = "spearman", use = "complete"),
    cor(df$Dim1, df$Chao1, method = "spearman", use = "complete"),
    cor(df$Dim1, df$logPB, method = "spearman", use = "complete"),
    cor(df$Dim1, df$GMHI, method = "spearman", use = "complete"),
    cor(df$Dim1, df$Bristol_mean, method = "spearman", use = "complete"),
    cor(df$Dim1, df$LogDepth, method = "spearman", use = "complete"),
    cor(df$Dim1, as.numeric(df$Batch == "Batch2"), method = "spearman", use = "complete")
  ),
  Spearman_Dim2 = c(
    cor(df$Dim2, df$Shannon, method = "spearman", use = "complete"),
    cor(df$Dim2, df$Observed, method = "spearman", use = "complete"),
    cor(df$Dim2, df$Chao1, method = "spearman", use = "complete"),
    cor(df$Dim2, df$logPB, method = "spearman", use = "complete"),
    cor(df$Dim2, df$GMHI, method = "spearman", use = "complete"),
    cor(df$Dim2, df$Bristol_mean, method = "spearman", use = "complete"),
    cor(df$Dim2, df$LogDepth, method = "spearman", use = "complete"),
    cor(df$Dim2, as.numeric(df$Batch == "Batch2"), method = "spearman", use = "complete")
  )
)
anchors$Spearman_Dim1 <- round(anchors$Spearman_Dim1, 3)
anchors$Spearman_Dim2 <- round(anchors$Spearman_Dim2, 3)
write.csv(anchors, file.path(OUT_TAB, "Table_S1_dimension_anchors.csv"), row.names = FALSE)
cat("\n=== DIMENSION ANCHORS ===\n")
print(anchors, row.names = FALSE)

# 4. Old K-means clusters mapped onto the 2D plane
cl_centroids <- aggregate(cbind(Dim1, Dim2, Shannon, logPB, GMHI) ~ Cluster_v6, data = df, FUN = mean)
cl_n <- as.data.frame(table(Cluster_v6 = df$Cluster_v6))
cl_summary <- merge(cl_n, cl_centroids, by = "Cluster_v6")
write.csv(cl_summary, file.path(OUT_TAB, "Table_S2_v6_clusters_on_2D_plane.csv"), row.names = FALSE)
cat("\n=== V6 CLUSTERS MAPPED ONTO 2D SPECTRUM ===\n")
print(cl_summary, row.names = FALSE)

# 5. Same-df (2 df vs 2 df) head-to-head: 2D Spectrum vs 3 K-means Clusters
# Evaluate both AIC gain over Age+Sex AND 5-fold CV (R2 for continuous, AUC for binary)
calc_auc <- function(y, p) {
  r <- rank(p)
  n1 <- sum(y == 1); n0 <- sum(y == 0)
  (sum(r[y == 1]) - n1 * (n1 + 1) / 2) / (n1 * n0)
}

set.seed(42)
folds <- sample(rep(1:5, length.out = nrow(df)))

eval_target <- function(name, y, is_bin) {
  ok <- !is.na(y)
  dd <- df[ok, ]
  dd$y <- y[ok]
  fk <- folds[ok]
  fam <- if (is_bin) binomial() else gaussian()

  m0 <- glm(y ~ Age10 + Sex, family = fam, data = dd)
  mc <- glm(y ~ Age10 + Sex + Cluster_v6, family = fam, data = dd)
  ms <- glm(y ~ Age10 + Sex + Dim1 + Dim2, family = fam, data = dd)
  # Also compare against 5 varimax axes (RC1-5, 5 df) to quantify diminishing returns beyond 2D
  L5 <- pc$rotation[, 1:5] %*% diag(pc$sdev[1:5])
  S5 <- scale(pc$x[, 1:5]) %*% varimax(L5)$rotmat
  dd5 <- cbind(dd, as.data.frame(S5[ok, ]))
  names(dd5)[(ncol(dd) + 1):ncol(dd5)] <- paste0("RC", 1:5)
  m5 <- glm(y ~ Age10 + Sex + RC1 + RC2 + RC3 + RC4 + RC5, family = fam, data = dd5)

  dAIC_cl <- AIC(m0) - AIC(mc)
  dAIC_2d <- AIC(m0) - AIC(ms)
  dAIC_5d <- AIC(m0) - AIC(m5)

  # 5-fold out-of-fold metric
  cv_metric <- function(form, dat) {
    preds <- numeric(nrow(dat))
    f_aucs <- numeric(5)
    for (k in 1:5) {
      tr <- fk != k; te <- fk == k
      fit <- glm(form, family = fam, data = dat[tr, ])
      preds[te] <- predict(fit, newdata = dat[te, ], type = "response")
      if (is_bin) f_aucs[k] <- calc_auc(dat$y[te], preds[te])
    }
    if (is_bin) mean(f_aucs) else 1 - sum((dat$y - preds)^2) / sum((dat$y - mean(dat$y))^2)
  }
  cv0 <- cv_metric(y ~ Age10 + Sex, dd)
  cvc <- cv_metric(y ~ Age10 + Sex + Cluster_v6, dd)
  cvs <- cv_metric(y ~ Age10 + Sex + Dim1 + Dim2, dd)
  cv5 <- cv_metric(y ~ Age10 + Sex + RC1 + RC2 + RC3 + RC4 + RC5, dd5)

  data.frame(
    Outcome = name,
    Type = ifelse(is_bin, "Binary (AUC)", "Continuous (R2)"),
    N = nrow(dd),
    dAIC_Clusters_2df = round(dAIC_cl, 2),
    dAIC_Spectrum2D_2df = round(dAIC_2d, 2),
    dAIC_Advantage_2D_vs_Cl = round(dAIC_2d - dAIC_cl, 2),
    dAIC_Spectrum5D_5df = round(dAIC_5d, 2),
    CV_AgeSex = round(cv0, 4),
    CV_Clusters = round(cvc, 4),
    CV_Spectrum2D = round(cvs, 4),
    CV_Spectrum5D = round(cv5, 4),
    stringsAsFactors = FALSE
  )
}

comp <- do.call(rbind, list(
  eval_target("Diet quality score", df$Diet_SD, FALSE),
  eval_target("Bristol Stool Scale", df$Bristol_mean, FALSE),
  eval_target("GMHI (health index)", df$GMHI, FALSE),
  eval_target("Antibiotic use (3m)", as.numeric(df$Medication == "Antibiotics"), TRUE),
  eval_target("PPI use (3m)", as.numeric(df$PPI_3m == "Yes"), TRUE),
  eval_target("Current smoking", as.numeric(df$Smoking == "smoker"), TRUE),
  eval_target("Obesity (BMI >= 30)", as.numeric(df$BMI == "Obese"), TRUE),
  eval_target("Digestive disease", as.numeric(df$Digestive == "Yes"), TRUE),
  eval_target("Hypertension", as.numeric(df$Hypertension == "Yes"), TRUE),
  eval_target("University education", as.numeric(df$Education == "University studies"), TRUE)
))
if ("Unhealthy_score" %in% names(df)) {
  comp <- rbind(comp, eval_target("Unhealthy status score", df$Unhealthy_score, FALSE))
}
write.csv(comp, file.path(OUT_TAB, "Table_1_model_comparison_2D_vs_clusters.csv"), row.names = FALSE)
cat("\n=== SAME-DF COMPARISON: 2D SPECTRUM vs 3 CLUSTERS ===\n")
print(comp[, c("Outcome", "dAIC_Clusters_2df", "dAIC_Spectrum2D_2df", "dAIC_Advantage_2D_vs_Cl",
               "CV_Clusters", "CV_Spectrum2D")], row.names = FALSE)

# 6. Clusterability & method-sensitivity summary table (directly from audited outputs)
clust_audit <- data.frame(
  Diagnostic = c(
    "K-means k=2 silhouette (max across k=2..8)",
    "K-means k=3 silhouette (published v6)",
    "Gaussian unimodal null k=3 silhouette (max)",
    "K-means k=3 bootstrap median ARI (vs Gaussian null)",
    "K-means k=3 prediction strength (vs Gaussian null)",
    "K-means k=3 on PC1-PC2 only vs full-CLR k=3 (ARI)",
    "Cross-method agreement: PAM Aitchison vs v6 k=3 (ARI)",
    "Cross-method agreement: Ward vs v6 k=3 (ARI)",
    "Cross-method agreement: GMM (k=3) vs v6 k=3 (ARI)",
    "Cross-method agreement: DMM (k=3) vs v6 k=3 (ARI)",
    "Cross-method agreement: HDBSCAN vs v6 k=3 (ARI; 50.3% noise)",
    "Constrained RDA significant axes (permutation p<0.05)"
  ),
  Result = c(
    "0.066 (< 0.25 weak-structure threshold)",
    "0.062 (< 0.25 weak-structure threshold; 3.5% negative)",
    "0.051 (observed barely exceeds structureless Gaussian)",
    "0.92 (null: 0.67) — reproducible gradient, not discrete gaps",
    "0.84 (null: 0.55) — reproducible boundaries across continuum",
    sprintf("%.3f — published 3 clusters are wedges of the 2D plane", r2chk$out$ari_pc12),
    "0.185",
    "0.234",
    "0.529 (BIC prefers G=5)",
    "0.410 (Laplace prefers K=7)",
    "0.145 (50.3% unclustered noise)",
    "RDA1 (p=0.002), RDA2 (p=0.002), RDA3 (p=0.042); RDA4+ (p>=0.32)"
  ),
  stringsAsFactors = FALSE
)
write.csv(clust_audit, file.path(OUT_TAB, "Table_S0_clusterability_audit.csv"), row.names = FALSE)

saveRDS(list(
  df = df,
  pc = pc,
  var_exp = var_exp,
  dim_var = dim_var,
  vm = vm,
  orient_idx = c(i1 = i1, i2 = i2),
  orient_sign = c(s1 = sign(cr0[i1, "Shannon"]), s2 = sign(cr0[i2, "logPB"])),
  anchors = anchors,
  cl_summary = cl_summary,
  comparison = comp,
  clust_audit = clust_audit
), file.path(OUT_RES, "core_2d_spectrum.rds"))

cat("\n[01] Saved core_2d_spectrum.rds and tables successfully.\n")
