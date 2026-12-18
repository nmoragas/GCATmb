# 03_epidemiology_attribution_and_modifiable_shifts.R
# Epidemiological variability attribution of Dim1 (Diversity) & Dim2 (Prevotella-Bacteroides),
# GI-confounder sensitivity (Bristol Stool Scale + PPI + Abx recency),
# exact Shapley/LMG domain variance decomposition, and cross-sectional marginal standardization
# (G-computation with 1,000 bootstraps + VanderWeele-Ding E-values) for modifiable lifestyle factors.

suppressMessages({
  library(sandwich)
  library(lmtest)
  library(car)
  library(splines)
})

ROOT <- "/home/h501uvma/prj/GCATmb"
OUT_RES <- file.path(ROOT, "paper-revised/results")
OUT_TAB <- file.path(ROOT, "paper-revised/tables")

s2 <- readRDS(file.path(OUT_RES, "core_2d_spectrum.rds"))
df <- s2$df

# Standardize continuous outcomes for directly comparable SD-unit effects
df$Shannon_z <- as.numeric(scale(df$Shannon))
df$GMHI_z    <- as.numeric(scale(df$GMHI))
df$Unhealthy_z <- as.numeric(scale(df$Unhealthy_score))
df$Bristol_z <- as.numeric(scale(df$Bristol_mean))

# Relevel Alcohol so "Never or < 1 times/month" (or lowest) is reference
alc_lvls <- levels(df$Alcohol)
ref_alc <- grep("Never|occasional", alc_lvls, value = TRUE, ignore.case = TRUE)
if (length(ref_alc) > 0) df$Alcohol <- relevel(df$Alcohol, ref = ref_alc[1])

# -----------------------------------------------------------------------------
# 1. Multivariable OLS (HC3 robust SE) — Primary model & GI-adjusted sensitivity
# -----------------------------------------------------------------------------
cov_primary <- c("Age10", "Sex", "BMI", "Education", "CVD", "Digestive",
                 "Hypertension", "Diabetes", "Cancer", "Respiratory",
                 "PhysAct_SD", "Smoking", "Alcohol", "Diet_SD", "Medication")

# Sensitivity model replaces coarse Medication with disaggregated Abx_recency + PPI_3m + Bristol_z
cov_gi <- c("Age10", "Sex", "BMI", "Education", "CVD", "Digestive",
            "Hypertension", "Diabetes", "Cancer", "Respiratory",
            "PhysAct_SD", "Smoking", "Alcohol", "Diet_SD",
            "Abx_recency", "PPI_3m", "Bristol_z")

fit_hc3 <- function(ycol, covs, dat, label) {
  sub <- dat[complete.cases(dat[, c(ycol, covs)]), ]
  f <- as.formula(paste(ycol, "~", paste(covs, collapse = " + ")))
  m <- lm(f, data = sub)
  V <- vcovHC(m, type = "HC3")
  ct <- coeftest(m, vcov. = V)
  ci <- coefci(m, vcov. = V)
  an <- Anova(m, type = 2, vcov. = V)

  coef_df <- data.frame(
    model = label,
    outcome = ycol,
    n = nrow(sub),
    term = rownames(ct)[-1],
    beta = ct[-1, 1],
    se = ct[-1, 2],
    ci_lo = ci[-1, 1],
    ci_hi = ci[-1, 2],
    p = ct[-1, 4],
    stringsAsFactors = FALSE
  )
  glob_df <- data.frame(
    model = label,
    outcome = ycol,
    n = nrow(sub),
    variable = rownames(an)[-nrow(an)],
    df = an$Df[-nrow(an)],
    F_stat = an$F[-nrow(an)],
    p_global = an$`Pr(>F)`[-nrow(an)],
    stringsAsFactors = FALSE
  )
  # Partial R2 (unique variance contribution = drop in R2 when omitting variable)
  r2_full <- summary(m)$r.squared
  r2_adj  <- summary(m)$adj.r.squared
  glob_df$partial_R2 <- sapply(glob_df$variable, function(v) {
    f_red <- as.formula(paste(ycol, "~", paste(setdiff(covs, v), collapse = " + ")))
    r2_full - summary(lm(f_red, data = sub))$r.squared
  })
  list(m = m, V = V, coef = coef_df, glob = glob_df, r2 = r2_full, r2_adj = r2_adj, n = nrow(sub))
}

outcomes <- c("Dim1", "Dim2", "Shannon_z", "GMHI_z")
res_prim <- lapply(outcomes, function(y) fit_hc3(y, cov_primary, df, "Primary"))
names(res_prim) <- outcomes
res_gi <- lapply(outcomes, function(y) fit_hc3(y, cov_gi, df, "GI_Adjusted"))
names(res_gi) <- outcomes

all_coef <- do.call(rbind, c(lapply(res_prim, `[[`, "coef"), lapply(res_gi, `[[`, "coef")))
all_glob <- do.call(rbind, c(lapply(res_prim, `[[`, "glob"), lapply(res_gi, `[[`, "glob")))
# BH-FDR within each (model, outcome)
all_coef$q <- ave(all_coef$p, interaction(all_coef$model, all_coef$outcome), FUN = function(x) p.adjust(x, "BH"))
all_glob$q_global <- ave(all_glob$p_global, interaction(all_glob$model, all_glob$outcome), FUN = function(x) p.adjust(x, "BH"))

write.csv(all_coef, file.path(OUT_TAB, "Table_2_multivariable_attribution_coefficients.csv"), row.names = FALSE)
write.csv(all_glob, file.path(OUT_TAB, "Table_2b_multivariable_global_tests.csv"), row.names = FALSE)

cat("=== MODEL R2 SUMMARY ===\n")
r2_tab <- data.frame(
  Outcome = outcomes,
  N_primary = sapply(res_prim, `[[`, "n"),
  R2_primary = round(sapply(res_prim, `[[`, "r2"), 4),
  AdjR2_primary = round(sapply(res_prim, `[[`, "r2_adj"), 4),
  N_GI = sapply(res_gi, `[[`, "n"),
  R2_GI = round(sapply(res_gi, `[[`, "r2"), 4),
  AdjR2_GI = round(sapply(res_gi, `[[`, "r2_adj"), 4)
)
print(r2_tab, row.names = FALSE)

cat("\n=== SIGNIFICANT COEFFICIENTS (q < 0.05) ON DIM1 & DIM2 (PRIMARY) ===\n")
p12 <- subset(all_coef, model == "Primary" & outcome %in% c("Dim1", "Dim2") & q < 0.05)
p12[, c("beta", "ci_lo", "ci_hi")] <- round(p12[, c("beta", "ci_lo", "ci_hi")], 3)
p12$q <- signif(p12$q, 2)
print(p12[, c("outcome", "term", "beta", "ci_lo", "ci_hi", "q")], row.names = FALSE)

cat("\n=== SIGNIFICANT COEFFICIENTS (q < 0.05) ON DIM1 & DIM2 (GI-ADJUSTED) ===\n")
g12 <- subset(all_coef, model == "GI_Adjusted" & outcome %in% c("Dim1", "Dim2") & q < 0.05)
g12[, c("beta", "ci_lo", "ci_hi")] <- round(g12[, c("beta", "ci_lo", "ci_hi")], 3)
g12$q <- signif(g12$q, 2)
print(g12[, c("outcome", "term", "beta", "ci_lo", "ci_hi", "q")], row.names = FALSE)

# -----------------------------------------------------------------------------
# 2. Exact Grouped Shapley / LMG Variance Attribution across Domains
# -----------------------------------------------------------------------------
shapley_domains <- function(ycol, blocks, dat) {
  all_vars <- unlist(blocks, use.names = FALSE)
  sub <- dat[complete.cases(dat[, c(ycol, all_vars)]), ]
  bn <- names(blocks)
  K <- length(bn)
  # Precompute R2 for all 2^K subsets
  masks <- 0:(2^K - 1)
  r2_sub <- numeric(length(masks))
  for (m_idx in seq_along(masks)) {
    bits <- as.logical(intToBits(masks[m_idx])[1:K])
    if (!any(bits)) {
      r2_sub[m_idx] <- 0
    } else {
      vs <- unlist(blocks[bits], use.names = FALSE)
      f <- as.formula(paste(ycol, "~", paste(vs, collapse = " + ")))
      r2_sub[m_idx] <- summary(lm(f, data = sub))$r.squared
    }
  }
  # Exact Shapley value for each block
  phi <- numeric(K); names(phi) <- bn
  for (j in 1:K) {
    bit_j <- 2^(j - 1)
    for (m_idx in seq_along(masks)) {
      msk <- masks[m_idx]
      if (bitwAnd(msk, bit_j) == 0) {
        s_size <- sum(as.logical(intToBits(msk)[1:K]))
        w <- factorial(s_size) * factorial(K - s_size - 1) / factorial(K)
        r2_without <- r2_sub[m_idx]
        r2_with    <- r2_sub[which(masks == bitwOr(msk, bit_j))]
        phi[j] <- phi[j] + w * (r2_with - r2_without)
      }
    }
  }
  r2_tot <- r2_sub[length(r2_sub)]
  data.frame(
    outcome = ycol,
    domain = bn,
    shapley_R2 = round(phi, 5),
    pct_of_explained = round(100 * phi / r2_tot, 1),
    total_R2 = round(r2_tot, 5),
    stringsAsFactors = FALSE
  )
}

blocks_primary <- list(
  Modifiable_Lifestyle = c("Diet_SD", "Smoking", "BMI", "PhysAct_SD", "Alcohol"),
  Medication           = c("Medication"),
  Clinical_Disease     = c("Digestive", "Hypertension", "CVD", "Diabetes", "Cancer", "Respiratory"),
  Fixed_Sociodemog     = c("Age10", "Sex", "Education")
)
blocks_gi <- list(
  Modifiable_Lifestyle = c("Diet_SD", "Smoking", "BMI", "PhysAct_SD", "Alcohol"),
  Medication_Abx_PPI   = c("Abx_recency", "PPI_3m"),
  Stool_Transit_Bristol = c("Bristol_z"),
  Clinical_Disease     = c("Digestive", "Hypertension", "CVD", "Diabetes", "Cancer", "Respiratory"),
  Fixed_Sociodemog     = c("Age10", "Sex", "Education")
)

shp_prim <- do.call(rbind, lapply(outcomes, function(y) shapley_domains(y, blocks_primary, df)))
shp_prim$model <- "Primary"
shp_gi <- do.call(rbind, lapply(outcomes, function(y) shapley_domains(y, blocks_gi, df)))
shp_gi$model <- "GI_Adjusted"
shp_all <- rbind(shp_prim, shp_gi)
write.csv(shp_all, file.path(OUT_TAB, "Table_3_variance_attribution_shapley.csv"), row.names = FALSE)

cat("\n=== SHAPLEY DOMAIN VARIANCE ATTRIBUTION (PRIMARY) ===\n")
print(shp_prim[shp_prim$outcome %in% c("Dim1", "Dim2", "GMHI_z"), ], row.names = FALSE)
cat("\n=== SHAPLEY DOMAIN VARIANCE ATTRIBUTION (GI-ADJUSTED) ===\n")
print(shp_gi[shp_gi$outcome %in% c("Dim1", "Dim2", "GMHI_z"), ], row.names = FALSE)

# -----------------------------------------------------------------------------
# 3. Non-linearity checks (natural cubic splines df=3 vs linear)
# -----------------------------------------------------------------------------
nonlin_check <- function(ycol, var) {
  covs <- setdiff(cov_primary, var)
  sub <- df[complete.cases(df[, c(ycol, cov_primary)]), ]
  f_lin <- as.formula(paste(ycol, "~", var, "+", paste(covs, collapse = " + ")))
  f_spl <- as.formula(paste(ycol, "~ ns(", var, ", df = 3) +", paste(covs, collapse = " + ")))
  an <- anova(lm(f_lin, data = sub), lm(f_spl, data = sub))
  data.frame(outcome = ycol, predictor = var, F_nonlin = round(an$F[2], 3), p_nonlin = signif(an$`Pr(>F)`[2], 3))
}
nonlin_tab <- do.call(rbind, lapply(c("Dim1", "Dim2"), function(y) {
  do.call(rbind, lapply(c("Diet_SD", "Age10", "PhysAct_SD"), function(v) nonlin_check(y, v)))
}))
write.csv(nonlin_tab, file.path(OUT_TAB, "Table_S7_nonlinearity_checks.csv"), row.names = FALSE)
cat("\n=== NON-LINEARITY CHECKS (SPLINE df=3 vs LINEAR) ===\n")
print(nonlin_tab, row.names = FALSE)

# -----------------------------------------------------------------------------
# 4. Cross-Sectional Modifiable Lifestyle Shifts: Marginal Standardization (G-Comp)
#    + 1,000 Nonparametric Bootstrap 95% CIs + VanderWeele-Ding E-values
# -----------------------------------------------------------------------------
cat("\n[03] Running marginal standardization (G-computation, 1000 bootstraps) + E-values...\n")

# Use GI-adjusted complete dataset so all modifiable shifts are adjusted for Bristol & PPI!
sub_g <- df[complete.cases(df[, c("Dim1", "Dim2", "Shannon_z", "GMHI_z", "GMHI", cov_gi)]), ]
diet_q67 <- as.numeric(quantile(sub_g$Diet_SD, 2/3))
diet_q67_raw <- as.numeric(quantile(sub_g$Diet_raw, 2/3))
cat(sprintf("G-computation N = %d | Diet Q67 = %.2f SD (raw weighted score = %.2f)\n",
            nrow(sub_g), diet_q67, diet_q67_raw))

# Define realistic cross-sectional shift scenarios
make_scenarios <- function(d) {
  list(
    diet_plus1sd = list(
      label = "Diet quality +1 SD (+5.7 pts)",
      elig = rep(TRUE, nrow(d)),
      shift = function(x) { x$Diet_SD <- x$Diet_SD + 1.0; x }
    ),
    diet_to_q67 = list(
      label = "Sub-optimal diet raised to upper tertile (>=Q67)",
      elig = d$Diet_SD < diet_q67,
      shift = function(x) { x$Diet_SD <- pmax(x$Diet_SD, diet_q67); x }
    ),
    quit_smoking = list(
      label = "Smoking cessation (current -> former smoker)",
      elig = d$Smoking == "smoker",
      shift = function(x) { x$Smoking[x$Smoking == "smoker"] <- "ex-smoker"; x }
    ),
    never_smoking_ref = list(
      label = "Smoking elimination (current -> never smoker)",
      elig = d$Smoking == "smoker",
      shift = function(x) { x$Smoking[x$Smoking == "smoker"] <- "non smoker"; x }
    ),
    obesity_to_overweight = list(
      label = "Weight reduction (obese -> overweight)",
      elig = d$BMI == "Obese",
      shift = function(x) { x$BMI[x$BMI == "Obese"] <- "Overweight"; x }
    ),
    obesity_to_normal = list(
      label = "Weight normalization (obese -> normal BMI)",
      elig = d$BMI == "Obese",
      shift = function(x) { x$BMI[x$BMI == "Obese"] <- "Normal / Underweight"; x }
    ),
    avoid_recent_abx = list(
      label = "Antibiotic stewardship (no 3-month Abx exposure)",
      elig = d$Abx_recency != "None",
      shift = function(x) { x$Abx_recency[] <- "None"; x }
    ),
    combined_realistic = list(
      label = "Combined lifestyle (quit smoking + diet >=Q67 + obese->overweight)",
      elig = (d$Smoking == "smoker") | (d$Diet_SD < diet_q67) | (d$BMI == "Obese"),
      shift = function(x) {
        x$Smoking[x$Smoking == "smoker"] <- "ex-smoker"
        x$Diet_SD <- pmax(x$Diet_SD, diet_q67)
        x$BMI[x$BMI == "Obese"] <- "Overweight"
        x
      }
    ),
    combined_optimal = list(
      label = "Optimal lifestyle (never-smoker level + diet >=Q67 + normal BMI)",
      elig = (d$Smoking == "smoker") | (d$Diet_SD < diet_q67) | (d$BMI == "Obese"),
      shift = function(x) {
        x$Smoking[x$Smoking == "smoker"] <- "non smoker"
        x$Diet_SD <- pmax(x$Diet_SD, diet_q67)
        x$BMI[x$BMI == "Obese"] <- "Normal / Underweight"
        x
      }
    )
  )
}

run_gcomp <- function(ycol, dat, covs, B = 1000) {
  f <- as.formula(paste(ycol, "~", paste(covs, collapse = " + ")))
  scens <- make_scenarios(dat)
  m0 <- lm(f, data = dat)
  p0 <- predict(m0, newdata = dat)

  # Point estimates (targeted = among eligible; pop = across full cohort)
  snames <- names(scens)
  pt_targ <- numeric(length(snames)); pt_pop <- numeric(length(snames))
  n_elig  <- integer(length(snames))
  for (j in seq_along(snames)) {
    sc <- scens[[snames[j]]]
    p1 <- predict(m0, newdata = sc$shift(dat))
    delta <- p1 - p0
    n_elig[j] <- sum(sc$elig)
    pt_targ[j] <- mean(delta[sc$elig])
    pt_pop[j]  <- mean(delta)
  }

  # Nonparametric bootstrap (resampling individuals)
  set.seed(2026)
  N <- nrow(dat)
  bt_targ <- matrix(NA_real_, nrow = B, ncol = length(snames))
  bt_pop  <- matrix(NA_real_, nrow = B, ncol = length(snames))
  for (b in 1:B) {
    idx <- sample.int(N, N, replace = TRUE)
    db <- dat[idx, ]
    mb <- lm(f, data = db)
    pb0 <- predict(mb, newdata = db)
    scb <- make_scenarios(db)
    for (j in seq_along(snames)) {
      sc <- scb[[snames[j]]]
      pb1 <- predict(mb, newdata = sc$shift(db))
      dl <- pb1 - pb0
      if (any(sc$elig)) bt_targ[b, j] <- mean(dl[sc$elig])
      bt_pop[b, j] <- mean(dl)
    }
  }

  data.frame(
    outcome = ycol,
    scenario_id = snames,
    scenario = sapply(scens, `[[`, "label"),
    n_eligible = n_elig,
    pct_eligible = round(100 * n_elig / N, 1),
    shift_targeted = round(pt_targ, 3),
    targ_ci_lo = round(apply(bt_targ, 2, quantile, 0.025, na.rm = TRUE), 3),
    targ_ci_hi = round(apply(bt_targ, 2, quantile, 0.975, na.rm = TRUE), 3),
    shift_population = round(pt_pop, 3),
    pop_ci_lo = round(apply(bt_pop, 2, quantile, 0.025, na.rm = TRUE), 3),
    pop_ci_hi = round(apply(bt_pop, 2, quantile, 0.975, na.rm = TRUE), 3),
    stringsAsFactors = FALSE
  )
}

gcomp_all <- do.call(rbind, lapply(c("Dim1", "Dim2", "Shannon_z", "GMHI_z"),
                                   function(y) run_gcomp(y, sub_g, cov_gi, B = 1000)))
write.csv(gcomp_all, file.path(OUT_TAB, "Table_4_modifiable_lifestyle_gcomp.csv"), row.names = FALSE)

cat("\n=== G-COMPUTATION SHIFTS ON DIM1 (DIVERSITY, SD UNITS; GI-ADJUSTED) ===\n")
print(gcomp_all[gcomp_all$outcome == "Dim1",
                c("scenario", "n_eligible", "shift_targeted", "targ_ci_lo", "targ_ci_hi", "shift_population")],
      row.names = FALSE)

cat("\n=== G-COMPUTATION SHIFTS ON GMHI (SD UNITS; GI-ADJUSTED) ===\n")
print(gcomp_all[gcomp_all$outcome == "GMHI_z",
                c("scenario", "n_eligible", "shift_targeted", "targ_ci_lo", "targ_ci_hi", "shift_population")],
      row.names = FALSE)

# -----------------------------------------------------------------------------
# 5. VanderWeele & Ding (2017) E-values for Continuous Outcomes (GI-adjusted)
#    Conversion: d = beta / SD_resid; RR_approx = exp(0.91 * |d|); E = RR + sqrt(RR*(RR-1))
# -----------------------------------------------------------------------------
calc_evalue <- function(beta, se, sd_resid) {
  d <- abs(beta) / sd_resid
  se_d <- se / sd_resid
  d_ci <- max(0, d - 1.96 * se_d)
  rr_pt <- exp(0.91 * d)
  rr_ci <- exp(0.91 * d_ci)
  e_pt <- rr_pt + sqrt(rr_pt * (rr_pt - 1))
  e_ci <- if (d_ci <= 0) 1.0 else rr_ci + sqrt(rr_ci * (rr_ci - 1))
  c(cohen_d = round(d, 3), RR_approx = round(rr_pt, 2), E_value_point = round(e_pt, 2), E_value_CI = round(e_ci, 2))
}

ev_terms <- c("Diet_SD", "Smokingsmoker", "BMIObese", "Abx_recencyLast_1m", "Abx_recencyLast_2_3m", "Bristol_z", "PPI_3mYes")
ev_rows <- list()
for (y in c("Dim1", "Dim2", "GMHI_z")) {
  fit <- res_gi[[y]]
  sd_r <- summary(fit$m)$sigma
  cf <- fit$coef
  for (tm in ev_terms) {
    r <- cf[cf$term == tm, ]
    if (nrow(r) == 1) {
      ev <- calc_evalue(r$beta, r$se, sd_r)
      ev_rows[[length(ev_rows) + 1]] <- data.frame(
        outcome = y, term = tm, beta = round(r$beta, 3), ci_lo = round(r$ci_lo, 3),
        ci_hi = round(r$ci_hi, 3), p = signif(r$p, 2), as.list(ev), stringsAsFactors = FALSE
      )
    }
  }
}
ev_tab <- do.call(rbind, ev_rows)
write.csv(ev_tab, file.path(OUT_TAB, "Table_S8_evalues_unmeasured_confounding.csv"), row.names = FALSE)
cat("\n=== E-VALUES FOR UNMEASURED CONFOUNDING (DIM1 & GMHI) ===\n")
print(ev_tab[ev_tab$outcome %in% c("Dim1", "GMHI_z"), ], row.names = FALSE)

# -----------------------------------------------------------------------------
# 6. Check cross-sectional association of Dim1 & Dim2 with GMHI and Unhealthy Score
# -----------------------------------------------------------------------------
m_gmhi <- fit_hc3("GMHI", c("Dim1", "Dim2", "Age10", "Sex"), df, "GMHI_on_2D")
m_unh  <- fit_hc3("Unhealthy_score", c("Dim1", "Dim2", "Age10", "Sex"), df, "Unhealthy_on_2D")
m_unh_full <- fit_hc3("Unhealthy_score", c("Dim1", "Dim2", "Age10", "Sex", "Bristol_z", "PPI_3m", "Abx_recency"), df, "Unhealthy_on_2D_GI")
cat("\n=== 2D SPECTRUM PREDICTING GMHI & UNHEALTHY STATUS SCORE ===\n")
print(m_gmhi$coef[1:2, c("outcome", "term", "beta", "ci_lo", "ci_hi", "p")], row.names = FALSE)
print(m_unh$coef[1:2, c("outcome", "term", "beta", "ci_lo", "ci_hi", "p")], row.names = FALSE)
print(m_unh_full$coef[1:2, c("outcome", "term", "beta", "ci_lo", "ci_hi", "p")], row.names = FALSE)

saveRDS(list(
  res_prim = res_prim,
  res_gi = res_gi,
  all_coef = all_coef,
  all_glob = all_glob,
  shp_all = shp_all,
  nonlin_tab = nonlin_tab,
  gcomp_all = gcomp_all,
  ev_tab = ev_tab,
  m_gmhi = m_gmhi,
  m_unh = m_unh,
  m_unh_full = m_unh_full,
  diet_q67 = diet_q67,
  diet_q67_raw = diet_q67_raw
), file.path(OUT_RES, "epi_attribution_gcomp.rds"))

cat("\n[03] Saved epi_attribution_gcomp.rds and tables successfully.\n")
