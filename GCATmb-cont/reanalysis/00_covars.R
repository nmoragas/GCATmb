# Shared covariate definitions for reanalysis scripts 04-05 (sourced).
# Uses reanalysis/out/01_dat.rds; returns data.frame `cv` aligned with the CLR sample order.
mkcov <- function(d) {
  f <- function(x, lv) factor(x, levels = lv)
  abx <- ifelse(is.na(d$oral_antibiotic), NA, ifelse(d$oral_antibiotic == 1 & (is.na(d$antibiotic_injection) | d$antibiotic_injection == 1), "none",
         ifelse(d$oral_antibiotic == 2 | d$antibiotic_injection %in% 2, "<=1m", "1-3m")))
  data.frame(
    age10   = d$Age / 10,
    sex     = f(as.character(d$Sex), c("Female", "Male")),
    educ    = factor(as.integer(d$Studies), labels = c("primary", "secondary", "university")),
    bmi_cat = factor(as.character(d$bmi), levels = c("Normal / Underweight", "Overweight", "Obese"), labels = c("normal", "overweight", "obese")),
    bmi     = d$bl_bmi,
    # smoking at sampling (REDCap saliva questionnaire 2026-12): current = cigarettes daily or several times/week now; former = ever-smoker
    # at baseline not smoking now; falls back to baseline status when the item is missing. Baseline status kept as smoking_bl.
    smoking = factor(ifelse(is.na(d$cig_now), c("never", "former", "current")[match(as.character(d$smoking_habit_rv), c("non smoker", "ex-smoker", "smoker"))],
                     ifelse(d$cig_now >= 4, "current", ifelse(d$smoking_habit_rv %in% c("ex-smoker", "smoker") | d$cig_now >= 1, "former", "never"))),
                     levels = c("never", "former", "current")),
    smoking_bl = factor(as.character(d$smoking_habit_rv), levels = c("non smoker", "ex-smoker", "smoker"), labels = c("never", "former", "current")),
    alcohol = factor(sub("Very high.*", "High consumer (30-90 g/day)", as.character(d$alcohol_epic_habit)),  # 1 very-high merged into high
                     levels = c("Low consumer (0-5 g/day)", "Non-drinker", "former", "Moderate consumer (5-30 g/day)", "High consumer (30-90 g/day)"),
                     labels = c("low", "never", "former", "moderate", "high")),
    pa_mets = log1p(d$phyA_mets_week_rv),
    diet    = as.numeric(scale(d$diet_score_weighted)),
    abx     = f(abx, c("none", "1-3m", "<=1m")),
    ppi     = ifelse(is.na(d$stomach_protector), NA, as.integer(d$stomach_protector > 1 | d$heartburn_medication %in% 2:4)),
    bristol = d$bristol,
    laxative = as.integer(d$last_week_laxant %in% 2:6),
    probiotic = as.integer(d$last_week_probiotic == "Yes"),
    digestive = as.integer(d$Digestive_disease_rv24 == "Yes"),
    hypertension = as.integer(d$HTA_rv24 == "Yes"),
    diabetes = as.integer(d$Diabetes_rv24 == "Yes"),
    hyperchol = as.integer(d$Hypercholesterolemia_rv24 == "Yes"),
    cvd      = as.integer(d$Cardiobascular_disease_rv24 == "Yes"),
    cancer   = as.integer(d$cancer_rv24 == "Yes"),
    autoimm  = as.integer(d$Autoimmune_diseases_rv24 == "Yes"),
    respir   = as.integer(d$Respiratory_diseases_rv24 == "Yes"),
    month    = factor(format(d$fecal_date, "%m")),
    # REDCap 2026-12: faecal haemoglobin detectable (FIT > 0 ng/ml) and log DNA yield (technical, may also track bacterial load)
    fit      = as.integer(d$fit_ngml > 0),
    dna_log  = as.numeric(scale(log(d$dna_conc))))
}
