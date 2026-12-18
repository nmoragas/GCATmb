# Phase C5: exploiting timing in cross-sectional data to probe direction of effects.
#  1. antibiotic recovery curve: self-reported recency + EHR infection episodes by time window before stool
#  2. smoking recovery curve: years since quitting
#  3. adiposity timing: BMI 2014-17 vs 2018 and weight change
#  4. disease timeline: dx >=5y before / <5y before / only after sampling (pre-diagnostic)
#  5. negative-control exposures (injuries, refraction disorders): should be null
suppressMessages({library(sandwich); library(lmtest); library(data.table)})
source("reanalysis/00_covars.R")
d <- readRDS("reanalysis/out/01_dat.rds"); H <- readRDS("reanalysis/out/03_history.rds")
a <- readRDS("reanalysis/out/04_assoc.rds"); Y <- a$Y
stopifnot(identical(H$mic, d$mic))
cv <- mkcov(d); dd <- cbind(Y, cv, H)
outs <- c("G1", "G2", "G3", "Dim1_agy", "Shannon")
base <- "age10 + sex + educ + bmi_cat + smoking + diet"
est <- function(f, data, terms_re, label) {
  do.call(rbind, lapply(outs, function(y) {
    m <- lm(as.formula(paste(y, "~", f)), data = data)
    ct <- coeftest(m, vcov = vcovHC(m, "HC3")); k <- grep(terms_re, rownames(ct))
    if (!length(k)) return(NULL)
    data.frame(analysis = label, outcome = y, term = rownames(ct)[k], est = ct[k, 1], se = ct[k, 2], p = ct[k, 4], n = nobs(m)) })) }
R <- list()

# 1. antibiotics -------------------------------------------------------------
R$abx_self <- est(paste(base, "+ abx"), dd, "^abx", "abx_selfreport")
# time since last EHR infection episode (antibiotic proxy)
t <- dd$inf_last_yrs
dd$inf_win <- factor(ifelse(is.na(t) | t >= 5, "none_5y", ifelse(t < 0.25, "0-3m", ifelse(t < 0.5, "3-6m", ifelse(t < 1, "6-12m", ifelse(t < 2, "1-2y", "2-5y"))))),
                     levels = c("none_5y", "0-3m", "3-6m", "6-12m", "1-2y", "2-5y"))
print(table(dd$inf_win))
R$abx_ehr <- est(paste(base, "+ inf_win"), dd, "^inf_win", "infection_window_EHR")
# same, excluding self-reported antibiotics in the last 3 months (isolates longer-term windows)
R$abx_ehr_noabx <- est(paste(base, "+ inf_win"), dd[dd$abx %in% "none", ], "^inf_win", "infection_window_EHR_no_abx3m")
# number of infection episodes in the 5 years before (cumulative burden)
dd$inf_5y <- with(dd, inf_0_0.25y + inf_0.25_0.5y + inf_0.5_1y + inf_1_2y + inf_2_5y)
dd$inf_5y_cat <- cut(dd$inf_5y, c(-1, 0, 1, 3, Inf), labels = c("0", "1", "2-3", "4+"))
R$abx_burden <- est(paste(base, "+ inf_5y_cat"), dd[dd$abx %in% "none", ], "^inf_5y_cat", "infection_burden_5y_no_abx3m")

# 2. smoking cessation -------------------------------------------------------
quit_bl <- suppressWarnings(as.numeric(d$smoking_cesation_time_rv))        # years since quitting at baseline
dd$yrs_quit <- quit_bl + d$yrs_bl_to_stool
# quitters between baseline and 2018 follow-up (current at baseline, changed at follow-up)
qfu <- d$bl_smk_now %in% "1" & d$fu_smk_change %in% "1" & cv$smoking == "former"
dd$yrs_quit[qfu & is.na(dd$yrs_quit)] <- as.numeric(d$fecal_date[qfu & is.na(dd$yrs_quit)] - d$fu_date[qfu & is.na(dd$yrs_quit)]) / 365.25 + 2
dd$smk_t <- factor(ifelse(cv$smoking == "never", "never", ifelse(cv$smoking == "current", "current",
               ifelse(is.na(dd$yrs_quit), NA, ifelse(dd$yrs_quit < 10, "quit<10y", ifelse(dd$yrs_quit < 20, "quit10-20y", ifelse(dd$yrs_quit < 30, "quit20-30y", "quit30y+")))))),
               levels = c("never", "current", "quit<10y", "quit10-20y", "quit20-30y", "quit30y+"))
# baseline smokers not smoking at sampling (REDCap 2026-12) quit after 2014-17: <10 y before stool
dd$smk_t[cv$smoking == "former" & cv$smoking_bl %in% "current" & is.na(dd$smk_t)] <- "quit<10y"
print(table(dd$smk_t, useNA = "ifany"))
R$smoking <- est("age10 + sex + educ + bmi_cat + diet + alcohol + smk_t", dd, "^smk_t", "smoking_time_since_quit")

# 3. adiposity timing --------------------------------------------------------
dd$bmi_bl_z <- as.numeric(scale(d$bl_bmi)); dd$bmi_fu_z <- (d$fu_bmi - mean(d$bl_bmi, na.rm = TRUE)) / sd(d$bl_bmi, na.rm = TRUE)
dd$dw <- d$dweight; dd$dw[abs(dd$dw) > 30] <- NA                          # implausible self-report changes
sub3 <- complete.cases(dd[, c("bmi_bl_z", "bmi_fu_z", "dw")])
R$bmi_bl <- est("age10 + sex + educ + smoking + diet + bmi_bl_z", dd[sub3, ], "^bmi_bl_z", "BMI_2014-17_per_SD")
R$bmi_fu <- est("age10 + sex + educ + smoking + diet + bmi_fu_z", dd[sub3, ], "^bmi_fu_z", "BMI_2018_per_SD")
R$dweight <- est("age10 + sex + educ + smoking + diet + bmi_bl_z + I(dw/5)", dd[sub3, ], "dw", "weight_change_2014-18_per_5kg")

# 4. disease timeline --------------------------------------------------------
conds <- c("gerd_dyspepsia", "ibs_constip", "diverticular", "colorectal_polyp", "cancer_nonskin", "diabetes_t2", "hypertension",
           "dyslipidaemia", "obesity_dx", "depr_anx", "cvd", "hypothyroid", "copd_asthma", "h_pylori", "uti")
for (cnd in conds) {
  f <- dd[[paste0(cnd, "_first")]]
  dd$tl <- factor(ifelse(is.na(f), "never", ifelse(f >= 5, "before>=5y", ifelse(f >= 0, "before<5y", "after"))),
                  levels = c("never", "before>=5y", "before<5y", "after"))
  R[[paste0("tl_", cnd)]] <- est(paste(base, "+ tl"), dd, "^tl", paste0("timeline_", cnd))
}
# 5. negative controls -------------------------------------------------------
eh <- readRDS("reanalysis/out/01_ehr.rds"); eh <- eh[id %in% d$mic]
eh[, c10 := toupper(gsub("[^A-Za-z0-9]", "", ICD10))]
eh[, yrs := as.numeric(d$fecal_date[match(id, d$mic)] - as.Date(DATA)) / 365.25]
for (nc in list(c("injury", "^S|^T0|^T1[0-4]"), c("refraction_cataract", "^H52|^H25|^H26"))) {
  ids <- unique(eh[grepl(nc[2], c10) & yrs >= 0 & yrs <= 10, id])
  dd$ncx <- as.integer(dd$mic %in% ids); cat(nc[1], "exposed:", sum(dd$ncx), "\n")
  R[[paste0("nc_", nc[1])]] <- est(paste(base, "+ ncx"), dd, "^ncx$", paste0("negative_control_", nc[1]))
}
# healthcare-contact intensity (number of EHR records in 5y before stool) as a general confounding probe
nrec <- eh[yrs >= 0 & yrs <= 5, .N, by = id]; dd$nrec_log <- log1p(ifelse(is.na(match(dd$mic, nrec$id)), 0, nrec$N[match(dd$mic, nrec$id)]))
R$contacts <- est(paste(base, "+ nrec_log"), dd, "^nrec_log", "EHR_contacts_5y_log")
# 6. sensitivity: adjust for healthcare-contact intensity, counted WITHOUT infection records (avoids adjusting
#    away the exposure itself) and without the condition being analysed; injury control failed -> G3 partly tracks
#    general morbidity / healthcare contact
infre <- "^N30|^N390|^N10|^J0[1-3]|^J1[3-8]|^J20|^J32|^J40|^J42|^L0[0-8]|^K04[4-7]|^K05[0-3]|^K122"
nr2 <- eh[yrs >= 0 & yrs <= 5 & !grepl(infre, c10), .N, by = id]
dd$nrec2 <- log1p(ifelse(is.na(match(dd$mic, nr2$id)), 0, nr2$N[match(dd$mic, nr2$id)]))
R$abx_ehr_adjc <- est(paste(base, "+ nrec2 + inf_win"), dd, "^inf_win", "infection_window_EHR_adj_contacts")
R$abx_burden_adjc <- est(paste(base, "+ nrec2 + inf_5y_cat"), dd[dd$abx %in% "none", ], "^inf_5y_cat", "infection_burden_5y_no_abx3m_adj_contacts")
R$abx_self_adjc <- est(paste(base, "+ nrec2 + abx"), dd, "^abx", "abx_selfreport_adj_contacts")
R$smoking_adjc <- est("age10 + sex + educ + bmi_cat + diet + alcohol + nrec2 + smk_t", dd, "^smk_t", "smoking_time_since_quit_adj_contacts")
ids_inj <- unique(eh[grepl("^S|^T0|^T1[0-4]", c10) & yrs >= 0 & yrs <= 10, id]); dd$ncx <- as.integer(dd$mic %in% ids_inj)
R$nc_injury_adjc <- est(paste(base, "+ nrec2 + ncx"), dd, "^ncx$", "negative_control_injury_adj_contacts")
for (cnd in conds) {
  f <- dd[[paste0(cnd, "_first")]]
  dd$tl <- factor(ifelse(is.na(f), "never", ifelse(f >= 5, "before>=5y", ifelse(f >= 0, "before<5y", "after"))),
                  levels = c("never", "before>=5y", "before<5y", "after"))
  R[[paste0("tlc_", cnd)]] <- est(paste(base, "+ nrec2 + tl"), dd, "^tl", paste0("timeline_adj_contacts_", cnd))
}

out <- do.call(rbind, lapply(R, function(x) x[, c("analysis", "outcome", "term", "est", "se", "p", "n")]))
rownames(out) <- NULL
write.csv(out, "reanalysis/out/05_temporal.csv", row.names = FALSE)
tl_n <- sapply(conds, function(cnd) { f <- H[[paste0(cnd, "_first")]]; c(before5 = sum(f >= 5, na.rm = TRUE), before_lt5 = sum(f >= 0 & f < 5, na.rm = TRUE), after = sum(f < 0, na.rm = TRUE)) })
saveRDS(list(out = out, tl_n = tl_n, inf_tab = table(dd$inf_win), smk_tab = table(dd$smk_t)), "reanalysis/out/05_temporal.rds")
# derived timing variables, reused by the exploration figures (12_explore_figs.R)
saveRDS(dd[, c("mic", "inf_win", "inf_5y_cat", "smk_t", "nrec2")], "reanalysis/out/05_timing_vars.rds")
op <- options(width = 200)
print(subset(out, outcome == "G3" & grepl("adj_contacts", analysis)), digits = 3)
