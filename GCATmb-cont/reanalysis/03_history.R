# Phase C5 prep: dated disease/infection history relative to the stool sample (EHR primary care + hospital).
# For each condition: years between first diagnosis and stool date (positive = diagnosed before sampling).
# Infections commonly treated with antibiotics: episodes per window before sampling and time since the last one.
suppressMessages(library(data.table))
d <- readRDS("reanalysis/out/01_dat.rds")
eh <- readRDS("reanalysis/out/01_ehr.rds")
eh <- eh[id %in% d$mic]
eh[, c10 := toupper(gsub("[^A-Za-z0-9]", "", ICD10))]
eh[, c9 := gsub("[^0-9V]", "", ICD9)]
# ICD10 groups (primary), ICD9 fallbacks for older hospital records without ICD10
grp <- list(
  hypertension   = c("^I1[0-5]", "^40[1-5]"),
  diabetes_t2    = c("^E1[14]", "^250"),
  dyslipidaemia  = c("^E78", "^272"),
  obesity_dx     = c("^E66", "^2780"),
  cvd            = c("^I2[0-5]|^I6[3-4]|^G45|^I70", "^41[0-4]|^43[3-5]"),
  depr_anx       = c("^F3[23]|^F41", "^2962|^2963|^311|^3000"),
  gerd_dyspepsia = c("^K2[01]|^K2[5-9]|^K30", "^5308|^53[1-6]"),
  ibs_constip    = c("^K58|^K59", "^564"),
  diverticular   = c("^K57", "^562"),
  ibd            = c("^K5[01]", "^55[56]"),
  colorectal_polyp = c("^D12|^K635", "^2113|^5693"),
  cancer_nonskin = c("^C(?!44)", "^1[4-9][0-9]|^20[0-8]"),
  copd_asthma    = c("^J4[4-5]", "^49[1-3]|^496"),
  hypothyroid    = c("^E0[23]", "^244"),
  h_pylori       = c("^B9681|^B968", "^04186"),
  uti            = c("^N30|^N390|^N10", "^5990|^595|^590"),
  resp_bact_inf  = c("^J0[1-3]|^J1[3-8]|^J20|^J32|^J40|^J42", "^46[1-3]|^48[1-6]|^466|^490|^491"),
  skin_dental_inf = c("^L0[0-8]|^K04[4-7]|^K05[0-3]|^K122", "^68[0-6]|^522[4-7]"),
  gastroenteritis = c("^A0[0-9]", "^00[0-9]"))
hit <- function(r) grepl(r[1], eh$c10, perl = TRUE) | (is.na(eh$ICD10) | eh$ICD10 == "") & grepl(r[2], eh$c9, perl = TRUE)
st <- setNames(d$fecal_date, d$mic)
eh[, stool := st[id]]
eh[, yrs := as.numeric(stool - as.Date(DATA)) / 365.25]   # >0 before sampling
H <- data.frame(mic = d$mic)
for (g in names(grp)) {
  e <- eh[hit(grp[[g]])]
  first <- e[, .(first = max(yrs), last_before = suppressWarnings(min(yrs[yrs >= 0])), n_before = sum(yrs >= 0)), by = id]
  m <- match(H$mic, first$id)
  H[[paste0(g, "_first")]] <- first$first[m]         # years since first dx (NA never; negative = only after sampling)
  H[[paste0(g, "_last")]]  <- ifelse(is.finite(first$last_before[m]), first$last_before[m], NA)
  H[[paste0(g, "_n")]]     <- ifelse(is.na(m), 0L, first$n_before[m])
}
# infection episodes (antibiotic proxy): distinct dates per window before stool
inf <- eh[hit(grp$uti) | hit(grp$resp_bact_inf) | hit(grp$skin_dental_inf), .(id, yrs)]
inf <- unique(inf[yrs >= 0 & yrs <= 10])
win <- c(0, 0.25, 0.5, 1, 2, 5, 10)
for (i in 1:6) {
  w <- inf[yrs >= win[i] & yrs < win[i + 1], .N, by = id]
  H[[sprintf("inf_%g_%gy", win[i], win[i + 1])]] <- ifelse(is.na(match(H$mic, w$id)), 0L, w$N[match(H$mic, w$id)])
}
last_inf <- inf[, .(t = min(yrs)), by = id]
H$inf_last_yrs <- last_inf$t[match(H$mic, last_inf$id)]
# EHR coverage indicator: any record before sampling and first year with records
cov <- eh[, .(n = .N, first_rec = min(as.Date(DATA)), n_before = sum(yrs >= 0)), by = id]
H$ehr_n <- cov$n[match(H$mic, cov$id)]; H$ehr_first <- cov$first_rec[match(H$mic, cov$id)]
H$ehr_n_before <- cov$n_before[match(H$mic, cov$id)]
saveRDS(H, "reanalysis/out/03_history.rds")
cat("participants with any EHR record:", sum(!is.na(H$ehr_n)), "/", nrow(H), "; median first record year:",
    format(median(H$ehr_first, na.rm = TRUE)), "; stool->EHR end median yrs:",
    round(median(as.numeric(as.Date("2023-12-31") - d$fecal_date) / 365.25), 2), "\n")
tab <- t(sapply(names(grp), function(g) { f <- H[[paste0(g, "_first")]]
  c(ever = sum(!is.na(f)), before_5y_plus = sum(f >= 5, na.rm = TRUE), before_1_5y = sum(f >= 1 & f < 5, na.rm = TRUE),
    before_lt1y = sum(f >= 0 & f < 1, na.rm = TRUE), after_only = sum(f < 0, na.rm = TRUE)) }))
print(tab)
print(colSums(H[, grep("^inf_[0-9]", names(H))] > 0))
# agreement of EHR with questionnaire/rv24 disease flags
cat("digestive_rv24 vs EHR any GI (gerd/ibs/divert/ibd):\n")
gi <- !is.na(H$gerd_dyspepsia_first) & H$gerd_dyspepsia_first >= 0 | !is.na(H$ibs_constip_first) & H$ibs_constip_first >= 0 |
      !is.na(H$ibd_first) & H$ibd_first >= 0 | !is.na(H$diverticular_first) & H$diverticular_first >= 0
print(table(rv24 = d$Digestive_disease_rv24, ehr = gi))
print(table(HTA = d$HTA_rv24, ehr = !is.na(H$hypertension_first) & H$hypertension_first >= 0))
