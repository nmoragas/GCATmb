# Build the analysis dataset for the reanalysis (phase C2).
# Links: sample (id_icobiobanc) -> entity_id -> MIC id (EHR, baseline 2014-17, follow-up 2018).
# Output: reanalysis/out/01_dat.rds (one row per analysed sample, same order as audit core CLR).
suppressMessages({library(data.table)})
E <- "epi/GCAT_EpiMb_Freeze_2025"
core <- readRDS("audit/out/02_core.rds")
sd <- core$sd
sd$sample <- rownames(core$clr)
stopifnot(identical(rownames(sd), sd$sample))
sd$id_icobiobanc <- as.character(as.numeric(sd$sample))

# --- stool questionnaire (REDCap): Bristol, medication items, laxatives
# read.csv + numeric ids: fread typed the (partly negative, large) ids differently and the merge lost ~600 rows
fq <- as.data.table(read.csv("epi/GCATMbEnquesta-FecalenqseqNM_DATA_2025-07-25.csv"))
fq[, id_icobiobanc := as.character(as.numeric(id_icobiobanc))]
bt <- as.matrix(fq[, paste0("fecal_type___", 1:7), with = FALSE])
# mean of ticked Bristol types (several ticks possible)
fq[, bristol := ifelse(rowSums(bt) > 0, (bt %*% 1:7) / rowSums(bt), NA_real_)]
keep <- c("id_icobiobanc", "bristol", "oral_antibiotic", "antibiotic_injection", "stomach_protector",
          "heartburn_medication", "colonoscopy", "hospitalized", "last_week_laxant",
          "last_week_stool_softener", "antibiotics_last_month", "fecal_hour",
          "deposition_any", "deposition_hard_ball", "deposition_watery")
fq <- unique(fq[, ..keep], by = "id_icobiobanc")
d <- merge(sd, fq, by = "id_icobiobanc", all.x = TRUE, sort = FALSE)
cat("stool questionnaire matched:", sum(!is.na(d$bristol)), "/", nrow(d), "\n")

# --- id conversor entity_id <-> MIC
cv <- fread(file.path(E, "PI-2021-09_MICROBIOMA_ids_conversor_INTERN.csv"))
cv[, entity_id := sub("^=", "", entity_id)]
d <- merge(d, cv, by = "entity_id", all.x = TRUE, sort = FALSE)
setnames(d, "id", "mic")
cat("MIC id matched:", sum(!is.na(d$mic)), "\n")

# --- baseline date, measured BMI, baseline smoking
pa <- fread(file.path(E, "baseline/MIC_participants_nivell1.csv"))
pa[, bl_date := as.Date(substr(Admin.Participant.captureStartDate, 1, 10))]
pa[, birth := as.Date(Admin.Participant.birthDate)]
me <- fread(file.path(E, "baseline/MIC_mesures_nivell1.csv"), na.strings = c("NULL", "NA", ""))
q0 <- fread(file.path(E, "baseline/MIC_questionari_nivell1.csv"), na.strings = c("NULL", "NA", ""),
            select = c("id", "FUMAR_100", "FUMAR_ACTUALIDAD"))
d <- merge(d, pa[, .(mic = id, bl_date, birth)], by = "mic", all.x = TRUE, sort = FALSE)
d <- merge(d, me[, .(mic = id, bl_weight = as.numeric(CALC_AVG_PESO), bl_height = as.numeric(CALC_AVG_HEIGHT),
                     bl_bmi = as.numeric(BMI), bl_waist = as.numeric(CALC_AVG_CINTURA))],
           by = "mic", all.x = TRUE, sort = FALSE)
d <- merge(d, q0[, .(mic = id, bl_smk100 = FUMAR_100, bl_smk_now = FUMAR_ACTUALIDAD)], by = "mic", all.x = TRUE, sort = FALSE)

# --- follow-up 2018: date, weight, smoking
q1 <- fread(file.path(E, "followup/MIC_fu_questionari_nivell1.csv"), na.strings = c("NULL", "NA", ""),
            select = c("id", "FECHA_ENVIO", "PESO_ACTUAL", "TABACO_HABITO", "TABACO_CAMBIO"))
d <- merge(d, q1[, .(mic = id, fu_date = as.Date(substr(FECHA_ENVIO, 1, 10)), fu_weight = as.numeric(PESO_ACTUAL),
                     fu_smk = TABACO_HABITO, fu_smk_change = TABACO_CAMBIO)], by = "mic", all.x = TRUE, sort = FALSE)

# --- EHR diagnoses (primary care AP + hospital CMBD AH), dated
eh <- fread(file.path(E, "EHR/MIC_EHR24_Diagnostics_amb_CMBD.csv"), na.strings = c("NA", ""))
eh[, DATA := as.IDate(DATA)]
cat("EHR rows:", nrow(eh), " ids:", uniqueN(eh$id), " date range:", format(range(eh$DATA, na.rm = TRUE)), "\n")
saveRDS(eh, "reanalysis/out/01_ehr.rds")

# sequencing batch = BGI shipment (2024-02-19 vs 2024-04-16); HUMAnN tables were not ConQuR-corrected
lab <- read.csv("epi/Ids_GCATMicrobioma_BGI_Proquinorte_sexe_edat_municipi_1300_label.csv")
d$batch <- factor(ifelse(as.Date(lab$date_send_stool_mb[match(as.numeric(d$id_icobiobanc), as.numeric(lab$id_icobiobanc))]) < as.Date("2024-03-01"), "B1", "B2"))
d <- as.data.frame(d)
d <- d[match(rownames(core$clr), d$sample), ]
# depth = total ConQuR-corrected Bracken counts (log10), technical covariate (correlates with PC1)
d$log_depth <- log10(rowSums(readRDS("audit/out/09_inputs.rds")$cnt))
# raw read pairs (sequencing output, nearly constant ~24M) vs classified reads: classified depth mostly reflects
# composition-dependent classification rate, so models adjust for raw depth only
dep <- read.delim("/mnt/nas-0/hydra/ubs/shared/projects/microbiome/GCATmb/1_preprocessing/count_reads/raw_depth_results/per_sample_depth.tsv")
d$log_raw <- log10(dep$read_pairs[match(d$sample, sub("[A-Z]$", "", dep$sample))])  # ids carry a B/C suffix
d$class_rate <- 10^d$log_depth / 10^d$log_raw
stopifnot(identical(d$sample, rownames(core$clr)))
d$fecal_date <- as.Date(d$fecal_date)
d$yrs_bl_to_stool <- as.numeric(d$fecal_date - d$bl_date) / 365.25
d$fu_bmi <- d$fu_weight / (d$bl_height / 100)^2
d$dweight <- d$fu_weight - d$bl_weight

# --- REDCap export 2026-12-10 (screened in 17_redcap_screen.R): tobacco at sampling (saliva questionnaire), FIT, BGI DNA yield,
# and the stool-questionnaire food items already converted by REDCap to servings/day (contemporaneous diet, last week)
rc <- read.csv("redcap/GCATMbEnquesta_DATA_LABELS_2026-12-10_1615.csv", sep = ";", check.names = FALSE, fileEncoding = "UTF-8-BOM")
names(rc) <- make.unique(names(rc))
rc <- rc[match(as.numeric(d$id_icobiobanc), as.numeric(rc[["ID Icobiobanc:"]])), ]
rcol <- function(pat) rc[[grep(pat, names(rc), fixed = TRUE)[1]]]
d$cig_now <- match(rcol("Cigarrillos/Tabaco de liar"), c("Nunca", "Raramente", "Varias veces al mes", "Una vez a la semana", "Varias veces a la semana", "Cada día")) - 1
d$fit_ngml <- suppressWarnings(as.numeric(rcol("Resultat FIT quantitatiu")))
d$dna_conc <- suppressWarnings(as.numeric(rcol("BGI Concentration")))
spd <- grep("\\(per day\\)$", names(rc), value = TRUE)        # 29 food items, servings/day
fq_day <- sapply(spd, function(v) suppressWarnings(as.numeric(rc[[v]])))
colnames(fq_day) <- paste0("sq_", gsub("[^a-z]+", "_", tolower(sub(" \\(per day\\)$", "", spd))))
d <- cbind(d, fq_day)
d$sq_predimed <- suppressWarnings(as.numeric(rcol("Predimed score (max 10 - calculated accounting")))
d$sq_diet_ok <- rcol("Inclusion Criteria for Diet Analysis") %in% "Sí"
cat("REDCap 2026-12-10 matched:", sum(!is.na(rc[[1]])), "; cig_now", sum(!is.na(d$cig_now)), "; FIT", sum(!is.na(d$fit_ngml)),
    "; DNA", sum(!is.na(d$dna_conc)), "; diet ok", sum(d$sq_diet_ok), "\n")
saveRDS(d, "reanalysis/out/01_dat.rds")
print(summary(d[, c("bristol", "yrs_bl_to_stool", "bl_bmi", "fu_bmi", "dweight")]))
for (v in c("oral_antibiotic", "antibiotic_injection", "stomach_protector", "heartburn_medication",
            "antibiotics_last_month", "bl_smk_now", "fu_smk", "fu_smk_change", "last_week_laxant")) {
  cat("--", v, "\n"); print(table(d[[v]], useNA = "ifany")) }
print(table(d$antibiotics, d$oral_antibiotic, useNA = "ifany"))
print(table(d$med_category, d$stomach_protector, useNA = "ifany"))
print(table(d$smoking_habit_rv, d$bl_smk_now, useNA = "ifany"))
