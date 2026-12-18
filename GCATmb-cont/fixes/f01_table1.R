# Table 1 regenerated from the analysed set (N=1,292, GCAT_phyloseqobject_BEC_net.rds) and compared row by row
# with Tables_GCATmb_v6.xlsx. Error fixed: several rows came from the 1,300-sample set.
suppressMessages({library(phyloseq); library(openxlsx)})
P <- "/mnt/nas-0/hydra/ubs/shared/projects/microbiome/GCATmb"
sd <- data.frame(sample_data(readRDS(file.path(P, "1_preprocessing/6_post_kraken/GCAT_phyloseqobject_BEC_net.rds"))))
W <- sd$Sex == "Female"; M <- sd$Sex == "Male"
yes <- function(v, sub = rep(TRUE, nrow(sd))) { x <- sd[[v]][sub]; c(n = sum(x == "Yes", na.rm = TRUE), d = sum(sub)) }
lev <- function(v, l) c(n = sum(sd[[v]] == l, na.rm = TRUE), d = nrow(sd))
# label in xlsx -> (count, denominator); denominators as in the original (women/men rows over each sex)
cat_rows <- list(
  "Female" = lev("Sex", "Female"),
  "Rural areas" = lev("Exposome_urbanization", "Rural_areas"), "Semi-urban areas" = lev("Exposome_urbanization", "Semidense_area"),
  "Urban areas" = lev("Exposome_urbanization", "Cities"),
  "Barcelona" = lev("Province", "Barcelona"), "Girona" = lev("Province", "Girona"), "Lleida" = lev("Province", "Lleida"), "Tarragona" = lev("Province", "Tarragona"),
  "Without / Primary studies" = lev("Studies", "Without / Primary studies"), "Secondary / Professional studies" = lev("Studies", "Secondary / Professional studies"),
  "University studies" = lev("Studies", "University studies"),
  "White/Caucasian" = lev("Ethnicity", "White/Caucasian"), "Hispanic/Latin" = lev("Ethnicity", "Hispanic/Latin"), "Other" = lev("Ethnicity", "Other"),
  "Hypertension" = yes("HTA_rv24"), "Hypercholesterolemia" = yes("Hypercholesterolemia_rv24"),
  "Normal / Underweight" = lev("bmi", "Normal / Underweight"), "Overweight" = lev("bmi", "Overweight"), "Obese" = lev("bmi", "Obese"),
  "Smoking: Current" = lev("smoking_habit_rv", "smoker"), "Smoking: Former" = lev("smoking_habit_rv", "ex-smoker"), "Never" = lev("smoking_habit_rv", "non smoker"),
  "Alcohol: Current" = lev("Alcohol_consumption", "Current"), "Alcohol: Former" = lev("Alcohol_consumption", "Former"),
  "Never or < 1 times/month" = lev("Alcohol_consumption", "never or < 1/month"),
  "Diabetes (yes)" = yes("Diabetes_rv24"), "Psoriasis" = yes("Psoriasis_rv24"), "Arthritis" = yes("Arthritis_rv24"),
  "Any autoimmune diseases" = yes("Autoimmune_diseases_rv24"),
  "Stroke" = yes("Stroke_rv24"), "Angina" = yes("Angina_rv24"), "Heart attack" = yes("Heart_attack_rv24"), "Any cardiovascular disease" = yes("Cardiobascular_disease_rv24"),
  "Helicobacter infection" = yes("Helicobacter_rv24"), "Inflammatory bowel disease (IBD)" = yes("IBD"), "Adenoma / polyp" = yes("adenoma_polyp_rv24"),
  "Colorectal cancer" = yes("CRC_rv24"), "Any digestive disease" = yes("Digestive_disease_rv24"),
  "Rhinitis" = yes("Rinitis_rv24"), "COPD" = yes("EPOC_rv24"), "Asthma" = yes("Asma_rv24"), "Any respiratory disease" = yes("Respiratory_diseases_rv24"),
  "Cancer" = yes("cancer_rv24"),
  "Oral contraceptive use (yes)" = yes("Oral_contraceptive_rv", W), "Hormone replacement therapy use (yes)" = yes("Hormone_replacement_therapy_rv", W),
  "Fibroadenoma" = yes("Fibroadenoma_rv24", W), "Breast cyst" = yes("Breast_cyst_rv", W), "Other benign breast condition" = yes("Breast_other", W),
  "Breast cancer" = yes("BC_rv24", W), "Any breast related conditions" = yes("Breast_disease_rv24", W),
  "Prostate cancer" = yes("PC_rv24", M),
  "No medication" = lev("med_category", "No medication"), "Non-antibiotic medication" = lev("med_category", "Non-antibiotic medication"),
  "Antibiotics use" = lev("med_category", "Antibiotics"),
  "Probiotics (yes last week)" = yes("last_week_probiotic"), "Prebiotic (yes last week)" = yes("last_week_prebiotic"))
new <- do.call(rbind, lapply(names(cat_rows), function(k) data.frame(row = k, n = cat_rows[[k]][["n"]], denom = cat_rows[[k]][["d"]],
  pct = round(100 * cat_rows[[k]][["n"]] / cat_rows[[k]][["d"]], 1))))
# men with a breast condition (Breast_disease counted in men?) - flag for the text
breast_in_men <- sum(sd$Breast_disease_rv24 == "Yes" & M, na.rm = TRUE)
ms <- function(x) sprintf("%.1f (%.1f)", mean(x, na.rm = TRUE), sd(x, na.rm = TRUE))
mi <- function(x) sprintf("%.1f (%.1f)", median(x, na.rm = TRUE), IQR(x, na.rm = TRUE))
cont <- data.frame(row = c("Age (mean(SD))", "Age at menarche (years) (mean(SD))", "Physical activity (MET-h/week) (median (IQR))",
                           "Sedentary behaviour (h/day) (median (IQR))", "Diet Score Weighted (median (IQR))"),
  value = c(ms(sd$Age), ms(sd$Age_st_menarche[W]), mi(sd$phyA_mets_week_rv), mi(sd$Sedentarisme_laborable_tiempo_fw), mi(sd$diet_score_weighted)))

## old values from the manuscript xlsx (two side-by-side blocks: cols 1-3 and 5-7)
x <- as.data.frame(readxl::read_excel(file.path(P, "article/1_descriptive/Tables_GCATmb_v6.xlsx"), sheet = "Table 1",
                                      col_names = FALSE, col_types = "text", .name_repair = "minimal"))
old <- rbind(setNames(x[, 1:3], c("row", "n", "pct")), setNames(x[, 5:7], c("row", "n", "pct")))
old <- old[!is.na(old$row) & !is.na(old$n), ]
# disambiguate repeated labels (Current/Former in smoking and alcohol blocks) by order of appearance
cur <- which(old$row == "Current"); old$row[cur] <- c("Smoking: Current", "Alcohol: Current")
frm <- which(old$row == "Former"); old$row[frm] <- c("Smoking: Former", "Alcohol: Former")
cmp <- merge(new, setNames(old, c("row", "n_v6", "pct_v6")), by = "row", all.x = TRUE, sort = FALSE)
cmp$n_v6 <- suppressWarnings(as.numeric(cmp$n_v6)); cmp$pct_v6 <- round(as.numeric(cmp$pct_v6), 1)
cmp$changed <- with(cmp, is.na(n_v6) | n != n_v6 | abs(pct - pct_v6) > 0.15)  # >rounding
cmp <- cmp[match(names(cat_rows), cmp$row), ]
cont$value_v6 <- old$n[match(cont$row, old$row)]
num <- function(s) as.numeric(regmatches(s, gregexpr("[0-9.]+", s))[[1]])
cont$changed <- mapply(function(a, b) any(abs(num(a) - num(b)) > 0.15), cont$value, cont$value_v6)
saveRDS(list(cat = cmp, cont = cont, breast_in_men = breast_in_men), "fixes/out/f01_table1.rds")
wb <- createWorkbook(); addWorksheet(wb, "Table 1 (N=1292)"); writeData(wb, 1, cmp)
writeData(wb, 1, cont, startRow = nrow(cmp) + 3); saveWorkbook(wb, "fixes/out/Table1_corrected.xlsx", overwrite = TRUE)
cat("changed categorical rows:\n"); print(cmp[cmp$changed, ], row.names = FALSE)
cat("\ncontinuous:\n"); print(cont, row.names = FALSE)
cat("\nmen with Breast_disease = Yes:", breast_in_men, "\n")
