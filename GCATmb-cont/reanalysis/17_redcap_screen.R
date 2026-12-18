# Screen of REDCap export 2026-12-10 variables NOT used before (pre-analytics, FIT, BGI QC, oral/saliva questionnaire,
# household/pets, unused stool items) against G1-G3 and H. Exploratory: model A = age, sex, batch, raw depth;
# model B adds Bristol, antibiotics, PPI (the strongest known drivers) to see what survives.
# Output: reanalysis/out/17_redcap_screen.csv
suppressMessages({library(data.table)})
source("reanalysis/00_covars.R")
d <- readRDS("reanalysis/out/01_dat.rds"); ax <- readRDS("reanalysis/out/02d_axes.rds"); cv <- mkcov(d)
Y <- data.frame(scale(ax$S)); names(Y) <- c("G1", "G2", "G3"); Y$H <- (Y$G1 - Y$G3) / sqrt(2)
r <- read.csv("redcap/GCATMbEnquesta_DATA_LABELS_2026-12-10_1615.csv", sep = ";", check.names = FALSE, fileEncoding = "UTF-8-BOM")
names(r) <- make.unique(names(r))
r <- r[match(as.numeric(d$id_icobiobanc), as.numeric(r[["ID Icobiobanc:"]])), ]
cat("REDCap rows matched:", sum(!is.na(r[[1]])), "/", nrow(d), "\n")
col <- function(pat) { k <- grep(pat, names(r), fixed = TRUE); stopifnot(length(k) >= 1); r[[k[1]]] }
yes <- function(x, lv = "^Si") ifelse(is.na(x) | x == "" | grepl("No lo se", x), NA, as.integer(grepl(lv, x)))
cnt <- function(q, n) { a <- col(q); v <- suppressWarnings(as.numeric(col(n))); ifelse(grepl("^No$", a), 0, ifelse(grepl("^Si", a), v, NA)) }
ord <- function(x, lv) { v <- match(x, lv) - 1; v }   # ordinal score, NA for unlisted
freq7 <- c("Nunca", "Raramente", "Varias veces al mes", "Una vez a la semana", "Varias veces a la semana", "Cada día")
self5 <- c("Muy pobre", "Pobre", "Normal", "Buena", "Muy buena")

X <- data.frame(
  # pre-analytics and sample QC
  days_to_processing = suppressWarnings(as.numeric(col("recollida de la femta fins el processament"))),
  days_at_minus20 = suppressWarnings(as.numeric(col("Nº de dies (femta 2ml)"))),
  fecal_hour = suppressWarnings(as.numeric(sub(":.*", "", col("Hora:")))),
  dna_conc_log = log(suppressWarnings(as.numeric(col("BGI Concentration")))),
  dna_degraded_complete = as.integer(col("BGI Sample integrity") == "Degraded completely"),
  bgi_level_C = as.integer(col("BGI Test Result") == "Level C"),
  # FIT (faecal haemoglobin)
  fit_detectable = as.integer(suppressWarnings(as.numeric(col("Resultat FIT quantitatiu"))) > 0),
  fit_positive = as.integer(grepl("\\+", col("Resultat FIT qualitatiu"))),
  screening_area = suppressWarnings(as.numeric(col("Àrea influència cribratge"))),
  # oral health
  fillings_n = cnt("¿Tiene algún empaste dental?", "¿Cuantos? (Empaste dental)"),
  teeth_lost_n = cnt("¿Ha perdido algún diente?", "¿Cuantos? (Pérdida dientes)"),
  denture_any = pmax(yes(col("Dentadura postiza parcial")), yes(col("Dentadura postiza superior")), yes(col("Dentadura postiza inferior")), na.rm = TRUE),
  dry_mouth = yes(col("¿Tiene la boca seca?")),
  gum_bleeding = yes(col("¿Sangran las encías"), "^(Si|A veces)"),
  teeth_selfrated = ord(col("Dientes"), self5),
  gums_selfrated = ord(col("Encías"), self5),
  brushing_per_day = ord(col("8. ¿Cuántas veces al día se lava los dientes?"), c("Nunca", "Una vez al día", "Dos veces al día", "Tres veces al día", "Cuatro veces al día")),
  floss = ord(col("¿Utiliza hilo dental?"), c("No", "A veces", "Si")),
  mouthwash = yes(col("11. ¿Usa algún colutorio?")),
  dentist_lt6m = as.integer(col("12. ¿Cuándo fue su última visita al dentista?") == "Menos de 6 meses"),
  cigarettes_now = ord(col("Cigarrillos/Tabaco de liar"), freq7),
  # household and environment
  household_n = suppressWarnings(as.numeric(col("¿Cuántas personas en total conviven"))),
  years_residence = suppressWarnings(as.numeric(col("¿Cuántos años hace que vive en la misma residencia?"))),
  damp_home = yes(col("humedades")),
  dog = yes(col("algún perro")),
  cat = yes(col("algún gato")),
  kissing_partner = yes(col("bese frecuentemente"), "^(Si|A veces)"),
  # stool-questionnaire items not used so far
  prebiotic_fibre_suppl = as.integer(!col("Suplementos prebióticos (inulina, FOS, GOS, etc.)") %in% c("Nunca", "") | !col("Suplementos de fibra (Metamucil") %in% c("Nunca", "")),
  on_diet = yes(col("9. ¿Está haciendo alguna dieta actualmente?")),
  diet_weight_loss = as.integer(col("choice=Para perder peso") == "Seleccionados"),
  diet_gluten_free = as.integer(col("choice=Sin gluten") == "Seleccionados"),
  predimed_stool = suppressWarnings(as.numeric(col("Predimed score (max 10 - calculated accounting")))
)
X[is.na(r[[1]]), ] <- NA
X$prebiotic_fibre_suppl[is.na(col("Suplementos prebióticos (inulina, FOS, GOS, etc.)"))] <- NA
# skewed counts -> log1p so one SD is not driven by a few outliers
for (v in c("days_at_minus20", "fillings_n", "teeth_lost_n", "years_residence")) X[[v]] <- log1p(X[[v]])

base <- data.frame(age10 = cv$age10, sex = cv$sex, batch = d$batch, log_raw = d$log_raw)
adjB <- data.frame(bristol = cv$bristol, abx = cv$abx, ppi = cv$ppi)
one <- function(v, y, extra) {
  x <- X[[v]]; bin <- all(x %in% c(0, 1, NA)); if (!bin) x <- as.numeric(scale(x))
  dd <- data.frame(y = Y[[y]], x = x, base); if (extra) dd <- cbind(dd, adjB); dd <- dd[complete.cases(dd), ]
  if (sum(dd$x != 0) < 20 || (bin && sum(dd$x == 1) < 20)) return(NULL)
  cf <- summary(lm(y ~ ., dd))$coefficients["x", ]
  data.frame(var = v, type = if (bin) "binary (1 vs 0)" else "per SD", n = nrow(dd), n_exposed = if (bin) sum(dd$x) else NA,
             axis = y, model = if (extra) "B" else "A", beta = cf[1], se = cf[2], p = cf[4])
}
res <- rbindlist(lapply(names(X), function(v) rbindlist(lapply(names(Y), function(y) rbind(one(v, y, FALSE), one(v, y, TRUE))))))
res[, q := p.adjust(p, "BH"), by = model]
fwrite(res, "reanalysis/out/17_redcap_screen.csv")
cat("\nCompleteness among analysed samples:\n"); print(sapply(X, function(x) sum(!is.na(x))))
w <- res[, .(n = max(n), best_q_A = min(q[model == "A"]), best_q_B = min(q[model == "B"]),
             top = paste(axis[model == "B"][which.min(p[model == "B"])], sprintf("%+.2f", beta[model == "B"][which.min(p[model == "B"])]))), by = var]
cat("\nVariables ordered by strongest signal (BH q across vars x axes, model B):\n"); print(w[order(best_q_B)], digits = 2)
