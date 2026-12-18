# Phase E1: better diet determinants from the GCAT follow-up FFQ (2018, 129 items, Spanish validated 9-category FFQ)
# and the baseline MEDAS (14-item PREDIMED score). Replaces the single stool-questionnaire diet score of 04.
# Outputs: food-group associations with G1-G3 (fully adjusted model C) and diet-block unique R2 for alternative diet codings.
suppressMessages({library(data.table); library(sandwich); library(lmtest)})
source("reanalysis/00_covars.R")
E <- "epi/GCAT_EpiMb_Freeze_2025"
d <- readRDS("reanalysis/out/01_dat.rds"); ax <- readRDS("reanalysis/out/02d_axes.rds"); cv <- mkcov(d)

## 1. FFQ -> servings/day. Category midpoints of the 9-level frequency scale (never/<1 month ... >6/day)
q <- fread(file.path(E, "followup/MIC_fu_questionari_nivell1.csv"), na.strings = c("NULL", "NA", ""), colClasses = "character")
q <- q[match(d$mic, q$id)]
ff <- setdiff(grep("^CONSUMO_", names(q), value = TRUE), "CONSUMO_ENUNCIADO")
spd <- c(0, 2 / 30, 1 / 7, 3 / 7, 5.5 / 7, 1, 2.5, 5, 6.5)
F <- sapply(ff, function(v) spd[suppressWarnings(as.integer(q[[v]]))])
answered <- rowMeans(!is.na(F)); F[is.na(F)] <- 0   # unanswered item in a >=80%-complete FFQ = not consumed (usual convention)
F[answered < 0.8, ] <- NA
cat("FFQ >=80% complete:", sum(answered >= 0.8), "of", nrow(d), "\n")
lag <- as.numeric(d$fecal_date - as.Date(substr(q$FECHA_ENVIO, 1, 10))) / 365.25
cat("years FFQ -> stool: "); print(round(quantile(lag, c(0, .25, .5, .75, 1), na.rm = TRUE), 1))

g <- function(...) { p <- paste0("^CONSUMO_(", paste(c(...), collapse = "|"), ")$"); rowSums(F[, grep(p, ff, value = TRUE), drop = FALSE]) }
FG <- data.frame(
  milk = g("LACTICOS_LECHE_.*", "LACTICOS_BATIDOS"),
  yogurt = g("LACTICOS_YOGUR", "LACTICOS_PETIT_SUISSE"),
  cheese = g("LACTICOS_QUESO_.*", "LACTICOS_REQUESON"),
  eggs_white_meat = g("BLANCAS_.*"),
  red_meat = g("ROJAS_(TERNERA|CERDO|CORDERO|HIGADO|VISCERAS)"),
  processed_meat = g("ROJAS_(JAMON_SERRANO|JAMON_YORK|EMBUTIDO|PATE|HAMBURGUESA|BACON)"),
  fish = g("PESCADO_.*"),
  vegetables = g("VERDURAS_(ACELGAS|COL|LECHUGA|TOMATE|ZANAHORIA|JUDIAS|BERENJENA|PIMIENTO|ESPARRAGOS|GAZPACHO|OTRAS|CEBOLLA|AJO|PEREJIL|SETAS)"),
  potatoes = g("VERDURAS_PATATAS_.*"),
  fruit = g("FRUTAS_(NARANJA|PLATANO|MANZANA|FRESAS|CEREZAS|MELOCOTON|SANDIA|MELON|KIWI|UVAS|DATILES)", "BEBIDAS_ZUMO_N.*"),
  nuts = g("FRUTAS_(ALMENDRAS|NUECES)"),
  legumes = g("LEGUMBRES_(LENTEJAS|ALUBIAS|GARBANZOS|GUISANTES)"),
  refined_grains = g("LEGUMBRES_(PAN_BLANCO|CEREALES_DESAYUNO|ARROZ|PASTA|PIZZA)"),
  whole_grains = g("LEGUMBRES_(PAN_INTEGRAL|CEREALES_INTEGRALES)", "BOLLERIA_GALLETAS_INTEGRALES"),
  olive_oil = g("GRASA_ACEITE_OLIVA.*", "FRUTAS_OLIVAS"),
  other_fats = g("GRASA_(ACEITE_MAIZ|ACEITE_GIRASOL|ACEITE_SOJA|ACEITE_MEZCLA|MARGARINA|MANTEQUILLA|MANTECA)", "LACTICOS_NATA"),
  sweets = g("BOLLERIA_(GALLETAS|GALLETAS_CHOCOLATE|REPOSTERIA|INDUSTRIAL|DONUTS|MAGDALENAS|PASTELES|CHURROS|CHOCOLATES|CACAO_POLVO|TURRON|MANTECADOS)",
             "LACTICOS_(NATILLAS|HELADO|LECHE_CONDENSADA)", "MISCELANIA_(MERMELADA|AZUCAR|MIEL)", "FRUTAS_ALMIBAR"),
  sugary_drinks = g("BEBIDAS_AZUCAR", "BEBIDAS_ZUMO_ENVASADO"),
  diet_drinks = g("BEBIDAS_LIGHT"),
  snacks_fried = g("MISCELANIA_(SNACKS|CROQUETAS|MAYONESA)", "VERDURAS_PATATAS_FRITAS_COMERCIALES"),
  coffee = g("BEBIDAS_CAFE", "BEBIDAS_CAFE_DESCAFEINADO"),
  tea = g("BEBIDAS_TE"),
  wine = g("BEBIDAS_VINO_.*"),
  beer_spirits = g("BEBIDAS_(CERVEZA|LICOR|ALCOHOL_DESTILADO)"))
FGz <- as.data.frame(scale(log1p(FG)))          # log1p tames the right skew; per-SD effects
tot_serv <- as.numeric(scale(log1p(rowSums(F)))) # crude energy proxy (no nutrient database for this FFQ)

## 2. Diet indices
# aMED (Fung 2005) without the alcohol item (alcohol is already a model covariate): +1 above sex-specific median for beneficial groups, below for meat
med <- function(x) ave(x, cv$sex, FUN = function(v) as.integer(v > median(v, na.rm = TRUE)))
amed <- with(FG, med(vegetables) + med(legumes) + med(fruit) + med(nuts) + med(whole_grains) + med(fish) + med(olive_oil) +
                  (1 - med(red_meat + processed_meat)))
# plant-food / fibre proxy (servings of fibre-rich plant foods)
plant <- as.numeric(scale(log1p(with(FG, vegetables + fruit + legumes + whole_grains + nuts))))
bq <- fread(file.path(E, "baseline/MIC_questionari_nivell1.csv"), na.strings = c("NULL", "NA", ""), select = c("id", "predimed_score"))
medas <- as.numeric(bq$predimed_score[match(d$mic, bq$id)])
# data-driven dietary patterns: varimax PCA of standardised food groups (alcohol groups excluded, in the model already)
fgp <- setdiff(names(FGz), c("wine", "beer_spirits"))
okf <- complete.cases(FGz)
pcf <- prcomp(FGz[okf, fgp]); vr <- varimax(pcf$rotation[, 1:2] %*% diag(pcf$sdev[1:2]))
Lp <- unclass(vr$loadings); Sp <- matrix(NA, nrow(d), 2); Sp[okf, ] <- scale(as.matrix(FGz[okf, fgp]) %*% (pcf$rotation[, 1:2] %*% vr$rotmat))
# orient: pattern 1 positive with vegetables ("prudent"), pattern 2 positive with processed meat ("western")
ip <- which.max(abs(Lp["vegetables", ])); iw <- 3 - ip
Sp <- cbind(prudent = Sp[, ip] * sign(Lp["vegetables", ip]), western = Sp[, iw] * sign(Lp["processed_meat", iw]))
Lp <- cbind(prudent = Lp[, ip] * sign(Lp["vegetables", ip]), western = Lp[, iw] * sign(Lp["processed_meat", iw]))
cat("dietary pattern loadings:\n"); print(round(Lp, 2))
DI <- data.frame(diet_old = cv$diet, medas = as.numeric(scale(medas)), amed = as.numeric(scale(amed)), plant = plant, Sp, tot_serv = tot_serv)
cat("correlations among diet codings:\n"); print(round(cor(DI, use = "pairwise"), 2))

## 3. Food-group associations with G1-G3, model C (all non-diet covariates) + total servings; BH over groups x gradients
Y <- as.data.frame(ax$S[, c("G1", "G2", "G3")])
base <- c("log_raw", "dna_log", "age10", "sex", "educ", "bmi_cat", "smoking", "alcohol", "pa_mets", "digestive", "hypertension", "diabetes", "hyperchol",
          "cvd", "cancer", "autoimm", "respir", "abx", "ppi", "laxative", "probiotic", "bristol", "fit")
dd <- cbind(Y, cv[, setdiff(base, "log_raw")], log_raw = d$log_raw, FGz, DI)
cc <- complete.cases(dd[, c(base, names(FGz), names(DI))])
D0 <- dd[cc, ]; cat("complete cases:", nrow(D0), "\n")
hc <- function(m, term) { ct <- coeftest(m, vcov = vcovHC(m, "HC3")); ci <- coefci(m, vcov. = vcovHC(m, "HC3"))
  c(est = ct[term, 1], lo = ci[term, 1], hi = ci[term, 2], p = ct[term, 4]) }
fg <- do.call(rbind, lapply(names(Y), function(y) do.call(rbind, lapply(c(names(FGz), names(DI)), function(x) {
  adj <- if (x %in% c("tot_serv", "diet_old", "medas")) base else c(base, "tot_serv")
  data.frame(outcome = y, exposure = x, n = nrow(D0), as.list(hc(lm(reformulate(c(adj, x), y), data = D0), x))) }))))
fg$q <- p.adjust(fg$p, "BH")
write.csv(fg, "reanalysis/out/09_diet_assoc.csv", row.names = FALSE)
cat("food groups / indices with q<0.05:\n"); print(fg[fg$q < 0.05, ], digits = 2, row.names = FALSE)

## 4. Diet-block unique R2 under alternative codings (model C otherwise), bootstrap CI and permutation null (diet block shuffled jointly)
codings <- list(old_score = "diet_old", medas = "medas", amed = "amed", patterns = c("prudent", "western"),
                food_groups = c(setdiff(names(FGz), c("wine", "beer_spirits")), "tot_serv"),
                old_plus_food_groups = c("diet_old", setdiff(names(FGz), c("wine", "beer_spirits")), "tot_serv"))
ur2 <- function(dat, y, x) summary(lm(reformulate(c(base, x), y), data = dat))$r.squared - summary(lm(reformulate(base, y), data = dat))$r.squared
set.seed(21)
bl <- do.call(rbind, lapply(names(Y), function(y) do.call(rbind, lapply(names(codings), function(k) { x <- codings[[k]]
  b <- replicate(200, ur2(D0[sample(nrow(D0), replace = TRUE), ], y, x))
  nul <- replicate(200, { Dp <- D0; Dp[, x] <- Dp[sample(nrow(Dp)), x]; ur2(Dp, y, x) })
  data.frame(outcome = y, coding = k, df = length(x), r2_unique = ur2(D0, y, x), lo = quantile(b, .025), hi = quantile(b, .975),
             null_mean = mean(nul), p_perm = mean(nul >= ur2(D0, y, x))) }))))
rownames(bl) <- NULL
write.csv(bl, "reanalysis/out/09_diet_block_r2.csv", row.names = FALSE)
print(bl, digits = 3)
saveRDS(list(FG = FG, FGz = FGz, DI = DI, Lp = Lp, lag = lag, fg = fg, bl = bl, cc = cc, codings = codings), "reanalysis/out/09_diet.rds")

## 5. paper tables: Table 3 (diet codings, unique R2 in % with permutation null) and Table S9 (food groups / indices, model C)
t5 <- with(bl, data.frame(outcome, coding, df, unique_R2_pct = round(100 * r2_unique, 2), boot95 = sprintf("%.2f-%.2f", 100 * lo, 100 * hi),
                          null_mean_pct = round(100 * null_mean, 2), excess_pct = round(100 * (r2_unique - null_mean), 2), p_perm = p_perm))
write.csv(t5, "paper-v8/tables/Table3_diet_codings_R2.csv", row.names = FALSE)
s9 <- transform(fg, est = round(est, 3), lo = round(lo, 3), hi = round(hi, 3), p = signif(p, 3), q = signif(q, 3))
write.csv(merge(s9, data.frame(exposure = rownames(Lp), prudent_loading = round(Lp[, 1], 2), western_loading = round(Lp[, 2], 2)), all.x = TRUE),
          "paper-v8/tables/TableS9_food_groups_G1-G3.csv", row.names = FALSE)
