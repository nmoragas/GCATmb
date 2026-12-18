# Phase K: contemporaneous diet from the stool questionnaire (last-week frequencies of 29 items, converted to servings/day by REDCap;
# export 2026-12-10). The FFQ (09_diet.R) is habitual diet ~5 y before the stool; these items describe the week before sampling.
# Scores: MEDAS (PREDIMED as computed in REDCap), plant-based diet indices PDI/hPDI/uPDI (Satija 2016, adapted to the items available),
# ultra-processed proxy, fermented foods, fibre-rich plant foods. Associations with G1-G3 and H in model C; unique R2 vs FFQ codings.
suppressMessages({library(sandwich); library(lmtest)})
source("reanalysis/00_covars.R")
d <- readRDS("reanalysis/out/01_dat.rds"); ax <- readRDS("reanalysis/out/02d_axes.rds"); di <- readRDS("reanalysis/out/09_diet.rds"); cv <- mkcov(d)
I <- d[, grep("^sq_", names(d))]; I <- I[, !names(I) %in% c("sq_predimed", "sq_diet_ok", "sq_alcoholic_drinks")]   # alcohol is a model covariate
I[!d$sq_diet_ok, ] <- NA
cat("stool-questionnaire diet usable:", sum(complete.cases(I)), "of", nrow(d), "\n")

## 1. food groups (servings/day)
G <- with(I, data.frame(
  whole_grains = sq_whole_grains_breakfast + sq_oatmeal + sq_wholemeal_bread + sq_wholegrain_cereals,
  fruit = sq_fruit, vegetables = sq_vegetables, nuts_seeds = sq_nuts + sq_flax_seeds, legumes_soy = sq_beans_or_lentils + sq_tofu + sq_soybeans,
  olive_oil = sq_olive_oil_used, plant_milk = sq_soy_milk + sq_almond_milk,
  refined_cereals = sq_refined_cereals, potatoes = sq_potatoes, sugary_drinks = sq_sugary_drinks, sweets = sq_sweets_desserts,
  dairy = sq_milk + sq_cheese + sq_yoghurt, eggs = sq_eggs, fish = sq_fish, meat = sq_red_meat + sq_white_meat, processed_meat = sq_processed_meat))
hp <- c("whole_grains", "fruit", "vegetables", "nuts_seeds", "legumes_soy", "olive_oil", "plant_milk")
lp <- c("refined_cereals", "potatoes", "sugary_drinks", "sweets")
an <- c("dairy", "eggs", "fish", "meat", "processed_meat")
# quintile-type score 1-5 from ranks (frequency categories are coarse, so ties share the average rank)
q5 <- function(x) { r <- rank(x, na.last = "keep", ties.method = "average"); ceiling(5 * r / sum(!is.na(x))) }
P <- sapply(G, q5); R <- 6 - P
pdi  <- rowSums(P[, hp]) + rowSums(P[, lp]) + rowSums(R[, an])
hpdi <- rowSums(P[, hp]) + rowSums(R[, lp]) + rowSums(R[, an])
updi <- rowSums(R[, hp]) + rowSums(P[, lp]) + rowSums(R[, an])
z <- function(x) as.numeric(scale(x))
lz <- function(x) as.numeric(scale(log1p(x)))
SQ <- data.frame(medas_sq = z(ifelse(d$sq_diet_ok, d$sq_predimed, NA)), pdi = z(pdi), hpdi = z(hpdi), updi = z(updi),
  upf = with(I, lz(sq_processed_meat + sq_sweets_desserts + sq_sugary_drinks + sq_light_diet_drinks)),
  fermented = with(I, lz(sq_yoghurt + sq_cheese + sq_fermented_foods + sq_soybeans)),
  fibre_plant = with(G, lz(whole_grains + fruit + vegetables + nuts_seeds + legumes_soy)),
  tot_serv_sq = lz(rowSums(I)))
cat("correlations, stool-q scores vs earlier codings:\n")
print(round(cor(cbind(SQ, diet_old = cv$diet, medas_ffq = di$DI$medas, amed_ffq = di$DI$amed, prudent = di$DI$prudent, western = di$DI$western), use = "pairwise")[1:8, ], 2))

## 2. associations, model C (+ total servings for the servings-based scores); HC3; BH over scores x outcomes
S <- ax$S; Y <- data.frame(S, H = (S[, "G1"] - S[, "G3"]) / sqrt(2)); Y$H <- Y$H / sd(Y$H)
base <- c("log_raw", "dna_log", "age10", "sex", "educ", "bmi_cat", "smoking", "alcohol", "pa_mets", "digestive", "hypertension", "diabetes", "hyperchol",
          "cvd", "cancer", "autoimm", "respir", "abx", "ppi", "laxative", "probiotic", "bristol", "fit")
Iz <- as.data.frame(sapply(I, lz)); names(Iz) <- sub("^sq_", "item_", names(Iz))
dd <- cbind(Y, cv[, setdiff(base, "log_raw")], log_raw = d$log_raw, SQ, Iz, diet_old = cv$diet, medas_ffq = di$DI$medas, amed_ffq = di$DI$amed,
            prudent = di$DI$prudent, western = di$DI$western, tot_serv = di$DI$tot_serv)
cc <- complete.cases(dd[, c(base, names(SQ), names(Iz))]); D0 <- dd[cc, ]; cat("complete cases (stool-q diet, model C):", nrow(D0), "\n")
hc <- function(m, term) { ct <- coeftest(m, vcov = vcovHC(m, "HC3")); ci <- coefci(m, vcov. = vcovHC(m, "HC3"))
  c(est = ct[term, 1], lo = ci[term, 1], hi = ci[term, 2], p = ct[term, 4]) }
ex <- c(setdiff(names(SQ), "tot_serv_sq"), names(Iz))
as <- do.call(rbind, lapply(names(Y), function(y) do.call(rbind, lapply(ex, function(x) {
  adj <- if (x %in% c("medas_sq", "pdi", "hpdi", "updi")) base else c(base, "tot_serv_sq")
  data.frame(outcome = y, exposure = x, n = nrow(D0), as.list(hc(lm(reformulate(c(adj, x), y), data = D0), x))) }))))
as$q <- ave(as$p, grepl("^item_", as$exposure), FUN = function(p) p.adjust(p, "BH"))   # scores and items corrected separately
write.csv(as, "reanalysis/out/09b_stool_diet_assoc.csv", row.names = FALSE)
cat("scores:\n"); print(as[!grepl("^item_", as$exposure), ], digits = 2, row.names = FALSE)
cat("items with q<0.05:\n"); print(as[grepl("^item_", as$exposure) & as$q < 0.05, ], digits = 2, row.names = FALSE)

## 3. diet-block unique R2: stool-q codings vs earlier codings, same sample (FFQ-complete subset), permutation null
cc2 <- cc & complete.cases(dd[, c("diet_old", "medas_ffq", "amed_ffq", "prudent", "western", "tot_serv")]); D2 <- dd[cc2, ]
cat("common sample (stool-q + FFQ):", nrow(D2), "\n")
codings <- list(old_score = "diet_old", medas_ffq = "medas_ffq", amed_ffq = "amed_ffq", patterns_ffq = c("prudent", "western", "tot_serv"),
                medas_sq = "medas_sq", pdi_sq = c("hpdi", "updi"), upf_ferm_fibre_sq = c("upf", "fermented", "fibre_plant", "tot_serv_sq"),
                all_sq_scores = c("medas_sq", "hpdi", "updi", "upf", "fermented", "fibre_plant", "tot_serv_sq"),
                ffq_patterns_plus_sq = c("prudent", "western", "tot_serv", "medas_sq", "hpdi", "updi", "upf", "fermented", "fibre_plant", "tot_serv_sq"))
ur2 <- function(dat, y, x) summary(lm(reformulate(c(base, x), y), data = dat))$r.squared - summary(lm(reformulate(base, y), data = dat))$r.squared
set.seed(31)
bl <- do.call(rbind, lapply(names(Y), function(y) do.call(rbind, lapply(names(codings), function(k) { x <- codings[[k]]
  b <- replicate(200, ur2(D2[sample(nrow(D2), replace = TRUE), ], y, x))
  nul <- replicate(200, { Dp <- D2; Dp[, x] <- Dp[sample(nrow(Dp)), x]; ur2(Dp, y, x) })
  data.frame(outcome = y, coding = k, df = length(x), r2_unique = ur2(D2, y, x), lo = quantile(b, .025), hi = quantile(b, .975),
             null_mean = mean(nul), p_perm = mean(nul >= ur2(D2, y, x))) }))))
rownames(bl) <- NULL
write.csv(bl, "reanalysis/out/09b_stool_diet_block_r2.csv", row.names = FALSE)
print(bl, digits = 3)
saveRDS(list(G = G, SQ = SQ, as = as, bl = bl, cc = cc, cc2 = cc2), "reanalysis/out/09b_diet_stool.rds")

## 4. paper tables S16 (scores and items, model C) and S17 (unique R2 by coding, common sample)
s16 <- transform(as, est = round(est, 3), lo = round(lo, 3), hi = round(hi, 3), p = signif(p, 3), q = signif(q, 3))
write.csv(s16, "paper-v8/tables/TableS16_stool_diet_G1-G3_H.csv", row.names = FALSE)
s17 <- with(bl, data.frame(outcome, coding, df, unique_R2_pct = round(100 * r2_unique, 2), boot95 = sprintf("%.2f-%.2f", 100 * lo, 100 * hi),
                           null_mean_pct = round(100 * null_mean, 2), excess_pct = round(100 * (r2_unique - null_mean), 2), p_perm = p_perm))
write.csv(s17, "paper-v8/tables/TableS17_stool_diet_codings_R2.csv", row.names = FALSE)
