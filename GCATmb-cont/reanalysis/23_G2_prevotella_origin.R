# G2 beyond "Prevotella": (1) which Prevotella species carriers have, (2) whether origin, urbanisation, early life, socioeconomic
# position and household/pets explain G2, Prevotella carriage or the dominant Prevotella species. Rationale: host lifestyle explains
# little of G2 (6%), so acquisition-related factors (where one grew up, family origin, household transmission) are the next candidates.
# Exposures from the GCAT baseline questionnaire, the follow-up family-birthplace file and the REDCap sampling questionnaire;
# municipal population from IDESCAT (public, reanalysis/out/23_municipalities_catalonia.csv).
# Model A: age, sex, raw depth, DNA yield. Model B: + the known G2 factors (education, BMI, alcohol, PPI), to see what is independent.
suppressMessages({library(data.table); library(ggplot2); library(patchwork); library(nnet)})
source("reanalysis/00_covars.R")
core <- readRDS("audit/out/02_core.rds"); d <- readRDS("reanalysis/out/01_dat.rds"); ax <- readRDS("reanalysis/out/02d_axes.rds"); cv <- mkcov(d)
od <- "paper-v8/figures/explore"; E <- "epi/GCAT_EpiMb_Freeze_2025"
th <- theme_minimal(base_size = 10) + theme(panel.grid.minor = element_blank(), plot.title = element_text(face = "bold", size = 10), text = element_text(colour = "#191919"))
G2 <- as.numeric(scale(ax$S[, "G2"]))

## 1 Prevotella species ------------------------------------------------------------------------------------------------------
gmap <- read.csv("reanalysis/out/00_genus_map.csv"); rel <- core$otu / rowSums(core$otu)
sp <- colnames(rel)[gmap$Genus[match(colnames(rel), gmap$species)] == "Prevotella"]
P <- rel[, sp]; tot <- rowSums(P); car <- tot > .01
top <- names(sort(colMeans(P[car, ]), decreasing = TRUE))[1:3]
dom <- sp[apply(P, 1, which.max)]
type <- factor(ifelse(!car, "non-carrier", ifelse(dom %in% top, sub("Prevotella_", "P. ", dom), "other species")),
               levels = c("non-carrier", sub("Prevotella_", "P. ", top), "other species"))
cat("carriers:", sum(car), " dominant type:\n"); print(table(type))
cat("G2 mean by type:\n"); print(round(tapply(G2, type, mean), 2))
cat("Prevotella % (median) by type:\n"); print(round(100 * tapply(tot, type, median), 1))
cat("R2 of G2: log Prevotella", round(summary(lm(G2 ~ log10(tot + 1e-5)))$r.squared, 3), " + type", round(summary(lm(G2 ~ log10(tot + 1e-5) + type))$r.squared, 3), "\n")
# do the top species co-occur or exclude each other among carriers? (log OR of >0.1% presence)
pr <- P[car, top] > 1e-3; cat("co-presence among carriers (log OR):\n")
for (i in 1:2) for (j in (i + 1):3) cat(" ", top[i], "-", top[j], round(log(fisher.test(table(pr[, i], pr[, j]))$estimate), 2), "\n")

## 2 exposures ------------------------------------------------------------------------------------------------------------------
q <- fread(file.path(E, "baseline/MIC_questionari_nivell1.csv"), na.strings = c("NULL", "NA", ""),
           select = c("id", "COUNTRY_BIRTH", "REGION_BIRTH", "CM_NACIMIENTO", "CM_RESIDENCIA", "ESTADO_ TIPO_PARTO", "ESTADO_PESO_NACIMIENTO",
                      "FAMILIA_HERMANOS", "clase_social", "INGRESOS"))
q[, (names(q)) := lapply(.SD, as.character)]
q <- q[match(d$mic, id)]
fam <- fread(file.path(E, "followup/MIC_fu_nacimiento_nivell1.csv"), na.strings = c("NULL", "NA", ""))[FAMILIAR %in% c("MADRE", "PADRE")]
fam[, where := ifelse(!is.na(PAIS_NACIMIENTO) & PAIS_NACIMIENTO != "ESPANA", "abroad", ifelse(COMUNIDAD == "CATALUNYA", "cat", ifelse(is.na(COMUNIDAD), NA, "spain")))]
par <- dcast(fam, id ~ FAMILIAR, value.var = "where")[match(d$mic, id)]
mun <- fread("reanalysis/out/23_municipalities_catalonia.csv", colClasses = list(character = "code"))
born <- with(q, ifelse(!is.na(COUNTRY_BIRTH) & COUNTRY_BIRTH != "ESPANA", "abroad", ifelse(REGION_BIRTH == "CATALUNYA", "Catalonia", ifelse(is.na(REGION_BIRTH), NA, "rest of Spain"))))
npar_cat <- (par$MADRE == "cat") + (par$PADRE == "cat")
# origin = participant's birthplace, split for the Catalonia-born by parents' birthplace (the 1950s-70s internal migration)
origin <- ifelse(born == "Catalonia", ifelse(npar_cat == 2, "Catalonia, both parents Catalan", ifelse(par$MADRE == "abroad" | par$PADRE == "abroad", NA,
                 ifelse(npar_cat == 1, "Catalonia, one parent from rest of Spain", "Catalonia, both parents from rest of Spain"))), ifelse(born == "rest of Spain", "born in rest of Spain", born))
popc <- function(code) { p <- mun$population[match(code, mun$code)]; cut(p, c(0, 1e4, 5e4, 1.5e6, Inf), labels = c("<10k", "10-50k", "50k-1.5M", "Barcelona city"), right = FALSE) }
num0 <- function(x) { v <- suppressWarnings(as.numeric(x)); v[v == 0] <- NA; v }
rc <- read.csv("redcap/GCATMbEnquesta_DATA_LABELS_2026-12-10_1615.csv", sep = ";", check.names = FALSE, fileEncoding = "UTF-8-BOM")
names(rc) <- make.unique(names(rc)); rc <- rc[match(as.numeric(d$id_icobiobanc), as.numeric(rc[["ID Icobiobanc:"]])), ]
rcol <- function(pat) rc[[grep(pat, names(rc), fixed = TRUE)[1]]]
yes <- function(x) ifelse(is.na(x) | x == "" | grepl("No lo se", x), NA, as.integer(grepl("^Si", x)))
sib <- suppressWarnings(as.numeric(q$FAMILIA_HERMANOS))
X <- data.frame(
  origin = factor(origin, c("Catalonia, both parents Catalan", "Catalonia, one parent from rest of Spain", "Catalonia, both parents from rest of Spain", "born in rest of Spain", "abroad")),
  residence_size = popc(q$CM_RESIDENCIA),
  birthplace_size = popc(ifelse(born == "Catalonia", q$CM_NACIMIENTO, NA)),
  caesarean = ifelse(q$`ESTADO_ TIPO_PARTO` %in% c("1", "2"), as.integer(q$`ESTADO_ TIPO_PARTO` == "2"), NA),
  birth_weight = factor(c("<2.5 kg", "2.5-4 kg", "2.5-4 kg", "2.5-4 kg", ">=4 kg")[num0(q$ESTADO_PESO_NACIMIENTO)], c("2.5-4 kg", "<2.5 kg", ">=4 kg")),
  siblings = factor(ifelse(sib >= 3, "3+", as.character(sib)), c("0", "1", "2", "3+")),
  social_class = num0(q$clase_social),   # 1 high ... 7 low
  income = num0(q$INGRESOS),             # 1 <18k ... 5 >100k EUR
  household_n = suppressWarnings(as.numeric(rcol("¿Cuántas personas en total conviven"))),
  years_residence = log1p(suppressWarnings(as.numeric(rcol("¿Cuántos años hace que vive en la misma residencia?")))),
  dog = yes(rcol("algún perro")), cat = yes(rcol("algún gato")))
cat("\nexposure distributions (n):\n"); for (v in names(X)) if (is.factor(X[[v]])) { cat(v, ": "); print(table(X[[v]], useNA = "ifany")) }
cat("residence municipalities without population match:", sum(!is.na(q$CM_RESIDENCIA) & is.na(X$residence_size)), "\n")

## 3 models ---------------------------------------------------------------------------------------------------------------------
B <- data.frame(G2, car = as.integer(car), lp = log10(tot + 1e-5), age10 = cv$age10, sex = cv$sex, log_raw = d$log_raw, dna_log = cv$dna_log,
                educ = cv$educ, bmi_cat = cv$bmi_cat, alcohol = cv$alcohol, ppi = cv$ppi, X)
adjA <- "age10 + sex + log_raw + dna_log"; adjB <- paste(adjA, "+ educ + bmi_cat + alcohol + ppi")
fit1 <- function(v, out, adj) {
  dd <- B[complete.cases(B[, c(out, v, all.vars(as.formula(paste("~", adj))))]), ]
  fam <- if (out == "car") binomial() else gaussian()
  m1 <- glm(as.formula(paste(out, "~", adj, "+", v)), fam, dd); m0 <- update(m1, paste(". ~ . -", v))
  co <- summary(m1)$coefficients; k <- grep(paste0("^", v), rownames(co))
  data.table(var = v, level = sub(paste0("^", v), "", rownames(co)[k]), outcome = out, n = nrow(dd), est = co[k, 1], se = co[k, 2],
             p_term = { a <- anova(m0, m1, test = if (out == "car") "LRT" else "F"); a[2, ncol(a)] })   # last column = p (Pr(>Chi) or Pr(>F))
}
res <- rbindlist(lapply(c("A", "B"), function(mm) {
  r <- rbindlist(lapply(names(X), function(v) rbindlist(lapply(c("G2", "car"), function(o) fit1(v, o, get(paste0("adj", mm)))))))
  r[, model := mm]
}))
res[, level := ifelse(level == "", "per unit", level)]
qq <- unique(res[, .(var, outcome, model, p_term)])[, q_term := p.adjust(p_term, "BH"), by = .(outcome, model)]
res <- merge(res, qq, by = c("var", "outcome", "model", "p_term"))
cat("\nper-exposure tests (term p, BH q within outcome x model):\n"); print(qq[order(model, outcome, p_term)][, .(model, outcome, var, p = signif(p_term, 2), q = signif(q_term, 2))])

# dominant species among carriers vs exposures: multinomial, likelihood ratio vs age/sex only
mt <- rbindlist(lapply(names(X), function(v) {
  dd <- data.frame(type, B)[car & complete.cases(B[, c(v, "age10", "sex")]), ]; dd$type <- droplevels(dd$type)
  m1 <- multinom(as.formula(paste("type ~ age10 + sex +", v)), dd, trace = FALSE); m0 <- multinom(type ~ age10 + sex, dd, trace = FALSE)
  data.table(var = v, n = nrow(dd), p = pchisq(2 * as.numeric(logLik(m1) - logLik(m0)), m1$edf - m0$edf, lower.tail = FALSE))
}))[, q := p.adjust(p, "BH")]
cat("\ndominant Prevotella species vs exposures (carriers):\n"); print(mt[order(p)])
# the known host factors too, for comparison
mh <- rbindlist(lapply(c("educ", "bmi_cat", "alcohol", "ppi"), function(v) {
  dd <- data.frame(type, B)[car & complete.cases(B[, c(v, "age10", "sex")]), ]; dd$type <- droplevels(dd$type)
  m1 <- multinom(as.formula(paste("type ~ age10 + sex +", v)), dd, trace = FALSE); m0 <- multinom(type ~ age10 + sex, dd, trace = FALSE)
  data.table(var = v, p = pchisq(2 * as.numeric(logLik(m1) - logLik(m0)), m1$edf - m0$edf, lower.tail = FALSE))
})); print(mh)

# joint: how much G2 variance do origin + urbanisation + household/pets add to the host model B?
vj <- c("origin", "residence_size", "dog", "cat", "household_n", "siblings")
dd <- B[complete.cases(B[, c("G2", vj, all.vars(as.formula(paste("~", adjB))))]), ]
mB <- lm(as.formula(paste("G2 ~", adjB)), dd); mJ <- update(mB, paste(". ~ . +", paste(vj, collapse = " + ")))
cat("\nG2 R2: model B", round(summary(mB)$r.squared, 3), " + origin/urbanisation/household", round(summary(mJ)$r.squared, 3), " n", nrow(dd), " F-test p", signif(anova(mB, mJ)[2, 6], 2), "\n")
print(round(summary(mJ)$coefficients[grep(paste(vj, collapse = "|"), rownames(summary(mJ)$coefficients)), ], 3))

## 4 figure -------------------------------------------------------------------------------------------------------------------
pal <- c("non-carrier" = "#bdbdbd", setNames(c("#3b6fd1", "#2e9e6a", "#e6a23c"), sub("Prevotella_", "P. ", top)), "other species" = "#c2477d")
sk <- c(top, names(sort(colMeans(P[car, ]), decreasing = TRUE))[4:8])
cm <- data.table(i = which(car), type = type[car], tot = tot[car])[order(type, -tot)][, x := .I]
st <- rbindlist(lapply(c(sk, "other"), function(s) cm[, .(x, species = s, v = if (s == "other") 100 * (tot - rowSums(P[i, sk, drop = FALSE])) else 100 * P[i, s])]))
st[, species := factor(sub("Prevotella_", "P. ", species), sub("Prevotella_", "P. ", c(sk, "other")))]
spal <- setNames(c("#3b6fd1", "#2e9e6a", "#e6a23c", "#7a5bc7", "#c2477d", "#57a7b3", "#a6761d", "#8c8c8c", "#d9d9d9"), levels(st$species))
pA <- ggplot(st, aes(x, v, fill = species)) + geom_col(width = 1) + scale_fill_manual(values = spal, name = NULL) +
  geom_vline(xintercept = cm[, max(x), by = type]$V1[-4] + .5, linewidth = .3) +
  annotate("text", x = cm[, mean(x), by = type]$V1, y = 60, label = cm[, .N, by = type][, paste0(type, "\n(n = ", N, ")")], size = 2.8) +
  labs(title = sprintf("A  Prevotella species in the %d carriers (>1%% Prevotella), grouped by dominant species", sum(car)), x = "carriers", y = "% of reads") +
  th + theme(axis.text.x = element_blank(), legend.position = "bottom", panel.grid.major.x = element_blank()) + guides(fill = guide_legend(nrow = 2))
pB <- ggplot(data.frame(type, G2), aes(type, G2, fill = type)) + geom_hline(yintercept = 0, colour = "#8a8a8a") + geom_boxplot(outlier.size = .4, width = .6) +
  scale_fill_manual(values = pal, guide = "none") + labs(title = "B  G2 by Prevotella state", x = NULL, y = "G2 (SD)") + th + theme(axis.text.x = element_text(angle = 25, hjust = 1))
fp <- res[model %in% c("A", "B")][, `:=`(lo = est - 1.96 * se, hi = est + 1.96 * se)]
fp[, lab := paste0(var, ": ", level)]; fp[, lab := factor(lab, rev(unique(lab)))]
fp[, outcome := factor(ifelse(outcome == "G2", "G2 (SD)", "Prevotella carriage (log OR)"), c("G2 (SD)", "Prevotella carriage (log OR)"))]
pC <- ggplot(fp, aes(est, lab, colour = model)) + geom_vline(xintercept = 0, colour = "#8a8a8a") +
  geom_pointrange(aes(xmin = lo, xmax = hi), position = position_dodge(.6), size = .2) + facet_wrap(~ outcome, scales = "free_x") +
  scale_colour_manual(values = c(A = "#1757ac", B = "#c42a2b"), labels = c(A = "age, sex", B = "+ education, BMI, alcohol, PPI"), name = NULL) +
  labs(title = "C  Origin, urbanisation, early life, socioeconomic position and household vs G2 and Prevotella carriage", x = NULL, y = NULL) + th + theme(legend.position = "bottom")
# pets shift which Prevotella dominates rather than carriage itself: share of each state by cat / dog ownership
pt <- rbindlist(lapply(c("cat", "dog"), function(v) data.table(pet = v, own = ifelse(X[[v]] == 1, "yes", "no"), type)[!is.na(own)]))
pt <- pt[, .N, by = .(pet, own, type)][, pct := 100 * N / sum(N), by = .(pet, own)]
pD <- ggplot(pt, aes(own, pct, fill = type)) + geom_col(width = .7) + facet_wrap(~ pet, labeller = as_labeller(c(cat = "cat at home", dog = "dog at home"))) +
  geom_text(aes(label = ifelse(pct >= 5, sprintf("%.0f", pct), "")), position = position_stack(vjust = .5), size = 2.6) +
  scale_fill_manual(values = pal, name = NULL) + labs(title = "D  Prevotella state by pet ownership (%)", x = NULL, y = "% of participants") + th
ggsave(file.path(od, "V14_G2_prevotella_origin.png"), pA / (pB | pD) / pC + plot_layout(heights = c(1.1, .9, 2.2)), width = 13, height = 17, dpi = 200, bg = "white")
fwrite(res, "reanalysis/out/23_G2_origin_assoc.csv"); fwrite(mt, "reanalysis/out/23_prevotella_type_assoc.csv")
