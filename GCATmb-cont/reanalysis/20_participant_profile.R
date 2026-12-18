# Participant profile: one participant positioned against the cohort (gradient clouds, distributions of microbiome, function and
# lifestyle measures, genus composition, marker-gene percentiles) as a self-contained HTML file.
# Usage: Rscript reanalysis/20_participant_profile.R MIC_01078
# Output: participants/<MIC>_profile.html (gitignored: individual health data must not leave the project).
# Optional free-text interpretation: participants/notes/<MIC>.md (paragraphs separated by blank lines; **bold** allowed).
suppressMessages({library(data.table); library(ggplot2); library(patchwork); library(base64enc)})
source("reanalysis/00_covars.R")
mic <- commandArgs(TRUE)[1]; if (is.na(mic)) mic <- "MIC_01078"
od <- "participants"; dir.create(file.path(od, "fig"), recursive = TRUE, showWarnings = FALSE)
core <- readRDS("audit/out/02_core.rds"); d <- readRDS("reanalysis/out/01_dat.rds"); ax <- readRDS("reanalysis/out/02d_axes.rds")
h <- readRDS("reanalysis/out/03_history.rds"); di <- readRDS("reanalysis/out/09_diet.rds"); fa <- readRDS("reanalysis/out/14_functional_axes.rds")
sq <- readRDS("reanalysis/out/09b_diet_stool.rds"); c170 <- readRDS("reanalysis/out/19_cag170.rds"); gmap <- read.csv("reanalysis/out/00_genus_map.csv")
i <- which(d$mic == mic); if (length(i) != 1) stop("participant not found: ", mic)
cv <- mkcov(d); S <- ax$S; n <- nrow(S); H <- (S[, "G1"] - S[, "G3"]) / sqrt(2); H <- H / sd(H)
# mid-rank percentile: ties (e.g. many zero FIT values, Bristol types) take the middle of their tied block
pc <- function(x) { if (is.na(x[i])) return(NA_real_); y <- x[!is.na(x)]; round(100 * (mean(y < x[i]) + mean(y == x[i]) / 2)) }
ACC <- "#c42a2b"; GREY <- "#bdbdbd"
th <- theme_minimal(base_size = 10) + theme(panel.grid.minor = element_blank(), plot.title = element_text(face = "bold", size = 10),
        panel.grid.major = element_line(colour = "#e6e6e6", linewidth = .3), text = element_text(colour = "#191919"), legend.position = "bottom")
save_png <- function(p, f, w, h) { ggsave(file.path(od, "fig", f), p, width = w, height = h, dpi = 150, bg = "white"); file.path(od, "fig", f) }

## data blocks
rel <- core$otu / rowSums(core$otu); gm <- gmap[match(colnames(rel), gmap$species), ]
Gr <- t(rowsum(t(rel), gm$Genus)); Fr <- t(rowsum(t(rel), gm$Family))
ko <- fread(".tmp/re/ko_unstrat.tsv", sep = "\t", header = TRUE, check.names = FALSE); setnames(ko, 1, "id")
setnames(ko, 2:ncol(ko), sub("[BC]$", "", sub("_.*", "", colnames(ko)[-1]))); KM <- as.matrix(ko[, rownames(core$clr), with = FALSE]); rownames(KM) <- ko$id
mk <- rbind(read.csv("reanalysis/out/13_function_markers.csv"), read.csv("reanalysis/out/13_fermentation_gas.csv"))
mk_all <- mk[mk$gradient == "H", ]; mk_all <- mk_all[!duplicated(mk_all$kos) & !duplicated(mk_all$fun), ]
rare <- mk_all[mk_all$prev < .02, ]   # <2% carriers: percentiles are meaningless, report carriage instead
rare_carr <- rare$fun[sapply(strsplit(rare$kos, " "), function(k) sum(KM[intersect(k, rownames(KM)), i]) > 0)]
mk <- mk_all[mk_all$prev >= .02, ]
MKv <- sapply(seq_len(nrow(mk)), function(j) colSums(KM[intersect(strsplit(mk$kos[j], " ")[[1]], rownames(KM)), , drop = FALSE])); colnames(MKv) <- mk$fun
lra <- function(v) log10(v + 1e-6)

## 1. position in the gradient clouds (G1 x G3 with the H diagonal; G1 x G2); points coloured by H
cl <- data.frame(S, H)
cloud <- function(a, b, ttl) {
  p <- ggplot(cl, aes(.data[[a]], .data[[b]])) + geom_point(aes(colour = H), size = .6, alpha = .55) +
    scale_colour_gradientn(colours = c("#1757ac", "#6aabf1", "#e9e9e9", "#f08a8b", "#c42a2b"), limits = c(-3, 3), oob = scales::squish, name = "H (SD)") +
    geom_point(data = cl[i, ], shape = 21, size = 5, fill = "#ffd400", colour = "#191919", stroke = 1.1) +
    annotate("label", x = cl[i, a], y = cl[i, b], label = mic, vjust = -1, size = 3, label.size = .2) + coord_equal() + labs(title = ttl) + th
  if (a == "G1" && b == "G3") p <- p + geom_abline(slope = -1, intercept = 0, linetype = 2, colour = "#555555") +
    annotate("text", x = 2.6, y = -2.9, label = "H +", size = 3.2, colour = "#555555") + annotate("text", x = -2.6, y = 2.9, label = "H −", size = 3.2, colour = "#555555")
  p }
f1 <- save_png(cloud("G1", "G3", "A  G1 (slow transit, Oscillospirales) × G3 (Bacteroides dominance)\n     dashed line = H axis") |
               cloud("G1", "G2", "B  G1 × G2 (Prevotella)\n ") + plot_layout(guides = "collect") & theme(legend.position = "bottom"), "f1_clouds.png", 12, 6.2)

## 2. distributions with the participant marked (percentile in the strip)
dens <- function(L, ttl, ncol = 4) {
  dd <- do.call(rbind, lapply(names(L), function(k) data.frame(var = k, x = L[[k]])))
  mk_ <- do.call(rbind, lapply(names(L), function(k) data.frame(var = k, x = L[[k]][i], pct = pc(L[[k]]))))
  lab <- setNames(sprintf("%s\n(%s: %s; pctile %s)", mk_$var, mic, signif(mk_$x, 3), mk_$pct), mk_$var)
  dd$var <- factor(dd$var, levels = names(L), labels = lab[names(L)]); mk_$var <- factor(mk_$var, levels = names(L), labels = lab[names(L)])
  ggplot(dd[is.finite(dd$x), ], aes(x)) + geom_density(fill = "#e9f3fc", colour = "#1757ac", linewidth = .4) +
    geom_vline(data = mk_[is.finite(mk_$x), ], aes(xintercept = x), colour = ACC, linewidth = .9) +
    facet_wrap(~ var, scales = "free", ncol = ncol) + labs(title = ttl, x = NULL, y = NULL) + th + theme(axis.text.y = element_blank(), strip.text = element_text(size = 8))
}
micro <- list(`H score` = H, `G1 transit` = S[, "G1"], `G2 Prevotella` = S[, "G2"], `G3 Bacteroides dominance` = S[, "G3"],
  `Richness (species)` = ax$mk$richness, `Shannon diversity` = ax$mk$shannon, `Dysbiosis (BC to healthy ref.)` = c170$dys,
  `FA1 saccharolytic` = fa$FA[, "FA1"], `FA2 facultative mixed-acid` = fa$FA[, "FA2"], `FA3 gas sinks` = fa$FA[, "FA3"])
f2 <- save_png(dens(micro, "C  Microbiome summary measures: cohort distribution (blue) and participant (red line)"), "f2_microbiome_dist.png", 12, 7.2)

# genera: participant's top genera and classic health/disturbance genera, log10 relative abundance
key <- c("Bacteroides", "Phocaeicola", "Prevotella", "Faecalibacterium", "Roseburia", "Bifidobacterium", "Akkermansia", "Methanobrevibacter",
         "CAG-170", "Escherichia", "Enterocloster", "Streptococcus")
topg <- names(sort(Gr[i, ], decreasing = TRUE))[1:8]
gl <- unique(c(topg, key)); G_L <- setNames(lapply(gl, function(k) lra(Gr[, k])), gl)
f3 <- save_png(dens(G_L, "D  Genera (log10 relative abundance): the participant's 8 most abundant, then reference genera", ncol = 5), "f3_genera_dist.png", 14, 10)

## 3. composition: participant vs cohort mean vs mean of its H quintile
hq <- cut(H, quantile(H, 0:5 / 5), include.lowest = TRUE, labels = paste0("H Q", 1:5)); topc <- unique(c(topg, names(sort(colMeans(Gr), decreasing = TRUE))[1:8]))
pal <- c("#1757ac", "#257de0", "#84b9f3", "#6a4ce2", "#ee7fac", "#f2a600", "#f47230", "#00b894", "#008a17", "#ec4647", "#8f8f8f", "#4b2a8c", "#6b4000", "#a8d5ba", "#5c5c5c", "#ffd400")
comp <- rbind(data.frame(who = mic, genus = topc, ab = Gr[i, topc]),
              data.frame(who = "Cohort mean", genus = topc, ab = colMeans(Gr[, topc])),
              do.call(rbind, lapply(levels(hq), function(q) data.frame(who = paste("Mean", q), genus = topc, ab = colMeans(Gr[hq == q, topc])))))
comp <- rbind(comp, aggregate(ab ~ who, comp, function(v) 1 - sum(v)) |> transform(genus = "Other"))
comp$who <- factor(comp$who, levels = c(mic, "Cohort mean", paste("Mean", levels(hq)))); comp$genus <- factor(comp$genus, levels = c("Other", rev(topc)))
f4 <- save_png(ggplot(comp, aes(who, 100 * ab, fill = genus)) + geom_col(width = .7, colour = "white", linewidth = .2) +
  scale_fill_manual(values = c(Other = "#e6e6e6", setNames(rep(pal, 2)[seq_along(topc)], topc)), breaks = c(topc, "Other"), name = NULL) +
  labs(title = sprintf("E  Genus composition: participant (H quintile %s) vs cohort and H-quintile means", as.integer(hq[i])), x = NULL, y = "relative abundance (%)") +
  th + theme(legend.position = "right", axis.text.x = element_text(angle = 20, hjust = 1)) + guides(fill = guide_legend(ncol = 1)), "f4_composition.png", 11, 6)

## 4. functions: percentile of each marker gene, with its association with H (cohort) as colour
mp <- data.frame(fun = mk$fun, category = mk$category, beta_H = mk$beta, pct = sapply(seq_len(ncol(MKv)), function(j) pc(MKv[, j])))
mp$detected <- ifelse(MKv[i, ] > 0, "detected", "not detected (percentile = middle of the zero group)")   # zero ties: mark them, the percentile alone misleads
mp$fun <- factor(mp$fun, levels = mp$fun[order(mp$pct)])
f5 <- save_png(ggplot(mp, aes(pct, fun)) + annotate("rect", xmin = 10, xmax = 90, ymin = -Inf, ymax = Inf, fill = "#f4f4f4") +
  geom_vline(xintercept = 50, colour = "#999999", linewidth = .3) + geom_segment(aes(x = 50, xend = pct, yend = fun), colour = GREY) +
  geom_point(aes(fill = beta_H, shape = detected), size = 3) + scale_shape_manual(values = c(21, 24), name = NULL) +
  scale_fill_gradientn(colours = c("#1757ac", "#6aabf1", "#e9e9e9", "#f08a8b", "#c42a2b"), limits = c(-.4, .4), oob = scales::squish, name = "cohort association\nwith H (SD per SD)") +
  scale_x_continuous(limits = c(0, 100), breaks = c(0, 10, 25, 50, 75, 90, 100)) +
  labs(title = "F  Marker genes: participant's percentile in the cohort (grey band = 10th–90th)", x = "percentile", y = NULL) + th +
  theme(legend.position = "right", axis.text.y = element_text(size = 7)), "f5_functions.png", 11, 9)

## 5. lifestyle and host: distributions, and diet vs H scatter
life <- list(Age = d$Age, BMI = cv$bmi, `Diet score (FFQ, baseline)` = cv$diet, `Prudent pattern (FFQ)` = di$DI$prudent, `Western pattern (FFQ)` = di$DI$western,
  `Physical activity, log(1 + METs/week)` = cv$pa_mets, `MEDAS, week before stool` = sq$SQ$medas_sq, `Fibre-rich plant foods, week before` = sq$SQ$fibre_plant,
  `Ultra-processed proxy, week before` = sq$SQ$upf, `Healthful plant index (hPDI)` = sq$SQ$hpdi, `Bristol stool type` = cv$bristol, `Faecal haemoglobin, log10(1 + ng/ml)` = log10(1 + d$fit_ngml))
f6 <- save_png(dens(life, "G  Lifestyle and host characteristics: cohort distribution (blue) and participant (red line)"), "f6_lifestyle_dist.png", 12, 8)
sc <- data.frame(diet = cv$diet, H, prudent = di$DI$prudent)
f7 <- save_png(ggplot(sc, aes(diet, H)) + geom_point(size = .6, alpha = .35, colour = "#8f8f8f") + geom_smooth(method = "lm", formula = y ~ x, colour = "#1757ac", fill = "#84b9f3") +
  geom_point(data = sc[i, ], shape = 21, size = 5, fill = "#ffd400", colour = "#191919", stroke = 1.1) +
  labs(title = "H  Diet score vs H score (cohort regression line)", x = "diet score (SD)", y = "H (SD)") + th, "f7_diet_vs_H.png", 6, 5)

## categorical lifestyle / health items (table)
yn <- function(x) ifelse(is.na(x), "missing", ifelse(x %in% c(1, TRUE), "yes", "no"))
prev <- function(x) sprintf("%.0f%%", 100 * mean(x %in% c(1, TRUE), na.rm = TRUE))
dx <- grep("_first$", names(h), value = TRUE); dx <- setdiff(dx, "ehr_first")
dxi <- dx[!is.na(unlist(h[i, dx])) & as.Date(unlist(h[i, dx]), origin = "1970-01-01") <= d$fecal_date[i]]
tab <- data.frame(item = c("Sex", "Education", "Smoking at sampling (baseline)", "Alcohol", "Antibiotics (3 months)", "PPI / acid suppressant", "Laxatives (last week)",
                           "Probiotics", "Self-reported digestive disease", "Hypertension", "Diabetes", "Hypercholesterolaemia", "Cardiovascular disease", "Cancer",
                           "Autoimmune disease", "Respiratory disease", "Faecal haemoglobin detectable (FIT)", "EHR diagnoses before stool", "Infection episode ≤1 y (EHR)", "Healthy reference group"),
  participant = c(as.character(cv$sex[i]), as.character(cv$educ[i]), sprintf("%s (%s)", cv$smoking[i], cv$smoking_bl[i]), as.character(cv$alcohol[i]), as.character(cv$abx[i]),
                  yn(cv$ppi[i]), yn(cv$laxative[i]), yn(cv$probiotic[i]), yn(cv$digestive[i]), yn(cv$hypertension[i]), yn(cv$diabetes[i]), yn(cv$hyperchol[i]), yn(cv$cvd[i]),
                  yn(cv$cancer[i]), yn(cv$autoimm[i]), yn(cv$respir[i]), yn(cv$fit[i]), if (length(dxi)) paste(sub("_first$", "", dxi), collapse = ", ") else "none",
                  yn(!is.na(h$inf_last_yrs[i]) & h$inf_last_yrs[i] <= 1), yn(c170$ref[i])),
  cohort = c(sprintf("%.0f%% male", 100 * mean(cv$sex == "Male")), sprintf("%.0f%% university", 100 * mean(cv$educ == "university", na.rm = TRUE)),
             sprintf("%.0f%% current", 100 * mean(cv$smoking == "current", na.rm = TRUE)), "", sprintf("%.0f%% any", 100 * mean(cv$abx != "none", na.rm = TRUE)),
             prev(cv$ppi), prev(cv$laxative), prev(cv$probiotic), prev(cv$digestive), prev(cv$hypertension), prev(cv$diabetes), prev(cv$hyperchol), prev(cv$cvd), prev(cv$cancer),
             prev(cv$autoimm), prev(cv$respir), prev(cv$fit), "", prev(!is.na(h$inf_last_yrs) & h$inf_last_yrs <= 1), prev(c170$ref)))

## automatic description: extremes (<=10th or >=90th percentile) by block
ext <- function(L) { p <- sapply(L, pc); p <- p[!is.na(p)]; hi <- p[p >= 90]; lo <- p[p <= 10]   # NA = participant value missing
  if (!length(hi) + length(lo)) return("none")
  paste(sprintf("%s (%s)", c(names(hi), names(lo)), c(sprintf("%dth ↑", hi), sprintf("%dth ↓", lo))), collapse = "; ") }
gpc <- sapply(colnames(Gr)[colMeans(Gr) >= .001], function(k) pc(Gr[, k]))
mkp <- setNames(mp$pct, as.character(mp$fun))
auto <- c(
  sprintf("<b>Position.</b> H = %.2f SD (percentile %d; H quintile %d). G1 %.2f (pct %d), G2 %.2f (pct %d), G3 %.2f (pct %d). Richness pct %d, Shannon pct %d; dysbiosis score pct %d.",
          H[i], pc(H), as.integer(hq[i]), S[i, 1], pc(S[, 1]), S[i, 2], pc(S[, 2]), S[i, 3], pc(S[, 3]), pc(ax$mk$richness), pc(ax$mk$shannon), pc(c170$dys)),
  sprintf("<b>Most abundant genera.</b> %s.", paste(sprintf("<i>%s</i> %.1f%% (pct %d)", topg[1:6], 100 * Gr[i, topg[1:6]], gpc[topg[1:6]]), collapse = ", ")),
  sprintf("<b>Genera ≥99th percentile</b> (mean ≥0.1%%): %s. <b>≤5th percentile:</b> %s.", paste0("<i>", names(gpc)[gpc >= 99], "</i>", collapse = ", "),
          paste0("<i>", names(sort(gpc[gpc <= 5])), "</i>", collapse = ", ")),
  sprintf("<b>Marker genes ≥90th percentile:</b> %s. <b>≤10th:</b> %s.", paste(names(sort(mkp[mkp >= 90], decreasing = TRUE)), collapse = "; "),
          paste(names(sort(mkp[mkp <= 10])), collapse = "; ")),
  sprintf("<b>Rare genes (&lt;2%% of participants) carried:</b> %s.", if (length(rare_carr)) paste(sprintf("%s (%.1f%% carriers)", rare_carr, 100 * rare$prev[match(rare_carr, rare$fun)]), collapse = "; ") else "none"),
  sprintf("<b>Lifestyle extremes:</b> %s.", ext(life)))
nf <- file.path(od, "notes", paste0(mic, ".md")); notes <- if (file.exists(nf)) readLines(nf, encoding = "UTF-8") else character()
md <- function(x) gsub("\\*\\*([^*]+)\\*\\*", "<b>\\1</b>", gsub("\\*([^*]+)\\*", "<i>\\1</i>", x))
notes_html <- if (length(notes)) paste0("<h2>Interpretation</h2>", paste0("<p>", md(unlist(strsplit(paste(notes, collapse = "\n"), "\n\\s*\n"))), "</p>", collapse = "")) else ""

img <- function(f, alt) sprintf('<img src="data:image/png;base64,%s" alt="%s">', base64encode(f), alt)
htab <- paste0("<table><tr><th>Item</th><th>", mic, "</th><th>Cohort</th></tr>", paste(sprintf("<tr><td>%s</td><td><b>%s</b></td><td>%s</td></tr>", tab$item, tab$participant, tab$cohort), collapse = ""), "</table>")
html <- sprintf('<!DOCTYPE html><html lang="en"><head><meta charset="utf-8"><title>Participant profile %s</title><style>
body{font-family:system-ui,-apple-system,Segoe UI,sans-serif;max-width:1150px;margin:2em auto;padding:0 1em;color:#191919;line-height:1.45}
h1{font-size:1.5em;margin-bottom:.2em}h2{font-size:1.15em;border-bottom:1px solid #ddd;padding-bottom:.2em;margin-top:1.8em}
.sub{color:#666}.conf{background:#fff4e5;border-left:4px solid #f47230;padding:.5em .8em;font-size:.9em}
img{max-width:100%%;border:1px solid #eee;margin:.6em 0}table{border-collapse:collapse;font-size:.9em}td,th{border-bottom:1px solid #eee;padding:.25em .8em;text-align:left}
.auto p{margin:.4em 0}</style></head><body>
<h1>Participant profile: %s</h1><p class="sub">GCAT microbiome cohort (n = %d). Stool collected %s; age %s, %s. Percentiles are within the cohort.</p>
<p class="conf">Contains individual health data: for internal research use only. One stool sample; abundances from Kraken2/Bracken (UHGG); functions from HUMAnN 3.9 KEGG orthologues. Not a clinical report.</p>
%s
<h2>Automatic summary</h2><div class="auto">%s</div>
<h2>Position in the microbiome gradient space</h2><p>Each dot is a participant, coloured by H; the participant is the yellow point. H = (G1 − G3)/√2 runs from Bacteroides-dominated, fast-transit communities (low) to diverse, slow-transit, Oscillospirales-rich ones (high), and carries most of the health and lifestyle signal in the cohort.</p>%s
<h2>Microbiome measures</h2>%s%s%s
<h2>Functional potential</h2><p>Percentile of each curated marker gene group. Colour shows how the gene group varies with H in the cohort (red = higher at high H, blue = lower), so blue genes at high percentiles and red genes at low percentiles mark a low-H functional profile.</p>%s
<h2>Lifestyle and health</h2>%s%s%s
</body></html>', mic, mic, n, format(d$fecal_date[i]), d$Age[i], tolower(as.character(cv$sex[i])), notes_html,
  paste0("<p>", auto, "</p>", collapse = ""), img(f1, "clouds"), img(f2, "microbiome distributions"), img(f3, "genera"), img(f4, "composition"),
  img(f5, "functions"), htab, img(f6, "lifestyle"), img(f7, "diet vs H"))
out <- file.path(od, paste0(mic, "_profile.html")); writeLines(html, out, useBytes = TRUE)
cat("wrote", out, round(file.size(out) / 1e6, 1), "MB\n")
