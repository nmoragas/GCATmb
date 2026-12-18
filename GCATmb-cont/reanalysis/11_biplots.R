# Phase H: three biplots in the gradient planes (G1xG2, G1xG3, G2xG3).
# Participants (faint), genera (structure correlations of genus CLR with the gradients) and host covariates as supplementary
# variables (marginal correlations with the gradients, drawn x2.5 so they are visible next to the much stronger genus correlations).
suppressMessages({library(ggplot2); library(ggrepel); library(patchwork); library(zCompositions)})
source("reanalysis/00_covars.R")
core <- readRDS("audit/out/02_core.rds"); d <- readRDS("reanalysis/out/01_dat.rds"); ax <- readRDS("reanalysis/out/02d_axes.rds")
h <- readRDS("reanalysis/out/03_history.rds"); di <- readRDS("reanalysis/out/09_diet.rds"); cv <- mkcov(d)
S <- ax$S

## genera: same genus CLR as in the robustness analysis (02d)
gmap <- read.csv("reanalysis/out/00_genus_map.csv"); gen_of <- function(sp) gmap$Genus[match(sp, gmap$species)]   # lineage genus (00_genus_map.R)
rel <- core$otu / rowSums(core$otu); genus <- gen_of(colnames(rel))
G <- t(rowsum(t(rel), genus)); G <- G[, colMeans(G > 0) >= 0.5 & colMeans(G) >= 1e-4]
Z <- cmultRepl(G, method = "CZM", output = "p-counts", z.warning = 1, suppress.print = TRUE); Lg <- log(Z); Gc <- Lg - rowMeans(Lg)
rg <- cor(Gc, S)
# arrows only for genera with mean relative abundance >= 0.1%: rare, near-ubiquitous genera (e.g. Bacillus, median 3e-6) track
# misassigned reads from abundant relatives rather than community members
rg_show <- rg[colnames(G)[colMeans(G) >= 1e-3], ]

## host covariates (indicators for categories; numeric as is)
b <- function(x) as.numeric(x)
X <- data.frame(
  `Bristol type` = cv$bristol, Laxative = b(cv$laxative), `Antibiotics <=1 m` = b(cv$abx == "<=1m"), `Antibiotics 1-3 m` = b(cv$abx == "1-3m"),
  `Infection <=1 y (EHR)` = b(!is.na(h$inf_last_yrs) & h$inf_last_yrs <= 1), `Acid suppressant` = b(cv$ppi), BMI = cv$bmi,
  Obese = b(cv$bmi_cat == "obese"), `Current smoker` = b(cv$smoking == "current"), `Former smoker` = b(cv$smoking == "former"),
  `Never drinker` = b(cv$alcohol == "never"), `High alcohol` = b(cv$alcohol == "high"), `Diet score (stool q.)` = cv$diet,
  `Prudent diet (FFQ)` = di$DI$prudent, `Western diet (FFQ)` = di$DI$western, `Physical activity` = cv$pa_mets, Age = cv$age10 * 10,
  Male = b(cv$sex == levels(cv$sex)[2]), University = b(cv$educ == "university"), Hypertension = b(cv$hypertension),
  Diabetes = b(cv$diabetes), `Digestive disease` = b(cv$digestive), `Respiratory disease` = b(cv$respir), check.names = FALSE)
rc <- cor(X, S, use = "pairwise.complete.obs")
write.csv(data.frame(type = c(rep("genus", nrow(rg)), rep("covariate", nrow(rc))), variable = c(rownames(rg), rownames(rc)),
                     round(rbind(rg, rc), 3), mean_rel = c(signif(colMeans(G)[rownames(rg)], 3), rep(NA, nrow(rc)))),
          "reanalysis/out/11_biplot_correlations.csv", row.names = FALSE)   # mean_rel lets the 3D view filter rare genera

## plot
th <- theme_minimal(base_size = 10) + theme(panel.grid.minor = element_blank(), plot.title = element_text(face = "bold", size = 10),
        panel.grid.major = element_line(colour = "#e6e6e6", linewidth = .3), text = element_text(colour = "#191919"))
lab <- c(G1 = "G1 transit (+ Oscillospirales, slow transit)", G2 = "G2 (+ Prevotella)", G3 = "G3 (+ Bacteroides dominance)")
kc <- 2.5; ngen <- 12; ncov <- 10
circ <- data.frame(x = cos(seq(0, 2 * pi, length.out = 200)), y = sin(seq(0, 2 * pi, length.out = 200)))
bip <- function(a, b, tag) {
  pg <- data.frame(name = rownames(rg_show), x = rg_show[, a], y = rg_show[, b]); pg <- pg[order(-(pg$x^2 + pg$y^2)), ][1:ngen, ]
  pc <- data.frame(name = rownames(rc), x = kc * rc[, a], y = kc * rc[, b]); pc <- pc[order(-(pc$x^2 + pc$y^2)), ][1:ncov, ]
  pts <- data.frame(x = S[, a] / 3.2, y = S[, b] / 3.2)              # participants rescaled to the unit circle
  ggplot() + geom_path(data = circ, aes(x, y), colour = "#d0d0d0", linewidth = .3) +
    geom_point(data = pts, aes(x, y), colour = "#bdbdbd", size = .4, alpha = .35) +
    geom_segment(data = pg, aes(0, 0, xend = x, yend = y), colour = "#257de0", linewidth = .45, arrow = arrow(length = unit(1.6, "mm"))) +
    geom_segment(data = pc, aes(0, 0, xend = x, yend = y), colour = "#f47230", linewidth = .6, arrow = arrow(length = unit(1.6, "mm"))) +
    geom_text_repel(data = pg, aes(x, y, label = name), size = 2.7, fontface = "italic", colour = "#191919", max.overlaps = 40, seed = 1, box.padding = .35, force = 2,
                    segment.colour = "#9c9c9c", segment.size = .2) +
    geom_text_repel(data = pc, aes(x, y, label = name), size = 2.7, fontface = "bold", colour = "#191919", max.overlaps = 40, seed = 2, box.padding = .35, force = 2,
                    segment.colour = "#9c9c9c", segment.size = .2) +
    coord_equal(xlim = c(-1.1, 1.1), ylim = c(-1.1, 1.1)) + labs(title = tag, x = lab[a], y = lab[b]) + th }
fig <- (bip("G1", "G2", "A  G1 × G2") | bip("G1", "G3", "B  G1 × G3") | bip("G2", "G3", "C  G2 × G3")) +
  plot_annotation(caption = paste0("Blue arrows, italic labels: the ", ngen, " genera (mean relative abundance >= 0.1%) most correlated with the plane (correlation of genus CLR with the gradients). ",
    "Orange arrows, bold labels: the ", ncov, " host characteristics most correlated with the plane, correlations multiplied by ", kc, ".\n",
    "Grey points: participants (scores / 3.2). Arrows pointing the same way indicate positive correlation; the unit circle marks r = 1 for genera."),
    theme = theme(plot.caption = element_text(size = 8.5, colour = "#444444", hjust = 0)))
ggsave("paper-v8/figures/FigS2_biplots.png", fig, width = 18, height = 6.8, dpi = 300, bg = "white")
cat("covariate correlations (max |r| per gradient):\n"); print(round(apply(abs(rc), 2, max), 2))
