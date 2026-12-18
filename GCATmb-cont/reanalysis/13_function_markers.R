# Phase J: applied functional reading of the gradients from bacterial gene content (HUMAnN 3.9 KEGG orthologs, unstratified CPM).
# Curated marker genes of health-relevant functions; log10 CPM regressed jointly on G1 + G2 + G3 + age + sex + batch.
# Effects in SD of log abundance per SD of gradient. H = (G1 - G3)/sqrt(2) is a rotation of the same model: b_H = (b1 - b3)/sqrt(2)
# (exact because the varimax scores are uncorrelated), with its SE from the coefficient covariance.
# The unstratified KO table is extracted once from the shared folder (read-only) into .tmp/re/ko_unstrat.tsv:
#   awk -F'\t' 'NR==1 || $1 !~ /\|/' <GCATmb>/7_humann3_functionality/GCATmb_1300_genefamilies-cpm-ko.tsv
suppressMessages({library(data.table); library(ggplot2)})
core <- readRDS("audit/out/02_core.rds"); d <- readRDS("reanalysis/out/01_dat.rds"); ax <- readRDS("reanalysis/out/02d_axes.rds")
ids <- rownames(core$clr); S <- ax$S
ko <- fread(".tmp/re/ko_unstrat.tsv", sep = "\t", header = TRUE, check.names = FALSE)
setnames(ko, 1, "id"); cn <- sub("[BC]$", "", sub("_.*", "", colnames(ko)[-1])); setnames(ko, 2:ncol(ko), cn)
stopifnot(all(ids %in% cn))
M <- as.matrix(ko[, ..ids]); rownames(M) <- ko$id
kname <- fread("/mnt/nas-0/hydra/ubs/shared/projects/microbiome/GCATmb/7_humann3_functionality/humann_rename_database/full_mapping_v201901b/map_ko_name.txt",
               sep = "\t", header = FALSE, col.names = c("ko", "name"), quote = "")

## curated markers: function -> KOs (summed CPM). Category for display.
mk <- list(
  `SCFA production` = list(`Butyrate: butyrate kinase / phosphotransbutyrylase (buk, ptb)` = c("K00929", "K00634"),
                           `Butyrate: butyryl-CoA dehydrogenase (bcd)` = "K00248",
                           `Butyrate/acetate: acetate CoA-transferase (but-type)` = c("K01034", "K01035", "K19709"),
                           `Propionate: 1,2-propanediol pathway (pduC, pduP)` = c("K01699", "K13922"),
                           `Propionate: methylmalonyl-CoA (succinate) pathway` = c("K01847", "K01848", "K11264"),
                           `Lactate production (ldh)` = "K00016"),
  `Fibre and glycan use` = list(`Starch: alpha-amylase, pullulanase` = c("K01176", "K01200"),
                           `Starch utilisation system (SusC/SusD)` = c("K21573", "K21572"),
                           `Cellulose/hemicellulose (endoglucanase, xylanase)` = c("K01179", "K01181"),
                           `beta-glucosidase` = "K05349"),
  `Mucin degradation` = list(`Sialidase (nanH)` = "K01186", `alpha-L-fucosidase` = c("K01206", "K15923"),
                           `N-acetylglucosaminidase / hexosaminidase` = c("K01205", "K12373")),
  `Gas and microbial metabolites` = list(`Methanogenesis (mcrA)` = "K00399", `Sulfate reduction to H2S (dsrAB, aprA)` = c("K11180", "K11181", "K00394"),
                           `TMA from choline (cutC)` = "K20038", `TMA from carnitine (cntA/B)` = c("K22443", "K22444"),
                           `Indole from tryptophan (tnaA)` = "K01667", `Urease (ureC)` = "K01428"),
  `Bile acids` = list(`Bile salt hydrolase (bsh)` = "K01442", `Secondary bile acids, 7-dehydroxylation (baiB, baiCD)` = c("K15868", "K15873")),
  `Pro-inflammatory structures` = list(`Lipid A (LPS) biosynthesis (lpxA, lpxC, lpxD)` = c("K00677", "K02535", "K02536"), `Flagellin (fliC)` = "K02406"),
  `Antibiotic resistance` = list(`Tetracycline resistance (ribosomal protection tet; tetX)` = c("K18220", "K18221"),
                           `Erm 23S rRNA methylase (MLS resistance)` = "K00561", `Class A beta-lactamase` = "K17836"))
## fermentation and gas metabolism (V8): saccharolytic end products, H2 production, H2 disposal (gas sinks), protein fermentation
mk2 <- list(
  `Saccharolytic end products` = list(`Acetate (ack, pta)` = c("K00925", "K00625", "K13788"), `Formate (pflB)` = "K00656",
                           `Ethanol (adhE)` = "K04072", `Succinate (fumarate reductase frdA)` = "K00244", `Lactate production (ldh)` = "K00016",
                           `Lactate utilisation (lldEFG, D-lactate DH)` = c("K18928", "K18929", "K18930", "K00102", "K03777"),
                           `Propionate: methylmalonyl-CoA (succinate) pathway` = c("K01847", "K01848", "K11264"), `Propionate: 1,2-propanediol pathway (pduC, pduP)` = c("K01699", "K13922"),
                           `Butyrate: butyrate kinase / phosphotransbutyrylase (buk, ptb)` = c("K00929", "K00634")),
  `H2 production` = list(`[FeFe]-hydrogenases (ferredoxin, bifurcating hydABC)` = c("K00533", "K00532", "K17997", "K17998", "K17999"),
                           `Formate hydrogenlyase (hycE, Enterobacteriaceae)` = "K15830"),
  `H2 disposal (gas sinks)` = list(`Methanogenesis: CH4 (mcrABG)` = c("K00399", "K00401", "K00402"), `Sulfate reduction: H2S (dsrAB, aprA)` = c("K11180", "K11181", "K00394"),
                           `Reductive acetogenesis (acsB, CODH/ACS)` = c("K14138", "K00193")),
  `Protein fermentation` = list(`Branched-chain amino acids (bkdA)` = c("K00166", "K00167"), `Aromatic amino acids (iorAB)` = c("K00179", "K00180"),
                           `Indole from tryptophan (tnaA)` = "K01667", `Histamine (hdc)` = "K01590", `Tyramine (tdc)` = "K22330",
                           `Cadaverine / putrescine (cadA, speF)` = c("K01582", "K01581"), `Ammonia from urea (ureC)` = "K01428",
                           `H2S from taurine / sulfite / cysteine (tpa, asrA, dcyD)` = c("K03851", "K16950", "K05396")))
all_k <- unique(c(unlist(mk), unlist(mk2))); miss <- setdiff(all_k, rownames(M))
cat("KOs missing from the table:", if (length(miss)) paste(miss, collapse = " ") else "none", "\n")

meta <- data.frame(S, age10 = d$Age / 10, sex = d$Sex, batch = factor(d$batch))
fit1 <- function(y) { m <- lm(y ~ G1 + G2 + G3 + age10 + sex + batch, data = meta); b <- coef(m)[c("G1", "G2", "G3")]; V <- vcov(m)[c("G1", "G2", "G3"), c("G1", "G2", "G3")]
  cH <- c(1, 0, -1) / sqrt(2); est <- c(b, H = sum(cH * b)); se <- c(sqrt(diag(V)), H = sqrt(drop(t(cH) %*% V %*% cH)))
  sdy <- sd(y); data.frame(gradient = names(est), beta = est / sdy, p = 2 * pnorm(-abs(est / se))) }
fval <- function(k) { v <- colSums(M[intersect(k, rownames(M)), , drop = FALSE]); list(v = v, y = log10(v + max(min(v[v > 0]) / 2, 1e-3))) }
DIV <- c("#1757ac", "#6aabf1", "#e9e9e9", "#f08a8b", "#c42a2b")
run_set <- function(mk, csv, png, title, height) {
  res <- do.call(rbind, lapply(names(mk), function(cat_) do.call(rbind, lapply(names(mk[[cat_]]), function(f) { k <- intersect(mk[[cat_]][[f]], rownames(M)); if (!length(k)) return(NULL)
    z <- fval(k); cbind(category = cat_, fun = f, kos = paste(k, collapse = " "), prev = mean(z$v > 0), median_cpm = median(z$v), fit1(z$y)) }))))
  res$q <- p.adjust(res$p, "BH"); write.csv(res, csv, row.names = FALSE)
  rare <- unique(res$fun[res$prev < .02]); if (length(rare)) cat("not plotted (<2% carriers):", paste(rare, collapse = "; "), "\n")   # too rare to read
  res <- res[res$prev >= .02, ]
  w <- reshape(res[, c("fun", "prev", "gradient", "beta", "q")], idvar = c("fun", "prev"), timevar = "gradient", direction = "wide")
  w$fun <- substr(w$fun, 1, 50); w[, -1] <- round(w[, -1], 2); print(w, row.names = FALSE)
  res$fun <- factor(res$fun, levels = intersect(rev(unique(unlist(lapply(mk, names)))), res$fun)); res$category <- factor(res$category, levels = names(mk))
  res$gradient <- factor(res$gradient, levels = c("G1", "G2", "G3", "H"), labels = c("G1", "G2", "G3", "H = (G1 − G3)/√2"))
  lim <- max(abs(res$beta))
  lab <- function(x) sprintf("%s  [%s%% carriers, median %s CPM]", x, round(100 * res$prev[match(x, res$fun)]), signif(res$median_cpm[match(x, res$fun)], 2))
  p <- ggplot(res, aes(gradient, fun)) +
    geom_point(aes(size = abs(beta), fill = beta, colour = q < 0.05), shape = 21, stroke = .6) +
    geom_text(aes(label = ifelse(q < 0.05, sprintf("%+.2f", beta), "")), size = 2.4, colour = "#191919", nudge_x = .32) +
    facet_grid(category ~ ., scales = "free_y", space = "free_y", switch = "y") +
    scale_fill_gradientn(colours = DIV, limits = c(-lim, lim), name = "SD of log abundance\nper SD of score") +
    scale_colour_manual(values = c(`FALSE` = "#d0d0d0", `TRUE` = "#191919"), labels = c("q ≥ 0.05", "q < 0.05"), name = NULL) +
    scale_size_area(max_size = 7, guide = "none") + scale_y_discrete(labels = lab) +
    labs(title = title, subtitle = "log10 CPM ~ G1 + G2 + G3 + age + sex + batch (n = 1,292); H effect = (b1 − b3)/√2 from the same model; BH-adjusted", x = NULL, y = NULL) +
    theme_minimal(base_size = 10) + theme(strip.text.y.left = element_text(angle = 0, face = "bold", hjust = 1), strip.placement = "outside", plot.title.position = "plot",
          panel.grid.major = element_line(colour = "#eeeeee", linewidth = .3), plot.title = element_text(face = "bold", size = 11), legend.position = "right")
  ggsave(png, p, width = 12.5, height = height, dpi = 200, bg = "white"); invisible(res) }
run_set(mk, "reanalysis/out/13_function_markers.csv", "paper-v8/figures/explore/V7_function_markers.png",
        "Functional potential along the gradients: curated marker genes (HUMAnN KEGG orthologs)", 10)
run_set(mk2, "reanalysis/out/13_fermentation_gas.csv", "paper-v8/figures/explore/V8_fermentation_gas.png",
        "Fermentation and gas metabolism along the gradients: marker genes (HUMAnN KEGG orthologs)", 9)

## methanogens and stool form: methane slows transit, so carriers should have harder stools, and this should run through G1
cv <- data.frame(bristol = d$bristol, hard = d$deposition_hard_ball, age10 = d$Age / 10, sex = d$Sex, batch = factor(d$batch))
mcr <- fval(c("K00399", "K00401", "K00402"))$v > 0
gmap <- read.csv("reanalysis/out/00_genus_map.csv"); rel <- core$otu / rowSums(core$otu)
mbb <- rowSums(rel[, gmap$Genus[match(colnames(rel), gmap$species)] %in% "Methanobrevibacter", drop = FALSE])
cat("\nmcrA-gene carriers:", round(mean(mcr), 3), "; Methanobrevibacter >0.1% (taxonomy):", round(mean(mbb > 1e-3), 3), "; agreement:", round(mean(mcr == (mbb > 1e-3)), 3), "\n")
cat("hard-ball stool variable:\n"); print(table(cv$hard, useNA = "ifany"))
mc <- function(f, dat = cv) { m <- lm(f, data = dat); round(summary(m)$coefficients[2, c(1, 2, 4)], 4) }
cat("Bristol ~ methanogen carrier (gene) + age + sex + batch:", mc(bristol ~ mcr + age10 + sex + batch), "\n")
cat("Bristol ~ log10 Methanobrevibacter + age + sex + batch:", mc(bristol ~ log10(mbb + 1e-5) + age10 + sex + batch), "\n")
cat("  ... + G1 (does G1 carry the association?):", mc(bristol ~ log10(mbb + 1e-5) + G1 + age10 + sex + batch, cbind(cv, G1 = S[, "G1"])), "\n")
cat("Methanobrevibacter >0.1% by G1 quartile:", round(tapply(mbb > 1e-3, cut(S[, "G1"], quantile(S[, "G1"], 0:4 / 4), include.lowest = TRUE), mean), 2), "\n")
cat("done\n")
