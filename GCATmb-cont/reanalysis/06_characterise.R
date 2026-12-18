# Phase D2: characterising the structure without circularity.
#  (a) the 502 species that define the plane: descriptive Spearman correlation with coordinates (no p-values)
#  (b) species NOT among the 502 (prevalence >=10%): LinDA on coordinates (independent of construction)
#  (c) MetaCyc unstratified pathways (HUMAnN 3.9; not used to build the axes): LinDA ~ G1 + G2 + G3 + age + sex + batch
suppressMessages({library(MicrobiomeStat); library(readr); library(dplyr); library(stringr)})
core <- readRDS("audit/out/02_core.rds"); d <- readRDS("reanalysis/out/01_dat.rds"); a <- readRDS("reanalysis/out/04_assoc.rds")   # Y: G1-G3 (+ agy dims, Shannon)
ids <- rownames(core$clr); Y <- a$Y
meta <- data.frame(G1 = Y$G1, G2 = Y$G2, G3 = Y$G3, age10 = d$Age / 10, sex = d$Sex, batch = d$batch, row.names = ids)
# (a) descriptive loadings
coord <- Y[, c("G1", "G2", "G3", "Dim1_agy", "Shannon")]
loads <- data.frame(species = colnames(core$clr), cor(core$clr, coord, method = "spearman"),
                    mean_rel_pct = 100 * colMeans(core$filt / rowSums(core$filt)))
write.csv(loads, "reanalysis/out/06_species_loadings.csv", row.names = FALSE)
# (b) non-defining species: integer ConQuR counts, all species, drop the 502
x <- readRDS("/mnt/nas-0/hydra/ubs/shared/projects/microbiome/GCATmb/1_preprocessing/6_post_kraken/0.2_taxa_corrected_0.rds")[, ids]
sp <- sub(".*\\|s__", "", rownames(x)); sp2 <- sub("^([A-Za-z0-9-]+?)_[A-Z]{1,2}_", "\\1_", sp)
defn <- sp %in% colnames(core$clr) | sp2 %in% colnames(core$clr)
xo <- x[!defn & rowMeans(x > 0) >= 0.10, ]
cat("non-defining species with prevalence>=10%:", nrow(xo), " (share of reads:", round(median(colSums(xo) / colSums(x)), 4), ")\n")
lo <- linda(as.matrix(xo), meta, formula = "~ G1 + G2 + G3 + age10 + sex", feature.dat.type = "count", prev.filter = 0.1, verbose = FALSE)$output
nd <- do.call(rbind, lapply(c("G1", "G2", "G3"), function(g) data.frame(feature = rownames(lo[[g]]), dim = g, lo[[g]][, c("log2FoldChange", "lfcSE", "pvalue")])))
nd$q <- p.adjust(nd$pvalue, "BH"); nd$species <- sub(".*\\|s__", "", nd$feature); nd$genus <- sub(".*\\|g__([^|]+).*", "\\1", nd$feature)
write.csv(nd, "reanalysis/out/06_nondefining_species_linda.csv", row.names = FALSE)
print(with(nd, table(dim, sig = ifelse(q < 0.05, ifelse(log2FoldChange > 0, "pos", "neg"), "ns"))))
# (c) pathways
P <- "/mnt/nas-0/hydra/ubs/shared/projects/microbiome/GCATmb/7_humann3_functionality"
tab <- read_tsv(file.path(P, "GCATmb_1300_pathabundance-cpm.tsv"), col_types = cols())
colnames(tab) <- sub("[BC]$", "", sub("_.*", "", colnames(tab))); colnames(tab)[1] <- "function_id"
un <- tab %>% filter(!str_detect(function_id, "\\|"), !function_id %in% c("UNMAPPED", "UNINTEGRATED"))
mat <- as.matrix(un[, ids]); rownames(mat) <- un$function_id
lp <- linda(mat, meta, formula = "~ G1 + G2 + G3 + age10 + sex + batch", feature.dat.type = "proportion", prev.filter = 0.1, verbose = FALSE)$output
pw <- do.call(rbind, lapply(c("G1", "G2", "G3"), function(g) data.frame(pathway = rownames(lp[[g]]), dim = g, lp[[g]][, c("log2FoldChange", "lfcSE", "pvalue")])))
pw$q <- p.adjust(pw$pvalue, "BH")
pw$mean_cpm <- rowMeans(mat)[pw$pathway]
write.csv(pw, "reanalysis/out/06_pathways_linda.csv", row.names = FALSE)
print(with(pw, table(dim, sig = ifelse(q < 0.05, ifelse(log2FoldChange > 0, "pos", "neg"), "ns"))))
for (dm in c("G1", "G2", "G3")) { s <- pw[pw$dim == dm & pw$q < 0.05, ]; s <- s[order(s$log2FoldChange), ]
  cat("==", dm, "lowest:\n"); print(head(s[, c("pathway", "log2FoldChange", "q")], 10), row.names = FALSE)
  cat("==", dm, "highest:\n"); print(tail(s[, c("pathway", "log2FoldChange", "q")], 10), row.names = FALSE) }
