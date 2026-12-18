# 02_dimension_interpretation_taxa_and_function.R
# Biological interpretation of the 2D microbiome spectrum (Dim1: Diversity; Dim2: Prevotella-Bacteroides)
# across (A) genus-level and species-level microbiota (LinDA on ConQuR integer counts + varimax CLR loadings)
# and (B) unstratified, batch-adjusted HUMAnN 3.9 MetaCyc functional pathways (LinDA).

suppressMessages({
  library(MicrobiomeStat)
  library(readr)
  library(dplyr)
  library(stringr)
})

ROOT <- "/home/h501uvma/prj/GCATmb"
P_NAS <- "/mnt/nas-0/hydra/ubs/shared/projects/microbiome/GCATmb"
OUT_RES <- file.path(ROOT, "paper-revised/results")
OUT_TAB <- file.path(ROOT, "paper-revised/tables")

s2 <- readRDS(file.path(OUT_RES, "core_2d_spectrum.rds"))
df <- s2$df
ids <- df$sample_id

meta <- data.frame(
  Dim1 = df$Dim1,
  Dim2 = df$Dim2,
  Age10 = df$Age10,
  Sex = df$Sex,
  Batch = df$Batch,
  row.names = ids
)

# -----------------------------------------------------------------------------
# 1. Varimax CLR loadings (exact species loadings on the 2D rotated axes)
# -----------------------------------------------------------------------------
L2 <- s2$pc$rotation[, 1:2] %*% diag(s2$pc$sdev[1:2])
L_rot <- unclass(s2$vm$loadings)
i1 <- s2$orient_idx["i1"]; i2 <- s2$orient_idx["i2"]
s1 <- s2$orient_sign["s1"]; s2_sgn <- s2$orient_sign["s2"]

sp_load <- data.frame(
  species = rownames(L2),
  loading_Dim1 = as.numeric(L_rot[, i1] * s1),
  loading_Dim2 = as.numeric(L_rot[, i2] * s2_sgn),
  stringsAsFactors = FALSE
)
write.csv(sp_load, file.path(OUT_TAB, "Table_S3_species_varimax_loadings_502.csv"), row.names = FALSE)

# -----------------------------------------------------------------------------
# 2. Genus-level LinDA (~ Dim1 + Dim2 + Age10 + Sex) on ConQuR integer counts
# -----------------------------------------------------------------------------
cat("[02] Running genus-level LinDA along Dim1 and Dim2...\n")
x_cnt <- readRDS(file.path(P_NAS, "1_preprocessing/6_post_kraken/0.2_taxa_corrected_0.rds"))[, ids]
gen_nm <- sub(".*\\|g__", "", sub("\\|s__.*", "", rownames(x_cnt)))
gen_nm <- sub("_[A-Z]{1,2}$", "", gen_nm)
g_cnt <- rowsum(x_cnt, gen_nm)
g_cnt <- g_cnt[rownames(g_cnt) != "", ]
g_rel <- sweep(g_cnt, 2, colSums(g_cnt), "/")
g_keep <- rowSums(g_rel > 0.001) >= ceiling(0.05 * ncol(g_cnt))
g_cnt <- g_cnt[g_keep, ]
g_mean_pct <- 100 * rowMeans(g_rel[g_keep, ])
cat("Genera tested:", nrow(g_cnt), "\n")

ld_gen <- linda(g_cnt, meta, formula = "~ Dim1 + Dim2 + Age10 + Sex",
                feature.dat.type = "count", verbose = FALSE)$output

extract_linda <- function(out_list, term, feat_col) {
  d <- out_list[[term]]
  data.frame(
    feature = rownames(d),
    dimension = term,
    log2FC_per_SD = d$log2FoldChange,
    se = d$lfcSE,
    p = d$pvalue,
    stringsAsFactors = FALSE
  )
}

gen_res <- rbind(
  extract_linda(ld_gen, "Dim1", "genus"),
  extract_linda(ld_gen, "Dim2", "genus")
)
gen_res$q <- p.adjust(gen_res$p, "BH")
gen_res$mean_rel_pct <- round(g_mean_pct[gen_res$feature], 3)
names(gen_res)[1] <- "genus"
write.csv(gen_res, file.path(OUT_TAB, "Table_S4_genus_LinDA_2D_spectrum.csv"), row.names = FALSE)

cat("Genus LinDA FDR<0.05 counts:\n")
print(table(gen_res$dimension, gen_res$q < 0.05 & gen_res$log2FC_per_SD > 0))
print(table(gen_res$dimension, gen_res$q < 0.05 & gen_res$log2FC_per_SD < 0))

cat("\nTop 10 positive & negative genera on Dim1 (Diversity, mean_rel >= 0.5%):\n")
g1 <- gen_res[gen_res$dimension == "Dim1" & gen_res$q < 0.05 & gen_res$mean_rel_pct >= 0.5, ]
print(head(g1[order(-g1$log2FC_per_SD), c("genus", "log2FC_per_SD", "q", "mean_rel_pct")], 10), row.names = FALSE)
print(head(g1[order(g1$log2FC_per_SD), c("genus", "log2FC_per_SD", "q", "mean_rel_pct")], 10), row.names = FALSE)

cat("\nTop 10 positive & negative genera on Dim2 (Prevotella, mean_rel >= 0.5%):\n")
g2 <- gen_res[gen_res$dimension == "Dim2" & gen_res$q < 0.05 & gen_res$mean_rel_pct >= 0.5, ]
print(head(g2[order(-g2$log2FC_per_SD), c("genus", "log2FC_per_SD", "q", "mean_rel_pct")], 10), row.names = FALSE)
print(head(g2[order(g2$log2FC_per_SD), c("genus", "log2FC_per_SD", "q", "mean_rel_pct")], 10), row.names = FALSE)

# -----------------------------------------------------------------------------
# 3. Species-level LinDA (~ Dim1 + Dim2 + Age10 + Sex) on ConQuR integer counts
# -----------------------------------------------------------------------------
cat("\n[02] Running species-level LinDA along Dim1 and Dim2...\n")
sp_rel <- sweep(x_cnt, 2, colSums(x_cnt), "/")
sp_keep <- rowSums(sp_rel > 0.001) >= ceiling(0.05 * ncol(x_cnt))
sp_cnt <- x_cnt[sp_keep, ]
sp_mean_pct <- 100 * rowMeans(sp_rel[sp_keep, ])
cat("Species tested (ConQuR counts, >0.1% in >=5%):", nrow(sp_cnt), "\n")

ld_sp <- linda(sp_cnt, meta, formula = "~ Dim1 + Dim2 + Age10 + Sex",
               feature.dat.type = "count", verbose = FALSE)$output
sp_res <- rbind(
  extract_linda(ld_sp, "Dim1", "species"),
  extract_linda(ld_sp, "Dim2", "species")
)
sp_res$q <- p.adjust(sp_res$p, "BH")
sp_res$mean_rel_pct <- round(sp_mean_pct[sp_res$feature], 3)
sp_res$species_short <- sub(".*\\|s__", "", sp_res$feature)
names(sp_res)[1] <- "lineage"
write.csv(sp_res, file.path(OUT_TAB, "Table_S5_species_LinDA_2D_spectrum.csv"), row.names = FALSE)
cat("Species LinDA FDR<0.05 counts by dimension & sign:\n")
print(table(sp_res$dimension, ifelse(sp_res$q >= 0.05, "ns", ifelse(sp_res$log2FC_per_SD > 0, "pos", "neg"))))

# -----------------------------------------------------------------------------
# 4. MetaCyc Functional Pathway LinDA (~ Dim1 + Dim2 + Age10 + Sex + Batch)
#    Unstratified totals only (fixes v6 1.36x double-counting) + Batch adjustment!
# -----------------------------------------------------------------------------
cat("\n[02] Running batch-adjusted HUMAnN3 MetaCyc pathway LinDA...\n")
tab <- read_tsv(file.path(P_NAS, "7_humann3_functionality/GCATmb_1300_pathabundance-cpm.tsv"),
                col_types = cols())
colnames(tab) <- sub("[BC]$", "", sub("_.*", "", colnames(tab)))
colnames(tab)[1] <- "function_id"
un <- tab %>% filter(!str_detect(function_id, "\\|"),
                     !function_id %in% c("UNMAPPED", "UNINTEGRATED"))
pw_mat <- as.matrix(un[, ids])
rownames(pw_mat) <- un$function_id
pw_mean_cpm <- rowMeans(pw_mat)

ld_pw <- linda(pw_mat, meta, formula = "~ Dim1 + Dim2 + Age10 + Sex + Batch",
               feature.dat.type = "proportion", prev.filter = 0.10, verbose = FALSE)$output
pw_res <- rbind(
  extract_linda(ld_pw, "Dim1", "pathway"),
  extract_linda(ld_pw, "Dim2", "pathway")
)
pw_res$q <- p.adjust(pw_res$p, "BH")
pw_res$mean_cpm <- round(pw_mean_cpm[pw_res$feature], 1)
pw_res$pw_id <- sub(":.*", "", pw_res$feature)
names(pw_res)[1] <- "pathway"

# Assign broad functional themes for clean biological interpretation
classify_pw <- function(x) {
  xl <- tolower(x)
  ifelse(grepl("methanogen|methyl-coenzyme|archae|factor 420", xl), "Methanogenesis & archaeal metabolism",
  ifelse(grepl("biosynthesis.*(amino|histidine|arginine|lysine|tryptophan|isoleucine|leucine|valine|methionine|serine|glycine|proline|threonine|chorismate|aromatic)|degradation.*(amino|arginine|ornithine|histidine|lysine|tyrosine|tryptophan|glutamate)", xl), "Amino acid metabolism",
  ifelse(grepl("vitamin|biotin|folate|flavin|thiamine|pyridoxal|cobalamin|coenzyme|nad|heme|ubiquinol|menaquinol|pantothenate|cofactor|pterin", xl), "Cofactor & vitamin biosynthesis",
  ifelse(grepl("starch|glycogen|sucrose|lactose|galactose|glucose|fructose|mannose|xylose|arabinose|rhamnose|fucose|pectin|cellulose|xyloglucan|inositol|carbohydrate|glycolysis|gluconeogen|pentose|ferment|pyruvate|tca|citrate", xl), "Carbohydrate & central carbon",
  ifelse(grepl("lipid|fatty acid|phosphatidyl|isoprenoid|mevalonate|geranyl|terpenoid|cardiolipin|cdp-diacyl|palmitate|stearate|oleate", xl), "Lipid & isoprenoid metabolism",
  ifelse(grepl("nucleotide|purine|pyrimidine|adenosine|guanosine|uridine|cytidine|thymidine|inosine", xl), "Nucleotide metabolism",
  ifelse(grepl("peptidoglycan|lipopolysaccharide|kdo|octulosonate|o-antigen|teichoic|cell wall|s-layer", xl), "Cell-wall & LPS biosynthesis",
         "Other metabolism")))))))
}
pw_res$theme <- classify_pw(pw_res$pathway)
write.csv(pw_res, file.path(OUT_TAB, "Table_S6_pathways_LinDA_2D_spectrum.csv"), row.names = FALSE)

cat("Pathway LinDA FDR<0.05 counts (out of", length(unique(pw_res$pathway)), "tested):\n")
print(table(pw_res$dimension, ifelse(pw_res$q >= 0.05, "ns", ifelse(pw_res$log2FC_per_SD > 0, "pos", "neg"))))

cat("\nTheme summary (FDR < 0.05):\n")
pw_sig <- pw_res[pw_res$q < 0.05, ]
pw_sig$dir <- ifelse(pw_sig$log2FC_per_SD > 0, "pos", "neg")
print(table(pw_sig$theme, paste(pw_sig$dimension, pw_sig$dir, sep = "_")))

cat("\nTop 10 positive & negative pathways on Dim1 (Diversity):\n")
p1 <- pw_res[pw_res$dimension == "Dim1" & pw_res$q < 0.05, ]
print(head(p1[order(-p1$log2FC_per_SD), c("pw_id", "log2FC_per_SD", "q", "mean_cpm", "theme")], 10), row.names = FALSE)
print(head(p1[order(p1$log2FC_per_SD), c("pw_id", "log2FC_per_SD", "q", "mean_cpm", "theme")], 10), row.names = FALSE)

cat("\nTop 10 positive & negative pathways on Dim2 (Prevotella):\n")
p2 <- pw_res[pw_res$dimension == "Dim2" & pw_res$q < 0.05, ]
print(head(p2[order(-p2$log2FC_per_SD), c("pw_id", "log2FC_per_SD", "q", "mean_cpm", "theme")], 10), row.names = FALSE)
print(head(p2[order(p2$log2FC_per_SD), c("pw_id", "log2FC_per_SD", "q", "mean_cpm", "theme")], 10), row.names = FALSE)

saveRDS(list(
  sp_load = sp_load,
  gen_res = gen_res,
  sp_res = sp_res,
  pw_res = pw_res
), file.path(OUT_RES, "taxa_function_2d.rds"))

cat("\n[02] Saved taxa_function_2d.rds and tables successfully.\n")
