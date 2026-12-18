# HUMAnN3 MetaCyc differential abundance between clusters (Fig 6, Supp Table 9), corrected.
# Fixes: (1) unstratified community totals only (v6 added the collapsed stratified rows on top -> double counting);
# (2) UNMAPPED / UNINTEGRATED removed (not pathways); (3) explicit cluster names for every contrast.
# LinDA (MicrobiomeStat, CPM treated as proportions) replaces ANCOM-BC, which cannot be installed here; same model
# (cluster + sex + age). Pathways present in <10% of samples are not tested.
suppressMessages({library(MicrobiomeStat); library(readr); library(dplyr); library(stringr)})
P <- "/mnt/nas-0/hydra/ubs/shared/projects/microbiome/GCATmb/7_humann3_functionality"
core <- readRDS("audit/out/02_core.rds"); ids <- rownames(core$clr)
meta <- data.frame(cl = factor(core$cl, labels = c("HD", "ID", "LD")), Age = core$sd$Age, Sex = core$sd$Sex, row.names = ids)
tab <- read_tsv(file.path(P, "GCATmb_1300_pathabundance-cpm.tsv"), col_types = cols())
colnames(tab) <- sub("[BC]$", "", sub("_.*", "", colnames(tab))); colnames(tab)[1] <- "function_id"
un <- tab %>% filter(!str_detect(function_id, "\\|"), !function_id %in% c("UNMAPPED", "UNINTEGRATED"))
mat <- as.matrix(un[, ids]); rownames(mat) <- un$function_id
cat("pathways:", nrow(mat), " samples:", ncol(mat), "\n")
## size of the v6 inflation (published input vs correct unstratified totals)
v6in <- read_tsv(file.path(P, "4_analisis_diferencial_MetaCyc/GCATmb_1300_pathabundance_cpm_unstratified.tsv"), col_types = cols())
v6m <- as.matrix(v6in[match(rownames(mat), v6in$function_clean), ids])
ratio <- v6m / mat; ratio[!is.finite(ratio)] <- NA
infl <- c(median = median(ratio, na.rm = TRUE), quantile(ratio, c(.05, .95), na.rm = TRUE)); print(round(infl, 3))
fit <- function(ref) { m <- meta; m$cl <- relevel(m$cl, ref)
  linda(mat, m, formula = "~ cl + Age + Sex", feature.dat.type = "proportion", prev.filter = 0.1, verbose = FALSE)$output }
o1 <- fit("HD"); o2 <- fit("ID")
pick <- function(o, nm, ctr) data.frame(pathway = rownames(o[[nm]]), contrast = ctr, log2FC = o[[nm]]$log2FoldChange,
                                        se = o[[nm]]$lfcSE, p = o[[nm]]$pvalue)
res <- rbind(pick(o1, "clID", "ID vs HD"), pick(o1, "clLD", "LD vs HD"), pick(o2, "clLD", "LD vs ID"))
res$q <- p.adjust(res$p, "BH")
res$direction <- ifelse(res$q >= 0.05, "ns", ifelse(res$log2FC > 0, paste("higher in", sub(" vs.*", "", res$contrast)),
                                                     paste("higher in", sub(".*vs ", "", res$contrast))))
mcpm <- sapply(levels(meta$cl), function(c) rowMeans(mat[, meta$cl == c])); res <- cbind(res, round(mcpm[res$pathway, ], 1))
res$name <- un$function_id[match(res$pathway, un$function_id)]
saveRDS(list(res = res, inflation = infl, ratio_by_path = apply(ratio, 1, median, na.rm = TRUE)), "fixes/out/f08_humann_linda.rds")
openxlsx::write.xlsx(res, "fixes/out/SuppTable9_pathways_LinDA_corrected.xlsx")
cat("tested:", length(unique(res$pathway)), "\n"); print(table(res$contrast, res$direction))
key <- c("PWY-1269", "PWY-6147", "PWY-5005", "PWY-5209", "METHANOGENESIS-PWY", "METH-ACETATE-PWY")
k <- subset(res, sub(":.*", "", pathway) %in% key)[, c("pathway", "contrast", "log2FC", "q", "HD", "ID", "LD")]
k$log2FC <- round(k$log2FC, 2); k$q <- signif(k$q, 2); k$pathway <- substr(k$pathway, 1, 45); print(k, row.names = FALSE)
