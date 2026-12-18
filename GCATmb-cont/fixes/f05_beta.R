# Beta diversity vs covariates (Fig 3B, Supp Table 3), corrected.
# Fixes: (1) list significant variables by FDR (text used raw p); (2) PERMANOVA additionally adjusted for age and sex
# (marginal test of each variable), one BH-FDR over all variables; (3) distance is Aitchison (CLR Euclidean), not Bray-Curtis.
suppressMessages({library(vegan); library(ggplot2)})
P <- "/mnt/nas-0/hydra/ubs/shared/projects/microbiome/GCATmb/4_diversity_analysis"
clr <- readRDS(file.path(P, "0_data_transformation/clr_species_BEC.rds"))
cv <- readRDS(file.path(P, "covariates3.rds"))
v6 <- readRDS(file.path(P, "result_beta_R2_BEC_sp.rds"))
stopifnot(identical(rownames(clr), rownames(cv)))
# sex-specific variables are not in covariates3: tested within the relevant sex only (v6 tested them on everyone)
cw <- readRDS(file.path(P, "covariates_diversity_wm.rds")); cm <- readRDS(file.path(P, "covariates_diversity_man.rds"))
for (v in names(cw)) cv[[v]] <- cw[[v]][match(rownames(cv), rownames(cw))]
for (v in names(cm)) cv[[v]] <- cm[[v]][match(rownames(cv), rownames(cm))]
sexspec <- c(names(cw), names(cm))
cat("clr:", dim(clr), " covariates:", dim(cv), "\n")
D <- dist(clr)
age <- cv$Age; sex <- cv$Sex
nc <- as.integer(Sys.getenv("SLURM_CPUS_PER_TASK", "4"))
set.seed(1)
res <- do.call(rbind, lapply(v6$Variable, function(v) {
  z <- cv[[v]]; ok <- !is.na(z)
  dd <- data.frame(z = z, Age = age, Sex = sex)[ok, ]
  Dk <- as.dist(as.matrix(D)[ok, ok])
  f <- if (v %in% c("Age", "Sex")) as.formula(paste("Dk ~", v)) else if (v %in% sexspec) Dk ~ Age + z else Dk ~ Age + Sex + z
  if (v %in% c("Age", "Sex")) dd <- data.frame(Age = age, Sex = sex)[ok, ]
  a <- adonis2(f, data = dd, by = if (v %in% c("Age", "Sex")) "terms" else "margin", permutations = 999, parallel = nc)
  r <- if (v %in% c("Age", "Sex")) v else "z"
  data.frame(Variable = v, n = sum(ok), R2_adj = a[r, "R2"], p_adj_model = a[r, "Pr(>F)"])
}))
res$q_adj_model <- p.adjust(res$p_adj_model, "BH")
out <- merge(v6, res, by = "Variable", sort = FALSE)
out <- out[order(-out$R2), ]
saveRDS(out, "fixes/out/f05_beta.rds")
openxlsx::write.xlsx(out, "fixes/out/SuppTable3_beta_corrected.xlsx")
out$Variable <- factor(out$Variable, levels = rev(out$Variable))
out$sig <- ifelse(out$q_adj_model < 0.05, "FDR<0.05 (age/sex-adjusted)", "not significant")
g <- ggplot(out, aes(100 * R2, Variable, fill = sig)) + geom_col(width = .7) +
  scale_fill_manual(values = c("FDR<0.05 (age/sex-adjusted)" = "#257de0", "not significant" = "#cfcfcf"), name = NULL) +
  labs(title = "Variance in species composition explained (PERMANOVA, Aitchison distance)", x = "R² (%)", y = NULL) +
  theme_minimal(base_size = 9) + theme(legend.position = "bottom", plot.title = element_text(face = "bold"))
ggsave("fixes/fig/Fig3B_beta_corrected.png", g, width = 7, height = 8, dpi = 150, bg = "white")
cat("v6 raw p<0.05:", sum(v6$p_values < 0.05), " v6 FDR<0.05:", sum(v6$p_adj_FDR < 0.05), " adjusted-model FDR<0.05:", sum(res$q_adj_model < 0.05), "\n")
print(out[, c("Variable", "R2", "p_values", "p_adj_FDR", "R2_adj", "p_adj_model", "q_adj_model")], row.names = FALSE)
