# Alpha diversity vs covariates (Fig 3A, Supp Table 2) and by cluster (Fig 4A-B), corrected.
# Fixes: (1) rarefaction on integer ConQuR counts WITHOUT replacement (was: genome-length-normalised pseudo-counts,
# replace=TRUE); Chao1 on those integer counts; (2) global F-test per variable (multi-level factors kept whole, was
# coefficients[2]); (3) adjusted for age and sex; (4) one BH-FDR over all variables (was split by sex stratum).
suppressMessages({library(vegan); library(car); library(ggplot2)})
P <- "/mnt/nas-0/hydra/ubs/shared/projects/microbiome/GCATmb"
core <- readRDS("audit/out/02_core.rds")
cl <- factor(core$cl, labels = c("HD", "ID", "LD"))
x <- readRDS(file.path(P, "1_preprocessing/6_post_kraken/0.2_taxa_corrected_0.rds"))[, rownames(core$clr)]
# collapse GTDB suffix variants as in the phyloseq object (4628 lineages -> species names)
sp <- sub(".*\\|s__", "", rownames(x))
sp <- sub("^([A-Za-z0-9-]+?)_[A-Z]{1,2}_", "\\1_", sp); sp <- sub("^([A-Za-z0-9-]+?)_[A-Z]{1,2}$", "\\1", sp)
cnt <- t(rowsum(x, sp)); storage.mode(cnt) <- "integer"
depth <- rowSums(cnt)
set.seed(2024); rar <- rrarefy(cnt, min(depth))          # without replacement
est <- estimateR(rar)
alpha <- data.frame(Shannon_v6 = diversity(core$otu, "shannon"),   # as published (unrarefied normalised)
  Shannon = diversity(rar, "shannon"), Observed = est["S.obs", ], Chao1 = est["S.chao1", ], row.names = rownames(cnt))
cat("species:", ncol(cnt), " rarefaction depth:", min(depth), " median depth:", median(depth), "\n")
print(round(cor(alpha, method = "spearman"), 3))

## covariates: the same 35 + 8 (women) + 1 (men) variables as 1_diversity_all.Rmd
cov_all <- readRDS(file.path(P, "4_diversity_analysis/covariates_diversity_all.rds"))
mc <- readRDS(file.path(P, "4_diversity_analysis/matrix_of_coefficients.rds"))
cw <- readRDS(file.path(P, "4_diversity_analysis/covariates_diversity_wm.rds"))
cm <- readRDS(file.path(P, "4_diversity_analysis/covariates_diversity_man.rds"))
stopifnot(identical(rownames(cov_all), rownames(core$clr)))
W <- cov_all$Sex == "Female"; M <- cov_all$Sex == "Male"
vars <- data.frame(var = c(mc$variable, names(cw), names(cm)), set = rep(c("all", "women", "men"), c(nrow(mc), ncol(cw), ncol(cm))))
getv <- function(v, set) if (set == "all") cov_all[[v]] else if (set == "women") cw[[v]] else cm[[v]]
fit1 <- function(idx, v, set) {
  sub <- switch(set, all = rep(TRUE, nrow(alpha)), women = W, men = M)
  y <- as.numeric(scale(alpha[[idx]]))[sub]          # per-SD effects
  dd <- data.frame(y = y, Age = cov_all$Age[sub], Sex = cov_all$Sex[sub], z = getv(v, set))
  if (is.character(dd$z)) dd$z <- factor(dd$z)
  f <- if (v %in% c("Age", "Sex")) y ~ Age + Sex else if (set == "all") y ~ z + Age + Sex else y ~ z + Age
  if (v %in% c("Age", "Sex")) names(dd)[names(dd) == v] <- v
  m <- lm(f, dd); a <- Anova(m, type = 2)
  term <- if (v %in% c("Age", "Sex")) v else "z"
  co <- coef(m)[grep(paste0("^", term), names(coef(m)))]
  data.frame(index = idx, variable = v, set = set, df = a[term, "Df"], F = a[term, "F value"], p = a[term, "Pr(>F)"],
             effect = if (length(co) == 1) co else co[which.max(abs(co))], effect_level = sub(paste0("^", term), "", names(co)[which.max(abs(co))]),
             n = nrow(dd), v6_coef2_only = length(co) > 1)
}
res <- do.call(rbind, lapply(c("Shannon_v6", "Shannon", "Observed", "Chao1"), function(i)
  do.call(rbind, lapply(seq_len(nrow(vars)), function(k) fit1(i, vars$var[k], vars$set[k])))))
res$q_index <- ave(res$p, res$index, FUN = function(p) p.adjust(p, "BH"))   # one FDR per index over all 44 variables
## manuscript v6 significance (raw p of coefficient[2], unadjusted model) for comparison
v6 <- data.frame(variable = mc$variable, v6_p_shannon = as.numeric(mc$shannon_coef_pvalue), v6_q_shannon = as.numeric(mc$shannon_pvalue_adj),
                 v6_p_chao = as.numeric(mc$chao_coef_pvalue), v6_q_chao = as.numeric(mc$chao_pvalue_adj))
## by cluster (Fig 4A-B)
kw <- sapply(alpha, function(a) kruskal.test(a ~ cl)$p.value)
med <- sapply(alpha, function(a) tapply(a, cl, median))
saveRDS(list(alpha = alpha, res = res, v6 = v6, kw = kw, med = med, rare_depth = min(depth)), "fixes/out/f04_alpha.rds")
openxlsx::write.xlsx(list(SuppT2_corrected = res, v6_values = v6), "fixes/out/SuppTable2_alpha_corrected.xlsx")
## Fig 3A corrected: per-SD effect, filled when q<0.05
fd <- subset(res, index %in% c("Shannon", "Observed", "Chao1"))
fd$lab <- ifelse(fd$q_index < 0.05, sprintf("%.2f", fd$effect), "")
lim <- max(abs(fd$effect))
fd$variable <- factor(fd$variable, levels = rev(unique(fd$variable)))
g <- ggplot(fd, aes(index, variable, fill = ifelse(q_index < 0.05, effect, NA))) + geom_tile(colour = "white") +
  geom_text(aes(label = lab), size = 2.6) +
  scale_fill_gradient2(low = "#c0392b", mid = "#f6f6f4", high = "#257de0", limits = c(-lim, lim), na.value = "#fbfbfb", name = "effect (SD)") +
  labs(title = "Alpha diversity: age/sex-adjusted effects, FDR<0.05 shown", subtitle = "largest-contrast effect for multi-level factors; global F-test",
       x = NULL, y = NULL) + theme_minimal(base_size = 9) + theme(plot.title = element_text(face = "bold"))
ggsave("fixes/fig/Fig3A_alpha_corrected.png", g, width = 6, height = 9, dpi = 150, bg = "white")
cat("\nFDR<0.05 variables per index:\n"); print(tapply(res$variable[res$q_index < 0.05], res$index[res$q_index < 0.05], paste, collapse = ", "))
cat("\nKruskal-Wallis by cluster:\n"); print(signif(kw, 3)); print(round(med, 2))
