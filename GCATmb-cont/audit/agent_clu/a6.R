library(openxlsx); P <- "/mnt/nas-0/hydra/ubs/shared/projects/microbiome/GCATmb/6_clusters/"
r <- readRDS("anc_res.rds"); L <- r$a1$lfc
for (f in c("sp_diff_ANCOM_cluster_C1_high_diversity_res.xlsx","figures/sp_diff_ANCOM_cluster_C1_high_diversity_res.xlsx")) {
x <- read.xlsx(paste0(P,f)); m <- merge(x[,c("taxon","clu1_vs2_lfc_aj")], L, by="taxon")
cat(f, "cor with Low col:", cor(m$clu1_vs2_lfc_aj, m$`Cluster_ajuLow diversity`), " with Int col:", cor(m$clu1_vs2_lfc_aj, m$`Cluster_ajuIntermediate diversity`), "\n")}
old <- readRDS(paste0(P,"2_ANCOMBC_adj_ref_1.rds")); print(colnames(old$res$lfc))
