P <- "/mnt/nas-0/hydra/ubs/shared/projects/microbiome/GCATmb/6_clusters/"
library(openxlsx)
r <- readRDS("anc_res.rds"); print(colnames(r$a1$lfc))
for (f in c("figures/sp_diff_ANCOM_cluster_C1_high_diversity_res.xlsx","figures/sp_diff_ANCOM_cluster_C2_low_diversity_res.xlsx","figures/sp_diff_ANCOM_cluster_C3_intermediate_intensity_res.xlsx")) {
 x <- read.xlsx(paste0(P,f)); cat("\n",f, nrow(x),"\n"); print(colnames(x))
 for (g in c("Bacteroides","Blautia","Faecalibacterium","Prevotella","Alistipes")) {y<-x[x$Genus==g,]; cat(g, ":", nrow(y), "\n"); print(table(y[,grep("^group",colnames(x))[1]])); print(table(y[,grep("^group",colnames(x))[2]]))}
}
x <- read.xlsx(paste0(P,"figures/sp_diff_ANCOM_cluster_C1_high_diversity_res.xlsx"))
t1 <- x$taxon[1]; cat(t1,"\n"); print(x[1,c("clu1_vs2_lfc_aj","clu1_vs3_lfc_aj","group_vs2","group_vs3")]); print(r$a1$lfc[r$a1$lfc$taxon==t1,])
