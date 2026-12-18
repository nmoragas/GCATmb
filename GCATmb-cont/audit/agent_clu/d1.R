P <- "/mnt/nas-0/hydra/ubs/shared/projects/microbiome/GCATmb/7_humann3_functionality/4_analisis_diferencial_MetaCyc/"
r1 <- readRDS(paste0(P,"ancom_res_ref_1_norm_concat.rds")); r2 <- readRDS(paste0(P,"ancom_res_ref_2_norm_concat.rds"))
print(colnames(r1$res$lfc)); print(colnames(r2$res$lfc)); cat("n features", nrow(r1$res$lfc), "\n")
cnt <- function(r, col) { d <- r$res$diff_abn[[col]]; l <- r$res$lfc[[col]]; ok <- !r$res$lfc$taxon %in% c("UNINTEGRATED","UNMAPPED"); c(otherHigher=sum(d & l>0 & ok), refHigher=sum(d & l<0 & ok)) }
cat("ref HD, ID-HD:"); print(cnt(r1,"Cluster_ajuIntermediate diversity"))
cat("ref HD, LD-HD:"); print(cnt(r1,"Cluster_ajuLow diversity"))
cat("ref LD, ID-LD:"); print(cnt(r2,"Cluster_ajuIntermediate diversity"))
cat("ref LD, HD-LD:"); print(cnt(r2,"Cluster_ajuHigh diversity"))
print(sum(r1$res$lfc$taxon %in% c("UNINTEGRATED","UNMAPPED"))); print(head(r1$res$lfc$taxon,3))
x <- readRDS(paste0(P,"df_func_sig_extra_norm_concat.rds")); print(table(x$comparison, sign(x$lfc)))
