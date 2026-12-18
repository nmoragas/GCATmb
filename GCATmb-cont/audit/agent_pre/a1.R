D <- "/mnt/nas-0/hydra/ubs/shared/projects/microbiome/GCATmb/4_diversity_analysis/"
for (f in c("result_beta_R2_BEC_sp.rds","result_beta_R2_BEC_sp_comuns2.rds","result_beta_R2_sp_wm.rds","result_beta_R2_sp_man.rds","matrix_of_coefficients.rds","matrix_of_coefficients_wm.rds","matrix_of_coefficients_man.rds")) {
  cat("=====", f, "\n"); x <- readRDS(paste0(D,f)); print(x)
}
nm <- c("Probiotic","Psoriasis","Heart attack","Autoimmune diseases","Prebiotic","Arthritis","Asthma","Cardiovascular disease","Physical activity / week","Stroke","Angina","CRC" ,"Hypercholesterolemia","Rinitis","Cancer","Sedentary occupation","IBD","Ethnicity","Respiratory diseases","Helicobacter","Exposome urbanization","Diabetes","EPOC","Adenoma / polyps","Studies", "HTA","Alcohol consumption","Age","Sex","Digestive disease","BMI","Antibiotics","Smoking habit","Diet score", "Medication", "Age at menarche","Breast other","Breast cyst","Oral contraceptive","Hormone replacement therapy"  , "Fibroadenoma","BC","Breast disease","PC"  )
m <- readRDS(paste0(D,"result_beta_R2_BEC_sp.rds"))
print(data.frame(var=m$Variable, label=nm, R2=round(m$R2,5), p=m$p_values, padj=m$p_adj_FDR))
cat("n padj<=0.05:", sum(m$p_adj_FDR<=0.05), " n p<0.05:", sum(m$p_values<0.05), "\n")
