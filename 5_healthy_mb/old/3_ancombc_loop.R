setwd("/mnt/hydra/ubs/shared/projects/microbiome/GCATmb/5_healthy_mb")

# if (!require("BiocManager", quietly = TRUE))
#   install.packages("BiocManager")
# 
# BiocManager::install("ANCOMBC")



library(phyloseq)
library(ANCOMBC)



#FAMILY
phyloseq_item <- readRDS("3_phyloseq_item_zeroabun.rds")
covaravle_sel <- readRDS("3_covaravle_sel.rds")

out_list <- list()



df <- covaravle_sel[,c(4:22)]


for (i in colnames(df)) { 
  
  formula <- paste0(i," + Sex + antibiotic")
  
  print(paste0("Inici de", i))
  
  out_list[[i]]  <- ancombc(
    phyloseq = phyloseq_item, 
    formula = formula, 
    p_adj_method = "fdr", 
    #tax_level = T,
    #prv_cut = 0, # no filtering necessari
    lib_cut = 0, 
    #group = i,   
    struc_zero = F, 
    neg_lb = TRUE, 
    tol = 1e-5, 
    max_iter = 100, 
    conserve = TRUE, 
    alpha = 0.05, 
    global = F
  )
  
  
saveRDS(out_list, "3_out_list_loop_0.rds") 

print(paste0("S'ha guardat", i))
}


saveRDS(out_list, "3_out_list_loop_0.rds")