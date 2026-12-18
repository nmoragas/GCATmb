library(readxl)
f <- "/mnt/nas-0/hydra/ubs/shared/projects/microbiome/GCATmb/article/1_descriptive/Tables_GCATmb_v6.xlsx"
r <- readRDS("anc_res.rds")
x <- as.data.frame(read_excel(f, "Supplementary Table 4", skip=2)); print(colnames(x)); print(tail(x,3)[,1:3])
t1 <- x$taxon[1]; print(r$a1$lfc[r$a1$lfc$taxon==t1,]); print(x[1,c("clu1_vs2_lfc_aj","clu1_vs3_lfc_aj", grep("group",colnames(x),value=T))])
print(table(x$group_vs2, x$group_vs3))
b <- x[grepl("Bacteroides;Bacteroides_",x$taxon),]; print(head(b[,c("sp","clu1_vs2_lfc_aj","clu1_vs3_lfc_aj","group_vs2","group_vs3")],4))
y <- as.data.frame(read_excel(f, "Supplementary Table 5", skip=2)); b <- y[grepl(";Bacteroides;",y$taxon),]; print(head(b[,c("sp","clu2_vs3_lfc_aj","clu2_vs1_lfc_aj",grep("group",colnames(y),value=T))],4))
