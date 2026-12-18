library(readxl)
f <- "/mnt/nas-0/hydra/ubs/shared/projects/microbiome/GCATmb/article/1_descriptive/Tables_GCATmb_v6.xlsx"
s <- excel_sheets(f); print(s)
for (sh in s) { x <- suppressMessages(read_excel(f, sh, col_names=FALSE)); cat("\n=== ", sh, dim(x), "\n"); print(as.data.frame(head(x, 6))[,1:min(10,ncol(x))]) }
