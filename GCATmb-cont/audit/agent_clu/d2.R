P <- "/mnt/nas-0/hydra/ubs/shared/projects/microbiome/GCATmb/7_humann3_functionality/4_analisis_diferencial_MetaCyc/"
r1 <- readRDS(paste0(P,"ancom_res_ref_1_norm_concat.rds"))$res; r2 <- readRDS(paste0(P,"ancom_res_ref_2_norm_concat.rds"))$res
id <- sub(":.*","",r1$lfc$taxon)
ids <- c("PWY-1269","PWY-622","PWY-6807","PWY-5005","PWY-5121","PWY-6147","PWY-6859","PWY-7392","PYRIDOXSYN-PWY","GLUCOSE1PMETAB-PWY","P562-PWY","ORNDEG-PWY","PWY66-389","PWY4FS-7","PWY4FS-8","PWY-5209","PWY-5198","RIBOSYN2-PWY","PWY-6165","PWY-6349","METHANOGENESIS-PWY")
f <- function(x) ifelse(x, "*", "")
o <- data.frame(id=id, ID_HD=round(r1$lfc$`Cluster_ajuIntermediate diversity`,2), s1=f(r1$diff_abn$`Cluster_ajuIntermediate diversity`),
 LD_HD=round(r1$lfc$`Cluster_ajuLow diversity`,2), s2=f(r1$diff_abn$`Cluster_ajuLow diversity`),
 ID_LD=round(r2$lfc$`Cluster_ajuIntermediate diversity`,2), s3=f(r2$diff_abn$`Cluster_ajuIntermediate diversity`))
o <- o[o$id %in% ids,]; o$highest <- apply(cbind(HD=0, ID=o$ID_HD, LD=o$LD_HD),1,function(v) c("HD","ID","LD")[which.max(v)]); print(o, row.names=F)
cat(identical(r1$lfc$taxon, r2$lfc$taxon),"\n")
