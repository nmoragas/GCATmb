P <- "/mnt/nas-0/hydra/ubs/shared/projects/microbiome/GCATmb/6_clusters/"
suppressMessages({library(phyloseq); library(dplyr)})
r <- readRDS("anc_res.rds")
m <- merge(r$a2$lfc, r$a3$lfc, by="taxon")
cat("ID-LD consistency cor:", cor(m$`Cluster_ajuIntermediate diversity`, m$`Cluster_ajuLow diversity`), "\n")
s1 <- r$a2$diff_abn$taxon[r$a2$diff_abn$`Cluster_ajuIntermediate diversity`]
s2 <- r$a2$diff_abn$taxon[r$a2$diff_abn$`Cluster_ajuHigh diversity`]
cat("ID-LD vs HD-LD identical sets:", identical(sort(s1),sort(s2)), length(intersect(s1,s2)), "\n")
top <- readRDS(paste0(P,"top_genere_ANCOMBC_clasi.rds")); print(top)
top0 <- readRDS(paste0(P,"top_genere_ANCOMBC.rds")); print(top0)
for (f in c("taula_perc_genere_>1%_clu1_vs_2.rds","taula_perc_genere_>1%_clu1_vs_2_high_low.rds")) {x<-readRDS(paste0(P,f)); print(f); print(as.data.frame(x)[order(-x$total_perc),][1:8,])}
x1<-readRDS(paste0(P,"taula_perc_genere_>1%_clu1_vs_2.rds")); x2<-readRDS(paste0(P,"taula_perc_genere_>1%_clu1_vs_2_high_low.rds")); cat("identical old/new 1v2:", isTRUE(all.equal(as.data.frame(x1),as.data.frame(x2))),"\n")
ps <- readRDS(paste0(P,"phylo_cluster.rds"))
sd <- data.frame(sample_data(ps)); cl <- sd$Cluster_aju
dep <- colSums(otu_table(ps)); print(tapply(dep, cl, median))
g <- tax_glom(ps, "Genus"); 
cnt <- as(otu_table(g),"matrix"); rownames(cnt) <- tax_table(g)[,"Genus"]
rel <- sweep(cnt,2,colSums(cnt),"/")
gen <- c("Alistipes","Eubacterium","Mediterraneibacter","Coprococcus","Desulfovibrio","Gemmiger","Parabacteroides","Bacteroides","Blautia","Faecalibacterium","Anaerobutyricum","Roseburia","Agathobacter","Enterocloster","Bifidobacterium","Lachnospira","Ruminococcus","Catenibacterium","Prevotella","Acetatifactor","Segatella","Phocaeicola")
gen <- gen[gen %in% rownames(cnt)]
lv <- c("High diversity","Intermediate diversity","Low diversity")
mc <- sapply(lv, function(l) rowMeans(cnt[gen, cl==l,drop=F]))
mr <- sapply(lv, function(l) rowMeans(rel[gen, cl==l,drop=F]))*100
medr <- sapply(lv, function(l) apply(rel[gen, cl==l,drop=F],1,median))*100
cat("mean counts (heatmap basis) highest cluster:\n"); print(data.frame(meanCount_top=lv[apply(mc,1,which.max)], meanRel_top=lv[apply(mr,1,which.max)], round(mr,2)))
# ANCOMBC species-level summary per genus
tx <- r$a1$lfc$taxon; G <- sapply(strsplit(tx,";"), `[`,5)
f <- function(res, col, sign=1) {d <- res$diff_abn[[col]]; l <- sign*res$lfc[[col]]; data.frame(up=tapply(d & l>0, G, sum), dn=tapply(d & l<0, G, sum), n=tapply(d|!d, G, sum))}
HDvLD <- f(r$a1,"Cluster_ajuLow diversity",-1)   # positive = HD higher
HDvID <- f(r$a1,"Cluster_ajuIntermediate diversity",-1)
IDvLD <- f(r$a2,"Cluster_ajuIntermediate diversity",1) # positive = ID higher
out <- cbind(HDvLD[gen[gen%in%rownames(HDvLD)],], HDvID[gen[gen%in%rownames(HDvLD)],], IDvLD[gen[gen%in%rownames(HDvLD)],])
colnames(out) <- c("HD>LD","HD<LD","n","HD>ID","HD<ID","n2","ID>LD","ID<LD","n3")
print(out[,-c(6,9)])
