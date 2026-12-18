suppressMessages(library(phyloseq))
P <- "/mnt/nas-0/hydra/ubs/shared/projects/microbiome/GCATmb/6_clusters/"
ps <- readRDS(paste0(P,"phylo_cluster.rds"))
x <- as.data.frame(otu_table(ps)); rn <- paste0("s__", sapply(strsplit(rownames(x), ";"), function(z) tail(z,1)))
ren <- c(s__Lancefieldella_parvula="s__Atopobium_parvulum", s__Enterocloster_asparagiformis="s__Clostridium_asparagiforme", s__Enterocloster_bolteae="s__Clostridium_bolteae", s__Enterocloster_citroniae="s__Clostridium_citroniae", s__Enterocloster_clostridioformis="s__Clostridium_clostridioforme", s__Hungatella_A_hathewayi_A="s__Clostridium_hathewayi", s__Erysipelatoclostridium_ramosum="s__Clostridium_ramosum", s__Ligilactobacillus_salivarius="s__Lactobacillus_salivarius", s__Ruminococcus_B_gnavus="s__Ruminococcus_gnavus", s__Bulleidia_moorei="s__Solobacterium_moorei", s__Streptococcus_infantis_I="s__Streptococcus_infantis", s__Streptococcus_sanguinis_H="s__Streptococcus_sanguinis")
rn2 <- ifelse(rn %in% names(ren), ren[rn], rn)
MH <- readLines(paste0(P,"MH_species.txt")); MN <- readLines(paste0(P,"MN_species.txt"))
cat("MH matched:", sum(MH %in% rn2), " MN matched:", sum(MN %in% rn2), "\n"); cat("MN missing:", MN[!MN %in% rn2], sep="\n ")
cat("dup names:", sum(duplicated(rn2)), "\n")
# sample-level prevalence of matched MH/MN
rel <- sweep(as.matrix(x),2,colSums(x),"/"); rel[rel<1e-5] <- 0
RMH <- colSums(rel[rn2 %in% MH,]>0); RMN <- colSums(rel[rn2 %in% MN,]>0)
cat("R_MH dist:"); print(table(RMH)); cat("R_MN summary:"); print(summary(RMN))
# GMHI recompute & compare + with Hungatella added
gm <- function(rn2){ a <- function(v) -sum(log(v[v>0])*v[v>0]); mh <- rel[rn2 %in% MH,]; mn <- rel[rn2 %in% MN,]
 log10(((colSums(mh>0)/7)*apply(mh,2,a)+1e-5)/((colSums(mn>0)/31)*apply(mn,2,a)+1e-5))}
g0 <- gm(rn2); g <- readRDS(paste0(P,"GMHI_score_inGCAT.rds")); cat("max diff vs saved:", max(abs(g0-g$GMHI)), identical(names(g0), rownames(g)), "\n")
rn3 <- rn2; rn3[rn3=="s__Hungatella_hathewayi"] <- "s__Clostridium_hathewayi"
for (s in c("s__Streptococcus_mitis","s__Streptococcus_oralis")) rn3[rn3==s] <- "s__Streptococcus_mitis_oralis_pneumoniae"
g1 <- gm(rn3); cat("cor with corrected matching:", cor(g0,g1), " mean abs diff:", mean(abs(g0-g1)), "\n")
d <- readRDS(paste0(P,"data_sample_cluster.rds")); print(tapply(g1, d$Cluster_aju, mean))
