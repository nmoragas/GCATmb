# Sensitivity of the 3-cluster solution to analytic choices; agreement with published labels by ARI.
suppressPackageStartupMessages({library(phyloseq); library(zCompositions); library(cluster); library(mclust); library(vegan); library(parallel)})
set.seed(2026)
P <- "/mnt/nas-0/hydra/ubs/shared/projects/microbiome/GCATmb"
core <- readRDS("audit/out/02_core.rds")
X <- core$res; sd <- core$sd; cl0 <- as.integer(core$cl); otu <- core$otu
km3 <- function(x, k=3) kmeans(x, k, nstart=25, iter.max=100)$cluster
clr_pipe <- function(cnt, prev=0.05, thr=0.001, adjust=TRUE) {
  rel <- cnt/rowSums(cnt); keep <- colSums(rel > thr) >= ceiling(nrow(cnt)*prev)
  z <- as.matrix(cmultRepl(cnt[, keep], output="p-counts", method="SQ", z.warning=0.99, suppress.print=TRUE))
  c <- log(z) - rowMeans(log(z))
  if (adjust) c <- residuals(lm(c ~ sd$Age + sd$Sex))
  attr(c, "ntaxa") <- sum(keep); c
}
ari <- function(l) adjustedRandIndex(cl0, l)
out <- list(); add <- function(nm, lab, note="") { out[[nm]] <<- list(lab=lab, ari=ari(lab), note=note); cat(sprintf("%-38s ARI=%.3f %s\n", nm, ari(lab), note)) }

## a. kmeans restarts / seeds (local optima)
for (s in 1:5) { set.seed(s); add(paste0("kmeans seed ", s), km3(X)) }
## b. no age/sex adjustment
add("CLR unadjusted", km3(core$clr))
## c. filters
add("filter prev 10%", km3(clr_pipe(otu, prev=.10)))
add("filter prev 1%, thr 0.01%", km3(f <- clr_pipe(otu, prev=.01, thr=1e-4)), paste("ntaxa", attr(f, "ntaxa")))
add("filter prev 25%", km3(f <- clr_pipe(otu, prev=.25)), paste("ntaxa", attr(f, "ntaxa")))
## d. genus level
tt <- as.data.frame(tax_table(readRDS(file.path(P, "1_preprocessing/6_post_kraken/GCAT_phyloseqobject_BEC_net.rds"))))
gen <- t(rowsum(t(otu), tt$Genus[match(colnames(otu), tt$Species)]))
add("genus level CLR", km3(f <- clr_pipe(gen)), paste("ngenera", attr(f, "ntaxa")))
## e. no batch correction (raw genome-normalised phyloseq)
psr <- readRDS(file.path(P, "1_preprocessing/6_post_kraken/GCAT_phyloseqobject.rds"))
or <- t(as(otu_table(psr), "matrix")); if (!taxa_are_rows(psr)) or <- t(or)
if (nrow(or) != nrow(otu)) or <- as(otu_table(psr), "matrix")
colnames(or) <- sub(".*;", "", colnames(or))
cat("no-BEC dims", dim(or), " samples matched:", sum(rownames(otu) %in% rownames(or)), "\n")
if (all(rownames(otu) %in% rownames(or))) { or <- or[rownames(otu), ]; or <- or[, colSums(or) > 0]; add("no batch correction", km3(clr_pipe(or))) }
## f. other algorithms on same residuals
D <- dist(X)
add("PAM Aitchison", pam(D, 3, diss=TRUE)$clustering)
add("Ward hierarchical", cutree(hclust(D, "ward.D2"), 3))
add("average-linkage hierarchical", cutree(hclust(D, "average"), 3), "")
pcs <- prcomp(X)$x
add("kmeans top 10 PCs", km3(pcs[, 1:10]))
g <- Mclust(pcs[, 1:10], G=1:8, verbose=FALSE)
cat("Mclust BIC best on 10 PCs: G =", g$G, " model", g$modelName, "\n")
add("GMM (Mclust) 3 comp, 10 PCs", Mclust(pcs[, 1:10], G=3, verbose=FALSE)$classification)
## g. classical enterotyping: PAM on Bray-Curtis of relative abundances at genus level (Arumugam-style)
relg <- gen/rowSums(gen)
bc <- vegdist(relg, "bray")
pamsil <- sapply(2:6, function(k) pam(bc, k, diss=TRUE)$silinfo$avg.width)
cat("genus Bray-Curtis PAM silhouette k=2..6:", round(pamsil, 3), "\n")
add("PAM Bray-Curtis genus k=3", pam(bc, 3, diss=TRUE)$clustering)
add("PAM Bray-Curtis genus k=2", pam(bc, 2, diss=TRUE)$clustering, "(k=2)")

## h. technical covariates: batch and depth
ids1 <- read.table(file.path(P, "1_preprocessing/1r_enviament_2024_02_19/primer_enviement_mostres_seq_ID.txt"))$V1
ids1 <- gsub("[BC]", "", ids1)
ids2 <- read.table(file.path(P, "1_preprocessing/2n_enviament_2024-04-15/segon_enviement_mostres_seq_ID.txt"))$V2
batch <- ifelse(rownames(X) %in% ids1, "run1", ifelse(rownames(X) %in% ids2, "run2", NA))
dep <- read.delim(file.path(P, "1_preprocessing/count_reads/raw_depth_results/per_sample_depth.tsv"))
dep$id <- gsub("[BC]$", "", dep$sample)
rp <- dep$read_pairs[match(rownames(X), dep$id)]
techn <- list(batch_table=table(cluster=cl0, batch=batch, useNA="ifany"),
  batch_chisq=chisq.test(table(cl0, batch)),
  depth_kw=kruskal.test(rp ~ cl0), depth_med=tapply(rp, cl0, median),
  normsum_kw=kruskal.test(rowSums(otu) ~ cl0), normsum_med=tapply(rowSums(otu), cl0, median))
print(techn)

## i. what drives the clusters: diversity & Prevotella/Bacteroides axes
relsp <- otu/rowSums(otu)
shan <- diversity(otu, "shannon")
lg <- log10(relg + 1e-6)
prev <- grepl("^Prevotella|^Segatella", colnames(relg)); bact <- colnames(relg) %in% c("Bacteroides", "Phocaeicola")
cat("Prevotella-like genera:", colnames(relg)[prev], "\n")
drv <- data.frame(cl=factor(cl0, labels=c("HD","ID","LD")), shannon=shan,
                  PB=log10(rowSums(relg[, prev, drop=FALSE]) + 1e-5) - log10(rowSums(relg[, bact, drop=FALSE]) + 1e-5),
                  pc1=pcs[, 1], pc2=pcs[, 2])
mn <- nnet::multinom(cl ~ shannon + PB, data=drv, trace=FALSE)
acc2 <- mean(predict(mn) == drv$cl)
cat("accuracy predicting cluster from Shannon + log(Prevotella/Bacteroides):", round(acc2, 3), "\n")
print(aggregate(cbind(shannon, PB) ~ cl, drv, median))
saveRDS(list(out=out, techn=techn, drv=drv, acc2=acc2, pamsil=pamsil, mclustG=g$G, mclustBIC=g$BIC, batch=batch, rp=rp),
        "audit/out/04_sens.rds")
