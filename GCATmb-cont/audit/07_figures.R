# Figures for the audit report (static PNGs, palette: first 3 validated categorical slots).
suppressPackageStartupMessages({library(ggplot2); library(patchwork)})
dir.create("audit/fig", showWarnings=FALSE)
COL <- c(HD="#257de0", ID="#f47230", LD="#00b894")
th <- theme_minimal(base_size=12) + theme(panel.grid.minor=element_blank(), panel.grid.major=element_line(colour="#ececec", linewidth=.3),
        axis.text=element_text(colour="#666666"), plot.title=element_text(face="bold", size=12))
core <- readRDS("audit/out/02_core.rds"); k3 <- readRDS("audit/out/03_kstab.rds"); s4 <- readRDS("audit/out/04_sens.rds")
lab <- factor(c("HD","ID","LD")[as.integer(core$cl)], levels=c("HD","ID","LD"))
sv <- function(p, f, w=9, h=4.5) ggsave(file.path("audit/fig", f), p, width=w, height=h, dpi=150, bg="white")

## F1 k-selection indices
ks <- k3$ksel
nullsil <- k3$null_tab["gauss_max", "sil"]; nullbss <- k3$null_tab["gauss_max", "bss_tss"]
p1 <- ggplot(ks[ks$k > 1, ], aes(k, sil)) + geom_line(colour="#191919", linewidth=.7) + geom_point(size=2.5) +
  geom_point(data=data.frame(k=3, sil=nullsil), colour="#999999", shape=4, size=3, stroke=1.2) +
  geom_hline(yintercept=.25, linetype=2, colour="#999999") + annotate("text", x=6.5, y=.235, label="0.25 = weak-structure threshold", size=3.2, colour="#666666") +
  scale_y_continuous(limits=c(0, .27)) + labs(title="Average silhouette (higher = better)", x="k", y=NULL) + th
p2 <- ggplot(ks[ks$k > 1, ], aes(k, CH)) + geom_line(linewidth=.7) + geom_point(size=2.5) + labs(title="Calinski-Harabasz", x="k", y=NULL) + th
p3 <- ggplot(ks, aes(k, gap)) + geom_line(linewidth=.7) + geom_point(size=2.5) + geom_errorbar(aes(ymin=gap-gap_se, ymax=gap+gap_se), width=.15) +
  labs(title="Gap statistic (B=30)", x="k", y=NULL) + th
p4 <- ggplot(ks, aes(k, wss/1e6)) + geom_line(linewidth=.7) + geom_point(size=2.5) + labs(title="Elbow: total within SS (x10^6)", x="k", y=NULL) + th
sv((p4 | p1) / (p2 | p3), "f1_ksel.png", 10, 7)

## F2 observed vs null
nd <- rbind(data.frame(model="Gaussian, same covariance", k3$nullG), data.frame(model="Independent PC permutation", k3$nullP))
ob <- k3$null_tab["observed", ]
q1 <- ggplot(nd, aes(bss_tss, fill=model)) + geom_histogram(bins=25, alpha=.7, position="identity", colour="white") +
  geom_vline(xintercept=ob["bss_tss"], linewidth=1, colour="#191919") + annotate("text", x=ob["bss_tss"], y=Inf, vjust=1.5, hjust=1.05, label="GCATmb", size=3.5) +
  scale_fill_manual(values=c("#999999", "#cfcfcf")) + labs(title="Between/total SS, k=3", x=NULL, y="null datasets", fill=NULL) + th + theme(legend.position="bottom")
q2 <- ggplot(nd, aes(sil, fill=model)) + geom_histogram(bins=25, alpha=.7, position="identity", colour="white") +
  geom_vline(xintercept=ob["sil"], linewidth=1, colour="#191919") + annotate("text", x=ob["sil"], y=Inf, vjust=1.5, hjust=1.05, label="GCATmb", size=3.5) +
  scale_fill_manual(values=c("#999999", "#cfcfcf")) + labs(title="Average silhouette, k=3", x=NULL, y=NULL, fill=NULL) + th + theme(legend.position="bottom")
sv(q1 + q2 + plot_layout(guides="collect") & theme(legend.position="bottom"), "f2_null.png", 10, 4.5)

## F3 bootstrap stability
nb3 <- readRDS("audit/out/03b_nullstab.rds")$agg  # null-data stability control
bd <- do.call(rbind, lapply(names(k3$boot), function(nm) data.frame(k=sub("k", "", nm), ari=k3$boot[[nm]]$ari)))
r1 <- ggplot(bd, aes(k, ari)) + geom_boxplot(width=.5, outlier.size=.8, fill="#f2f2f2") + geom_hline(yintercept=c(.65, .8), linetype=2, colour="#999999") +
  geom_point(data=transform(nb3, k=as.character(k)), aes(k, boot_ari_median), colour="#999999", shape=4, size=3.5, stroke=1.3) +
  labs(title="Bootstrap ARI (x = null)", x="k", y="ARI") + th
jd <- data.frame(cluster=factor(c("HD","ID","LD"), levels=c("HD","ID","LD")), jac=colMeans(k3$boot$k3$jac))
r2 <- ggplot(jd, aes(cluster, jac, fill=cluster)) + geom_col(width=.6) + geom_hline(yintercept=c(.6, .75), linetype=2, colour="#999999") +
  geom_text(aes(label=sprintf("%.2f", jac)), vjust=-.4, size=3.5) + scale_fill_manual(values=COL, guide="none") + scale_y_continuous(limits=c(0,1)) +
  labs(title="Mean bootstrap Jaccard (k=3)", x=NULL, y=NULL) + th
r3 <- ggplot(k3$pstab, aes(k, prediction_strength)) + geom_line(linewidth=.7) + geom_point(size=2.5) +
  geom_line(data=nb3, aes(k, pred_strength), colour="#999999", linetype=3) + geom_point(data=nb3, aes(k, pred_strength), colour="#999999", shape=4, size=3, stroke=1.2) + geom_hline(yintercept=.8, linetype=2, colour="#999999") +
  scale_y_continuous(limits=c(0,1)) + labs(title="Prediction strength (grey = null)", x="k", y=NULL) + th
sv(r1 + r2 + r3, "f3_stability.png", 12, 4.2)

## F4 PCA geometry: clusters, per-sample stability, silhouette
pc <- data.frame(k3$pc$x[, 1:2], cl=lab, stab=k3$stab, sil=k3$sil3)
ve <- round(100*k3$pc$sdev[1:2]^2/sum(k3$pc$sdev^2), 1)
g1 <- ggplot(pc, aes(PC1, PC2, colour=cl)) + geom_point(size=1.3, alpha=.75) + scale_colour_manual(values=COL, name=NULL) +
  labs(title="Published clusters on PC1/PC2", x=paste0("PC1 (", ve[1], "%)"), y=paste0("PC2 (", ve[2], "%)")) + th + theme(legend.position="bottom")
g2 <- ggplot(pc[order(-pc$stab), ], aes(PC1, PC2, colour=stab)) + geom_point(size=1.3) + scale_colour_gradient(low="#e8e8e8", high="#191919", breaks=c(.5,.75,1), name="bootstrap\nstability") +
  labs(title="Per-sample assignment stability", x=paste0("PC1 (", ve[1], "%)"), y=NULL) + th + theme(legend.position="bottom")
g3 <- ggplot(pc, aes(sil, fill=cl)) + geom_histogram(bins=40, colour="white", linewidth=.2) + facet_wrap(~cl, ncol=1) + geom_vline(xintercept=0, linetype=2) +
  scale_fill_manual(values=COL, guide="none") + labs(title="Silhouette width per sample", x="silhouette", y=NULL) + th
sv(g1 + g2 + g3 + plot_layout(widths=c(1, 1, .8)), "f4_geometry.png", 13, 5)

## F5 sensitivity ARI
sn <- data.frame(analysis=names(s4$out), ari=sapply(s4$out, `[[`, "ari"))
sn <- sn[!grepl("seed [2-5]", sn$analysis), ]; sn$analysis[sn$analysis == "kmeans seed 1"] <- "kmeans, other seeds (1-5)"
nb <- readRDS("audit/out/04b_noBEC.rds"); sn <- rbind(sn, data.frame(analysis="no batch correction (ConQuR)", ari=nb$ari))
if (file.exists("audit/out/05_dmm.rds")) { dm <- readRDS("audit/out/05_dmm.rds"); sn <- rbind(sn, data.frame(analysis=c("DMM k=3", paste0("DMM best (k=", dm$best, ")")), ari=c(dm$ari[3], dm$ari[dm$best]))) }
sn$group <- ifelse(sn$ari >= .8, "agrees (ARI >= 0.8)", ifelse(sn$ari >= .5, "partial (0.5-0.8)", "different (< 0.5)"))
sn$analysis <- factor(sn$analysis, levels=sn$analysis[order(sn$ari)])
s1 <- ggplot(sn, aes(ari, analysis, fill=group)) + geom_col(width=.65) + geom_text(aes(label=sprintf("%.2f", ari)), hjust=-.15, size=3.3) +
  scale_fill_manual(values=c("agrees (ARI >= 0.8)"="#191919", "partial (0.5-0.8)"="#8c8c8c", "different (< 0.5)"="#cfcfcf"), name=NULL) +
  scale_x_continuous(limits=c(0, 1.1), breaks=seq(0, 1, .25)) + labs(title="Agreement with the published 3-cluster partition (adjusted Rand index)", x="ARI", y=NULL) + th + theme(legend.position="bottom")
sv(s1, "f5_sensitivity.png", 9, 6)

## F6 what the clusters encode
d <- s4$drv; d$cl <- factor(as.character(d$cl), levels=c("HD","ID","LD"))
t1 <- ggplot(d, aes(PB, shannon, colour=cl)) + geom_point(size=1.2, alpha=.7) + scale_colour_manual(values=COL, name=NULL) +
  labs(title=sprintf("Shannon x Prevotella/Bacteroides predicts %.0f%% of labels", 100*s4$acc2), x="log10 (Prevotella / Bacteroides+Phocaeicola)", y="Shannon (unrarefied)") + th + theme(legend.position="bottom")
sv(t1, "f6_drivers.png", 6.5, 5)

## F7 DMM
if (file.exists("audit/out/05_dmm.rds")) {
  fs <- dm$fitstat
  u1 <- ggplot(fs, aes(k, laplace)) + geom_line(linewidth=.7) + geom_point(size=2.5) + labs(title="DMM model fit (Laplace, lower = better)", x="k components", y=NULL) + th
  sv(u1, "f7_dmm.png", 6, 4)
}
cat("figures done\n")
