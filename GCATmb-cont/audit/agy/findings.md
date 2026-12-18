# GCATmb Independent Code, Data & Cluster Robustness Audit — Key Findings

## 1. Critical Pipeline & Reporting Bugs Confirmed
1. **ANCOM-BC Species Enriched/Depleted Inversion (`6_clusters/1_clusters.Rmd`, L1334–1415)**:
   - `ancombc()` computes `lfc = non_ref - ref`, so `lfc > 0` means *depleted* in the reference cluster. Code labeled `lfc > 0` as `"Enriched"` in the reference cluster across all three Supplementary Tables 4–6 (e.g., *Ruminococcus gnavus* [HD 0.016% vs LD 0.116%, lfc=+2.09] and *Enterocloster bolteae* [HD 0.026% vs LD 0.131%, lfc=+1.88] labeled "Enriched" in High Diversity; *Akkermansia muciniphila* [HD 1.22% vs ID 0.35%, lfc=+2.63] labeled "Enriched" in ID).
2. **HUMAnN3 MetaCyc Double-Counting, C2/C3 Swap & Double-Scaling (`7_humann3_functionality/4_analisis_diferencial_MetaCyc/4_analisis_diferencial_humann_concat.Rmd`)**:
   - L112–137 sums HUMAnN3's `unstrat` rows with `strat_collapsed` rows, double-counting every stratified species contribution (verified on `PWY-1269` sample 1: raw unstrat = 70.53, strat sum = 15.18, saved = 85.71).
   - L184–366 swaps "Cluster 2" between `res` (col 3 = ID, col 4 = LD) and `res2_3` (ref = LD, col 4 = ID). Manuscript L238 misattributes ID-enriched `PWY-1269` (ID−HD=+0.529, ID−LD=+0.277) and `PWY-6147` (ID−HD=+0.514, ID−LD=+0.151) to LD, calls `PWY-622` (starch biosynthesis) "starch degradation", and classifies biotin (`PWY-5005`) and folate (`PWY-6147`) as isoprenoids.
   - L1335 applies `pheatmap(..., scale="column")` on already row-z-scored values.
3. **Alpha-Diversity `lm()` Factor-Level Truncation (`4_diversity_analysis/1_diversity_all.Rmd`, L254–259)**:
   - Extracts only `coefficients[2]` from `lm(shannon ~ var)`, dropping level 3 of multi-level factors. Causes `med_category` to report `p = 0.977` (Non-antibiotic vs No med only), hiding Antibiotics (true global ANOVA `p = 2.24e-10`). Also unadjusted for Age/Sex and applies BH FDR separately to 35 / 8 / 1 tests.
4. **LDA Variance Explained Bug (`6_clusters/2_feature_importance.Rmd`, L2888–2891)**:
   - Reports Varimax-rotated total score variance (`51.3% / 48.7%`) as "between-group variance explained"; true between-group variance (`svd^2`) is **90.4% / 9.6%**. LOO-CV accuracy = 44.7% (vs 39.4% majority baseline); multinomial McFadden R² = 3.84%.
5. **Circular Inference / Double-Dipping (`6_clusters/1_clusters.Rmd`)**:
   - PERMANOVA (`adonis2`, Fig 4C) and ANCOM-BC run on the exact same species matrix used by k-means.
6. **Genome-Length Fractional Floats & Unnormalized Heatmap**:
   - Genome-length normalization produces non-integer floats passed into `rarefy_even_depth()`, `fossil::chao1()`, `cmultRepl(..., method="SQ")`, and `ancombc()`. Figure 4D averages unnormalized genome-length counts (`50k–350k`) instead of relative abundances, reversing *Mediterraneibacter* ordering (true rel. abund.: LD 0.63% > HD 0.56%).
7. **Manuscript vs. Data Discrepancies**:
   - Table 1 mixes N=1,292 and N=1,300 counts/denominators; text states urban 10.6% (true 86.4%), female n=682 (true 679), digestive 30% (true 25.7%), low alcohol 41.3% (true current 78.6%).
   - Sequencing depth (6.47M [897k–10.1M]) is genome-norm sums, not raw Bracken reads (median 19.0M, range 2.54M–21.6M).
   - 502 filtered species span 183 genera, 57 families, 10 phyla (not 219/73/11). Phylum percentages shifted by one phylum (Pseudomonadota 4.26%, Actinomycetota 3.31%, Verrucomicrobiota 1.18%).
   - Fig 2E & 3B legends say Bray-Curtis when code used Aitchison; alpha/beta text counts unadjusted p<0.05 factors as FDR-significant and lists cardiovascular disease (p=0.35) instead of IBD (q=0.036); Table 2 labels Non-antibiotic medication as "Antibiotics use"; duplicate Methods paragraph L80–84 / L111–115.

## 2. Cluster Robustness Verdict
- **No discrete 3-cluster structure exists**:
  - ASW at K=3 = **0.0619** (0% of samples > 0.25; unimodal Gaussian K=1 null = 0.0468). Own saved silhouette plot peaked at K=2 (0.066).
  - Calinski-Harabasz peaks at K=2 (97.6 vs 84.5). Gap statistic selects K=5; Mclust selects G=5; DMM selects K ≥ 6 (DMM K=3 ARI = 0.171).
  - Density along pairwise inter-centroid axes is continuous (valley ratio HD–LD = 0.84, HD–ID = 0.76; modest ID–LD dip = 0.50 from skewed *Prevotella* tail).
  - High within-k-means stability (Jaccard 0.941, PS 0.857) reflects 3-pole triangular anisotropy, NOT discrete clusters: switching algorithm/metric collapses ARI to **0.18** (PAM Aitchison, PS=0.43), **0.23** (Ward.D2), **0.21** (Bray-Curtis PAM), **0.16** (Genus JSD PAM), **0.35** (Z-scaled species), **0.36** (Genus k-means).

## 3. Recommended Continuous Scores
- Constrained RDA (`res_clr ~ 11 covariates`, total R² = 2.46%) finds **1 strong axis (RDA1, p = 0.005)** and **1 borderline axis (RDA2, p = 0.055)**; RDA3+ NS (p ≥ 0.24).
- Orthogonal Varimax-rotated PC1–PC2 scores cleanly separate:
  1. **Score 1 — Gut Diversity / Commensal-vs-Bacteroides Gradient** (Z-scored): ρ = +0.76 richness, +0.67 Shannon, −0.45 *Bacteroides+Phocaeicola*, +0.39 *Methanobrevibacter*; host covariates explain **R² = 10.15% (p < 10⁻²⁰)** (Antibiotics −0.45 SD, Diet +0.14 SD/SD, Digestive −0.21 SD, Smoking −0.25 SD, Obesity −0.22 SD).
  2. **Score 2 — Prevotella Dominance Gradient** (Z-scored, orthogonal to diversity [Shannon ρ = 0.023] & Unhealthy score [ρ = −0.015]): modestly associated with Obesity (+0.20 SD), Current smoking (+0.21 SD), Non-antibiotic med (+0.16 SD) (**R² = 2.18%**).
- **Superior fit over 3 clusters (same df = 2)**: Continuous PC1+PC2 beat 3 clusters on 6/7 outcomes (**ΔAIC = +5.3 to +33.1**; adding clusters to PC1+PC2 is NS for 5/7 outcomes).
- **Superior robustness**: Continuous 2D subspace has canonical correlation **0.996** cross-batch, **0.961** without BEC, **0.939** on raw Bracken, **0.971** with 1e-6 pseudocount.

## 4. CoDA Sensitivity: rCLR, Integer-Count GBM CLR & Sparse Principal Balances
- **Zero-imputation-free rCLR (Martino et al. 2019)** confirms the exact same 2D continuous manifold (`502-sp rCLR` CanCor = **0.994 / 0.912** vs. Standard CLR; `Diversity` axis correlates Shannon **+0.729**, Chao1 **+0.748**, ObsSpecies **+0.763**, host covariate **R² = 7.72%, p = 3.4e-15**). Unfiltered **4,515-sp rCLR** eliminates raw read-depth correlation completely (**ρ = +0.001**), reaches **R² = 7.28% (p = 5.0e-14)**, and beats clusters on Unhealthy score (**+29.0 AIC**), Diet (**+12.5**), Antibiotics (**+9.3**), and Digestive disease (**+6.5**). Discrete K=3 clustering still fails on rCLR (ASW = **0.053**; PAM ASW = **0.036**, ARI vs MS = **0.147**).
- **Strictly valid Integer Bracken + GBM CoDA CLR** (no BEC, no fractional genome-length division) matches Standard CLR at **CanCor = 0.996 / 0.991**, achieves **R² = 8.92% (p = 2.0e-18)** on Score 1, and beats the 3 clusters on **6/7 outcomes** (Unhealthy +25.5, Diet +18.7, Obesity +8.9, Smoking +6.7, Digestive +2.2, Antibiotics +2.1).
- **Sparse CoDA Principal Balances** (10+10 species, 0 overlap, trained on Batch 1 only) reproduce full 502-sp rCLR axes out-of-sample on Batch 2 at ***r* = 0.931** (Diversity/Commensal-vs-Dysbiosis: `F23-B02/Phil1/CAG-170/CAG-83/CAG-312` vs `Enterocloster bolteae/Ruminococcus gnavus/Veillonella atypica/Dialister invisus`, **R² = 6.82%**) and ***r* = 0.945** (*Prevotella* vs `Akkermansia muciniphila/CAG-495/CAG-267/51-20`, **R² = 2.98%**). Even an 8+8 genus balance hits **R² = 9.01%** and beats clusters on Unhealthy (+24.7) and Diet (+28.1).
- **Recommended primary CoDA metric**: Integer-count GBM CLR (Varimax PC1–PC2) as primary scores + rCLR sensitivity + 20-species sparse CoDA Principal Balances as portable biomarkers.
