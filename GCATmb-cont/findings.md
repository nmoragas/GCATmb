# Findings

## Manuscript (v6) key claims
- N=1292 (1300 sequenced, -7 no questionnaire, -1 low reads). Clusters HD 440 / ID 343 / LD 509.
- Clustering: CLR species -> residuals on age+sex -> elbow -> kmeans k=3.
- Filtering: species >=0.1% in each sample(?) and in >=5% samples -> 502 taxa.

## Lineage / reproducibility (audit/01, 02)
- phyloseq GCAT_phyloseqobject_BEC_net.rds: 4518 taxa x 1292 samples, 73 vars. Counts non-integer (genome-length normalized + ConQuR).
- Sample order identical across clr, sample_data, data_sample_cluster, rarefied ps -> no misalignment.
- Filter (relab>0.1% in >=5% samples) -> 502 sp; zeros(cmultRepl SQ) and CLR reproduce exactly from current phyloseq.
- kmeans(k=3, seed 123, nstart 25) on age/sex residuals reproduces 440/343/509 exactly.
- between/total SS = 0.116 (weak separation).
- CLR/filter chunks are eval=FALSE in Rmd (run interactively) but outputs consistent.
- Shared pipeline functions (/mnt/hydra/.../microbiome/pipelines/*.R) NOT accessible in sandbox.

## Methodological issues (cluster script 6_clusters/1_clusters.Rmd)
- PERMANOVA of clusters on same Euclidean/CLR-residual distance used to build clusters -> circular, p meaningless.
- Elbow plot used; silhouette also computed (fig 0_plot_inflexio_k_cluster.jpeg) - need to check what it suggested.
- Alpha diversity: Chao1 on rarefied genome-length-normalized ConQuR counts -> singletons/doubletons not meaningful.
- Cluster labels "High/Low/Intermediate diversity" assigned post hoc.

## Manuscript inconsistencies noticed so far
- Methods: 1300 - 7 = 1293, then 1 low-read excluded -> 1292 (Methods paragraph says 7 excluded -> 1292).
- Women: text 682 vs Table 1 679.
- "living in urban areas (10.6%)": Table 1 says urban 86.4% (10.6% is semi-urban).
- Text: min read threshold 2,000,000 but excluded sample had 896,951; median reads 6.47M.
- Fig 2E legend "PCA based on Bray-Curtis"; Fig 3B "PERMANOVA based on Bray-Curtis" vs Methods Aitchison.
- Table 2 HD education: 4.3+45+51 = 100.3 ok; LD 3.9+58+38 ok.
- Methods score section duplicated (Study variables / Scores calculation).
- "Global p-values ... Supplementary Table 8" vs text Supp Table 7.
- Results text: multinomial "Medication strongest" etc.
- Authors' own silhouette plot (6_clusters/figures/0_plot_inflexio_k_cluster.jpeg): max at k=2 (0.067), k=3 0.062; all <0.07 => no substantial structure (Kaufman-Rousseeuw <0.25). Not reported in manuscript (only elbow).
- PCA fig (1_PCA_cluster_...jpeg): single continuous cloud partitioned into wedges; PERMANOVA R2=0.116 = kmeans BSS/TSS (circular).

## Sensitivity (audit/04, 04b)
- seeds: ARI 1; unadjusted CLR 0.925; top-10 PCs 0.982; no-BEC 0.972 -> stable to these.
- filter prev10% 0.823; prev1%/0.01% (2526 taxa) 0.324; prev25% (135 taxa) 0.222; genus 0.326
- PAM Aitchison 0.185; Ward 0.234; avg linkage 0 (degenerate); GMM 3 comp 0.529; Mclust BIC best G=5
- Genus Bray-Curtis PAM silhouettes 0.07-0.09 (k=3 best 0.09); ARI 0.165
- No batch (p=0.54) or raw depth (p=0.77) association. Normalised-sum differs by cluster (composition/genome size).
- Shannon + log(Prevotella/Bacteroides) predict cluster 76%.
- Agent reports archived in audit/agent_pre and audit/agent_clu.

## k-selection / stability (audit/03, corrected label matching)
- silhouette k2 0.066, k3 0.062 (max at k=2); CH max at k=2; gap (Tibs2001) k=5; elbow ambiguous.
- Null (Gaussian same cov) k=3: bss/tss mean 0.099 max 0.106; sil max 0.051. Observed 0.116/0.062 -> slightly above null: modest real non-Gaussian structure.
- Bootstrap k=3: median ARI 0.92, p05 0.82; Jaccard HD .93 ID .94 LD .95; 90% samples stable >=90%. Pred strength k2 .63 k3 .84 k4 .66 k5 .67 -> k=3 best and >0.8.
- silhouette by cluster 0.054-0.067; 3.5% negative.
- DMM (rounded normalised counts): Laplace non-monotone, best k=7; DMM k=3 ARI 0.41. Unreliable fit.
- Running: 03b null-data stability control.
- 03b null control: Gaussian null k=3 boot ARI 0.67, PS 0.55 (k=2 0.85/0.79). Observed k=3 0.92/0.84 -> k=3 stability exceeds null: reproducible structure, but weakly separated.

## Phase C (2026-12-09) data findings
- agy covariate file (GCATmb-2/.../metadata_redcap_enriched_1292.csv) gone; rebuilt in reanalysis/01_build.R -> reanalysis/out/01_dat.rds
- Sample id = id_icobiobanc (negative ids are genuine in source files; match numerically, fread mis-typed them)
- Stool questionnaire 2025-07-25 export: 1282/1292 Bristol; Abx/PPI codes 1 No, 2 last month, 3 last 2 months, 4 last 3 months
- EHR: epi/GCAT_EpiMb_Freeze_2025/EHR/MIC_EHR24_Diagnostics_amb_CMBD.csv, 189,936 dated dx (AP primary care 72k ICD10, AH hospital), 2381 ids, 1949..2023-12-31; link entity_id -> MIC via PI-2021-09_..._conversor (all 1292 linked)
- Baseline 2014-17 (measured weight/height/BMI, smoking); FU 2018 (PESO_ACTUAL, TABACO_*). Baseline->stool median 7.1 y. Weight change BL->FU median -1 kg.
- smoking_habit_rv: current 149 at baseline 'FUMAR_ACTUALIDAD'=1
- EHR history (reanalysis/03_history.R -> out/03_history.rds): 1270/1292 with records, median first record 2003; post-stool follow-up only median 1.14 y (EHR ends 2023-12-31) -> incident-after cases few (6-36 per condition). Prior dx counts large (e.g. GERD/dyspepsia 331 before, dyslipidaemia 470, hypertension 337, UTI 335).
- Infection episodes (UTI/resp bacterial/skin-dental) before stool: 0-3m 63, 3-6m 55, 6-12m 93, 1-2y 147 participants -> antibiotic-proxy recovery curve possible.
- Digestive_disease_rv24 agrees poorly with EHR GI dx (kappa-ish low: 236 EHR-only, 144 rv24-only); HTA agrees well.

## C1 audit of agy (paper-revised) — independent agent review .tmp/agyaudit/review.md, spot-checked by me
- CONFIRMED: G-computation = beta x shift (linear lm, no interactions); "largest population lever" = beta x prevalence, circular (2/3 below own tertile by construction)
- CONFIRMED: LinDA taxa-vs-dims circular: 436/488 tested species are among the 502 that built Dim1/Dim2 (>=389 exact name match)
- CONFIRMED by reviewer: Bristol/BMI adjusted as confounders then summed into packages; mediator/collider issue
- Clusterability: observed silhouette 0.0618 > Gaussian null max 0.0513; bootstrap ARI/PS beat null -> "barely above null" overstated (my earlier audit said the same: modest real non-Gaussian structure)
- Abstract DeltaAIC quoted are advantages, not DeltaAIC; 24 text-vs-CSV mismatches (text from earlier run)
- GMHI: code uses original GMHI not "corrected" one; depth correlates with Dim1 (rho -0.21) contrary to "zero leakage" (that was batch)
- Shapley exact implementation correct; but raw R2, no CI; Dim2 R2 5.1% vs permutation null 1.8%
- REVIEWER ERROR: "100% non-abx medication = PPI/H2" is essentially TRUE: 198/230 PPI, 230/230 PPI or heartburn_medication (H2/antacid item exists). 46% of antibiotic users also on PPI (true).
- D1 triangle/archetype hypothesis REJECTED: t-ratio 0.646 vs perm null 0.649 (p=0.49; trimmed p=0.19; Gaussian null p=0.07); AA RSS flat k=1..6; AA dominant vs v6 ARI 0.21; only 6.9% samples with max weight>0.8.
- Scree: PC1 10.1, PC2 7.7, PC3 5.9, PC4 3.3, PC5 2.7 -> elbow after PC3 (agy used 2). PC3 cor Shannon -0.26. Need reproducible-axis count (split-half congruence, parallel analysis).
- D1 RESULT: 3 reproducible gradients (varimax k=3 split-half congruence p05 >=0.965; k=4 4th axis p05 0.69). Parallel analysis uninformative (all 15 > null).
  G1 Oscillospirales(CAG-83/170)/Alistipes/richness(+0.58) vs Bifidobacterium/Blautia/Streptococcus/Veillonella/Enterocloster/Collinsella; Bristol -0.29
  G2 Prevotella vs Bacteroides/CAG-269/Alistipes/CAG-495/Akkermansia (== agy Dim2, |r|=1.00)
  G3 Bacteroides/Alistipes/Phocaeicola/Parabacteroides vs Christensenellales CAG-269/273/302; richness -0.52
  agy Dim1 = 0.67 G1 - 0.74 G3 (mixes two gradients). All unimodal (dip p>0.97). v6 clusters = coarse partition (LDA from G 97%).
  Robust: residual age/sex r>=0.99, prev1% >=0.99, genus 0.86-0.96, prev25% 0.88-0.94, Bray-Curtis cancor .94/.89/.68
- Depth: raw read pairs constant (~24M), r(G, log_raw)=0.01; G3 r=0.35 with classification rate (composition-driven: Bacteroides well represented in UHGG). Adjust for log_raw only.
- D3 explainability (model C, n=1260): unique R2 — G1: Bristol 8.9% (total 12.8%; 3.9% without Bristol) => transit gradient; G3: lifestyle 3.1, disease 2.4, medication 2.4 (total 12.1%) => disturbance gradient; G2: fixed 1.6 (male, age), total 6.3% (null 2.3%). Covariate-explained CLR variance: 48% in PC1-3 (vs 18% expected) -> axes are the epi-relevant ones.
  G3 coefs: abx<=1m +.50, 1-3m +.31, laxative +.45, diet -.14/SD, digestive +.17, HTN +.19, respir +.18, current smk +.26 (A0), former drinker +.27. G2: male +.21, obese +.24, PPI +.21, never-drinker +.30. G1: Bristol -.21/unit, BMI.
- D4 temporal: EHR infection-window G3 curve 0-3m .61, 3-6m .39, 6-12m .29, 1-2y .31, 2-5y .06; burden 1/2-3/4+ = .06/.29/.48 (excl. self-rep abx). Smoking G3: current .26, quit<10 .19, 10-20 .15, 20-30 .21, 30+ .03.
  Negative control injury G3 +.16 p=.003; EHR contacts G3 p=2e-7 -> adjust contacts (excluding infection codes): injury -> .08 p=.15 (null); abx curve survives (.54/.31/.21/.24/.00), burden .21/.34; HTN>=5y .19, T2D>=5y .37, COPD>=5y .28, UTI survive; GERD/obesity/IBS/depr>=5y attenuate; CVD-after .61 p=.02 (n=11); depr/anx <5y .25 after .38 (ns).
  BMI: G1 -0.11/SD BMI2014-17, weight gain 2014-18 -0.09/5kg independent of baseline BMI.

## Phase E (2026-12-09): FFQ diet and genotype feasibility
- FFQ: followup/MIC_fu_questionari_nivell1.csv, 129 CONSUMO_* items, codes 1-9 (never..>6/day); 1,210/1,292 >=80% complete; completed 2018, median 4.3 y before stool. Read with colClasses=character ("NULL" strings). Baseline predimed_score (MEDAS) available.
- Results (09_diet.R): prudent pattern/plant score -> G1 +0.19/+0.16 (q<=0.004, indep. of Bristol); G2 nothing; G3: stool-questionnaire score still strongest (unique R2 1.7%), FFQ food groups add (24-df block 4.5% vs null 1.8%).
- Genotypes: epi/SNP GCATCoreSpain_V1 bim/fam (756k SNPs, 4,988 EGAN IIDs; GRCh37). .bed symlink -> /mnt/nas-0/typhon (not mounted in sbox). 810/1,292 GCATmb have GCAT3 core_sample_name; no EGAN<->core key found. Imputed data location unknown.
- On array: LCT rs4988235 (as 2:136608646-G-A), ABO rs8176719/rs657152/rs505922, FTO rs9939609/rs1421085; FUT2 rs601338 absent but proxies rs492602, rs681343 present.
- Power (n=810): GWAS needs R2>=4.7% per SNP (infeasible); candidate 4 tests R2>=1.4%; 1-sample MR PRS R2x 6%: power 11/29/55% for b=0.1/0.2/0.3.

## Phase F/G (2026-12-09): number of dimensions, rotation, 3D map, octants
- Signal-detection criteria (PA 8-30, IC2 9-20, EKC 29-217, MAP 17-80, BCV >50): microbiome is high-dimensional; no small rank.
- Dominant subspace = 3: lambda3/lambda4 1.78 (largest gap in 100% bootstraps); Onatski ED 3; weakest split-half p05 k2/3/4 = 0.929/0.969/0.736;
  2D plane representation-dependent (cancor 0.003-0.12 in 5/8 reps), 3D recovered by all (0.80-0.997; Bray 0.68). Genus: PC1 dominant; Bray gap says 4.
- 4th axis (Bifidobacterium vs CAG Oscillospirales) splits from G1, host R2 5.6% > null p95 3.5%, but p05 congruence 0.69-0.87, genus r 0.60. Mentioned as first of a tail.
- Extra axes keep adding host info (sum dAIC 80, 53, 13 for k=4,5,6): do NOT argue 3 from host signal.
- Rotation: varimax/quartimax/oblimin/promax identical axes (r>=0.96), oblique inter-axis r<=0.19.
- Octants (median split G1-G3): 130-192 each; split-half octant agreement 91% (5-95%: 87-94%); 48% within 0.25 SD of a cut;
  lose info vs continuous (Bristol CV R2 0.073 vs 0.105) but similar to/better than v6 clusters. Extreme corners have clear profiles
  (G1- G2+ G3+: abx 28%, PPI 38%, smokers 19%, worst diet; G1+ G2- G3-: least medication, best diet, highest Shannon).
- Genus bug (fixed 2026-12-09): genus was taken from species-name prefix, so 1,186 MGYG genomes were pseudo-genera (226 Collinsella). Now reanalysis/out/00_genus_map.csv from UHGG lineage. Species-level G1-G3 unchanged; genus robustness 0.94/0.86/0.92; genus split-half k=3 p05 0.77; genus 4th-axis r 0.59. Bacillus = misassignment artefact (median 3e-6, tracks Prevotella): biplots use genera with mean rel >= 0.1%.

## Applied interpretation (2026-12-10)
- G1 transit-diversity: Bristol rho -0.29, Shannon 0.65; genes: cellulase/xylanase +0.41, lactate (ldh) -0.41, methanogenesis +0.18
- G2 Prevotella colonisation: Prevotella bimodal (49% <=1%, 32% >5%); carriage R2 0.38, log Prevotella R2 0.55 (+Bacteroides 0.62); host R2 0.04; no FFQ food group (q>=0.29)
- G3 disturbance: abx, infection, PPI, smoking, disease +; genes mucin foraging/BSH/lipid A/erm/beta-lactamase +, mcrA and dsr -; depth rho 0.35
- H=(G1-G3)/sqrt2: richness 0.76, Shannon 0.68; all lifestyle/medication/disease in favourable direction; host R2 0.136; = RDA1 direction
- KO butyrate markers unreliable (but gene has no specific KO); CPM compositional caveat
- Fermentation/gas (13_fermentation_gas.csv): G1/H+ complete chain (hydrogenase +0.20, mcr +0.27/H +0.34, acetogenesis +0.19, ldh -0.41, frd -0.20; indole +0.45). G3: mcr -0.21, dsr -0.26, ack +0.54, lld +0.52. Methanogen carriage not linked to Bristol (gene -0.13 p=0.19; Mbb -0.004 p=0.93; +G1 adj +0.09 p=0.02). HUMAnN mcr 19% vs Mbb>0.1% 41%. No gas/bloating data in cohort.
- Functional axes (14_functional_axes.R): PCA+varimax of 20 fermentation/gas markers; k=2 stable (Tucker p05 0.94/0.89), k=3 third comp unstable (median 0.31) -> FA3 a priori H2-sink index (mean inter-item r 0.18).
  FA1 Bacteroidales saccharolytic (R2 by G 0.48; laxative +0.59, obese -0.26); FA2 Enterobacterales mixed-acid/amines (R2 by G 0.16; university -0.39, PPI +0.27, PPI persists | G +0.24); FA3 no host assoc; rises with H (rho 0.36).
