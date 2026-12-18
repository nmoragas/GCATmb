> **Note added after verification (2026-12-09):** issue on "100% of non-antibiotic medication = PPI/H2" is a reviewer error. The stool questionnaire has a separate `heartburn_medication` item (famotidine, ranitidine, etc.); 198/230 reported PPIs and 230/230 reported PPIs or acid-suppressing medication, so agy's statement is essentially correct. On B13 (depth): the correlation is with Bracken-classified reads; raw read pairs are almost constant (~24M) and uncorrelated with the axes (|r| <= 0.01), so this is a composition-dependent classification rate rather than technical leakage; adjusting for classified depth would remove biology. All other spot-checked items were confirmed (G-computation = beta x shift; 436/488 LinDA species are among the 502 defining species).

# Independent review of agy's 2D-spectrum reanalysis (paper-revised/)

Reviewer scope: `paper-revised/Manuscript_revised_2D_spectrum.md` (MS), scripts `01`-`04`, `tables/*.csv`.
Scripts 01-03 cannot be rerun end to end: `ROOT` points to `/home/h501uvma/prj/GCATmb` and the covariate file
`GCATmb-2/data_processed/metadata_redcap_enriched_1292.csv` no longer exist. The saved results objects
(`paper-revised/results/*.rds`) do exist. I used them, plus `audit/out/02_core.rds`, to recompute the key quantities.
Check scripts are in `.tmp/agyaudit/chk1.R` to `chk5.R`.

Severity: **MAJOR** = changes a conclusion or is a factual error in a headline claim; **minor** = a wrong number, or a
method weakness that does not by itself overturn a conclusion; *cosmetic* = presentation.

---

## A. What I verified as correct

- **Orientation and variance.** PC1 10.10%, PC2 7.70%, rotated Dim1 9.51%, Dim2 8.29%, PC1-5 29.7%. Dim1 and Dim2 are exactly uncorrelated. That is true by construction (an orthogonal rotation of standardised PC scores), not an empirical finding.
- **Variable coding.**
  - Sex: reference Female (679/613).
  - BMI: reference "Normal / Underweight" (443/584/265).
  - Smoking: reference non-smoker (546/582/164).
  - Alcohol: relevelled to "never or <1/month" through the grep at 03:28-30, which does match.
  - Education: reference primary (n = 61).
  - Medication: reference "No medication".
  - Abx_recency: None/Last_2_3m/Last_1m (1100/96/81, 15 NA).
  - PPI_3m: 997/278 (17 NA).
  - Bristol: 10 NA. The GI complete-case n = 1,256.
  - Cohort descriptives in MS l.97 (52.6% women, 265 obese, 164 smokers, 178 antibiotics, 21.8% PPI, Bristol 52.6/31.0/16.5%) match the data.
- **Shapley (03:128-170).** This *is* an exact Shapley decomposition over block orderings. It enumerates all 2^K subsets, uses weights s!(K-s-1)!/K!, and the empty set has R² = 0. I re-implemented it independently and reproduced Table 3 exactly for Dim1 and Dim2 (GI model).
- **HC3, Type-II Wald and per-(model, outcome) BH** are implemented correctly (03:45-96).
- **Table 1 AIC values** match `audit/out/16_log.txt` exactly.
- **Table S8 E-values** follow the stated formula correctly.
- **Table 4** Dim1 and GMHI targeted estimates and CIs match the CSV. Exceptions are listed in section C.
- **Regressions of GMHI and Unhealthy score on the 2D spectrum** (MS l.168) match `epi_attribution_gcomp.rds`.
- **RDA.** The vegan forward axis test (in `audit/16_check_report2.R:66-70`, *not* in agy's scripts) gives RDA1 p = 0.002, RDA2 p = 0.002, RDA3 p = 0.042. I reran the RDA. Its species scores correlate with the varimax loadings at |r| = 0.84 (RDA1~Dim1) and 0.76 (RDA2~Dim2). So the direction of the "two host-structured axes" claim is plausible, but see B4.

---

## B. Methodological issues

### B1. G-computation is only beta x shift (MAJOR, framing)
`03:290-343`. The outcome model is a linear `lm` with no interactions or non-linear terms, so every "G-computation" contrast is algebraically the coefficient times the shift (checked numerically in chk2.R):

- diet +1 SD = β_diet = 0.157
- never-smoker = −β_smoker = 0.214
- obese→normal = −β_obese = 0.212
- obese→overweight = β_OW − β_Ob = 0.077
- quit = 0.156
- Abx = the n-weighted mean of the two Abx coefficients = 0.360
- diet→Q67 = β_diet × mean shortfall (0.896 SD) = 0.140
- population shift = targeted shift × prevalence

The bootstrap CIs are just a resampled Wald interval. Presenting this as a distinct causal-inference method ("marginal standardization", "1,000 bootstraps", Methods l.78-89, Table 4, Fig 4) adds no information beyond Table 2. It also lends the projections unearned authority. Recommendation: either drop it and report β × prevalence, or make the model non-linear or with interactions so that standardisation matters.

### B2. Tautological "largest population-wide lever" (MAJOR)
MS l.20, l.208, l.254, scenario definitions at 03:237-241. "66.6% of adults below the upper tertile" is true by definition of a sample tertile. The "largest population lever" ranking compares interventions of arbitrary, non-comparable size:

- diet: raise 2/3 of the sample by about 0.9 SD
- smoking: switch 12% of the sample
- BMI: switch 20% of the sample from one category to another

The ranking is driven by how the scenarios were written, not by the data. Discussion l.254 ("Because two-thirds of Catalan adults scored below the upper tertile … emerged as the largest population-wide lever") is circular and should be removed. The sample also cannot be generalised to "Catalan adults" (l.262 admits higher education than the population).

### B3. Adjustment set mixes confounders and mediators (MAJOR for the causal framing; diet estimate itself robust)
`03:40-43`, cov_gi used for Table 2, Table 3, G-comp and E-values.

- **Bristol stool form** is plausibly a mediator (diet/fibre → transit → microbiome), a consequence of the microbiome, or both. The 5-PC CLR explains R² = 0.13 of Bristol, and the 5D ΔAIC for Bristol is 161.5, the largest of any outcome.
- **BMI** is a mediator of diet and physical activity effects, and is plausibly affected by the microbiome.
- **Digestive disease and PPI** are possible consequences of each other and colliders.

Mutual adjustment ("Table 2 fallacy") yields controlled-direct-type associations for some terms and total-effect-type associations for others. They then get summed into "combined lifestyle packages" (03:267-286). I checked the diet coefficient across specifications (chk4.R): 0.160 without BMI or Bristol, 0.153 with BMI, 0.164 with Bristol, 0.157 with both. So the diet association is robust. The *causal* and package interpretation is not. MS l.247 "ruling out simple transit-time or acid-suppression confounding" misreads adjustment for a possible mediator as a confounding check. A DAG is needed.

### B4. "Constrained RDA confirms two axes" (minor-MAJOR)
Script 01:267/281 hard-codes the RDA result as a string. No RDA code is in the paper-revised scripts.

- The RDA constrains on covariates (Medication-era covariate set, not the GI set). They explain only 2.95% of CLR variance (adjusted 1.8%).
- By the paper's own criterion (p < 0.05), **three** axes are significant (RDA3 p = 0.042). That is not "two dominant".
- Constrained axes are not PCs. My check shows they align with Dim1/Dim2 (WA-score r = 0.95 and 0.90), which partly rescues the claim. But that alignment is not shown in the paper, and RDA3 is ignored.
- Using RDA significance to choose an *unsupervised* dimensionality is a non sequitur. The 5D model gains a further ΔAIC of 85-137 for GMHI and Bristol.

### B5. Clusterability: the null is beaten, not "barely exceeded" (MAJOR interpretation)
Table S0 is hard-coded (01:254-284); the source is `audit/out/03*_log.txt`.

- Observed k = 3 silhouette is 0.0618, versus Gaussian-null mean 0.0477, **max 0.0513** and permutation max 0.0544.
- Bootstrap ARI is 0.92 versus null 0.665. Prediction strength is 0.84 versus null 0.55.

The observed values exceed *every* null replicate, so the data depart from the unimodal Gaussian null. That departure may be non-Gaussian continuity or weak modes; the test cannot say which. MS l.20/l.108/l.236 ("barely above … not discrete gaps", "reproducible gradient") overstates what the test shows. The fact that a continuous 2D summary predicts better than a 3-level discretisation of the *same plane* (ARI 0.911) does not test whether clusters exist (see B6).

### B6. Same-df AIC/CV comparison (minor)
`01:168-248`.

- 2 df vs 2 df is formally the same df. But the 3 clusters are (almost) a coarsening of the 2D plane, so the continuous coordinates must carry at least as much information. The result is expected and says nothing about "discrete vs continuous" biology.
- The clusters were derived from age/sex-*residualised* CLR (`audit/02_reproduce.R:22`). The Dims come from unadjusted CLR (01:43). The comparison is not on identical inputs, although the effect is small given the Age+Sex adjustment.
- Single 5-fold split, single seed, no CV uncertainty. Several "wins" are noise: digestive 0.6105 vs 0.6096; hypertension favours 2D by CV but clusters by AIC.
- The baseline Age+Sex out-of-fold AUC for antibiotics is 0.429 (< 0.5), a sign of instability in the per-fold-averaged AUC.
- Two of the 11 "outcomes" are microbiome-derived. GMHI is computed from the same species, which is circular. The Unhealthy score contains BMI, smoking, diet, alcohol and PA, so it overlaps the lifestyle outcomes.

### B7. LinDA of taxa on dimensions built from those taxa is circular (MAJOR for interpretation)
`02:62, 110` (genera, species), with Dims from the same species CLR (`01:43-62`).

- At least 389 of the 488 LinDA species are by name in the 502-species set that defines Dim1 and Dim2.
- "408 of 488 species / 173 of 200 genera associated" (MS l.140) is guaranteed by construction and carries no inferential content. The q-values (e.g. 1.6e-265) are meaningless as evidence.
- LinDA's bias correction assumes most features are null (mode-based correction of the compositional offset). With 80-85% of features associated this assumption is violated, so the sign split ("120 positive, 53 negative") depends on an arbitrary reference.
- The honest description is the varimax loadings (Table S3), which should replace the LinDA "tests" for taxa.
- Pathway LinDA is less circular (different data), but HUMAnN functional potential is largely determined by the taxonomic composition, so pathway associations mostly re-express the loadings too.
- Minor detail: LinDA uses raw ConQuR counts, while the Dims use genome-length-normalised CLR.

### B8. "100% of non-antibiotic medication was PPI/H2-blocker" is not supported (MAJOR factual)
MS l.48, l.97. In the saved df, Medication = "Non-antibiotic medication" × PPI_3m gives **198 Yes, 28 No, 4 NA**, i.e. 87.6% PPI. The 28 might be H2-blockers, but no H2 variable exists in the data used, and the source REDCap file is gone, so this cannot be verified.

Further, 79 of 172 antibiotic users (46%) also used PPI, suggestive of H. pylori eradication regimens. So the primary-model "Antibiotics" coefficient (−0.441) conflates Abx and PPI. In the GI model they are separated.

### B9. Shapley domain decomposition (minor-MAJOR)
`03:172-184`.

- **Raw R² includes chance fit, and blocks with more df gain more.** Block df: lifestyle 8, clinical 6, fixed 4, medication 3, Bristol 1. A permutation null R² for the full Dim2 GI model averages 1.8% (95th percentile 2.8%), against observed 5.1%: about 36% of Dim2's "explained variance" is noise.
- **With adjusted-R² Shapley, Dim2 changes.** Fixed sociodemographics become the clear #1 (43.9% vs lifestyle 35.1%) and clinical falls to 2.4%. MS l.165 "split equally" is not robust.
- **No uncertainty is reported.** My bootstrap 95% CIs (B = 200) for shares:
  - Dim1 lifestyle: 28-52%
  - Dim1 medication: 13-32%
  - Dim2 lifestyle: 20-57%
  - Dim2 fixed: 14-50%
- **Dim1 ranking is fairly robust.** Lifestyle ranks #1 in 96.5% of resamples.
- **Domain labels are value-laden.**
  - BMI is a physiological state, mediator and possible consequence, not a "behaviour". Moved to its own block, behaviour proper is 31.2% vs medication 24.9%.
  - Antibiotic and PPI use are equally "modifiable" (the paper itself calls for stewardship).
  - The "Modifiable lifestyle" block includes current alcohol use, which is *positively* associated with Dim1. Shapley attributes variance regardless of direction, so "45.8% from modifiable lifestyle" does not mean "healthy lifestyle raises Dim1".
  - Education is labelled "fixed".
- **Bristol** as an exposure "domain" (12.5%) presumes direction (see B3).

### B10. E-values (minor)
`03:363-372`, Table S8.

- The VanderWeele-Ding conversion RR ≈ exp(0.91·d) is meant for a *binary* exposure contrast with an approximately normal outcome. For continuous exposures (Diet_SD, Bristol_z) the E-value refers to an arbitrary 1-SD contrast.
- d uses the *residual* SD (σ ≈ 0.93 for Dim1) rather than the outcome SD (1.0), which slightly inflates d. The difference is small here.
- E-values are only computed for single coefficients, not for G-comp scenarios or packages. Yet Discussion l.256 claims the "combined dietary gradients" are "unlikely to be explained away".
- Diet's E-value is 1.60 (CI bound 1.43) and antibiotics' CI bounds are 1.56-1.61. Confounding by indication (infection or illness causing antibiotic or PPI use) of that size is very plausible. "Strong robustness" (l.207) is an overstatement.

### B11. Health alignment of Dim1 is partly circular (minor)
MS l.168, l.236, Conclusions l.268.

- "Dim1 tracks host health": GMHI is a function of the same species abundances.
- The Unhealthy score includes BMI, smoking, diet, alcohol and PA points, so "Dim1 ~ Unhealthy" largely restates the lifestyle associations.
- "GMHI acts as an acute medication detector" (l.249) is a strong interpretation of a Shapley share whose CI is wide.
- Dim2 "completely neutral … confirming Prevotella reflects demographics rather than dysbiosis" (l.168, l.243) reads absence of association as proof.

### B12. Causal and public-health language (MAJOR, style throughout)
Phrases that imply effects from a cross-sectional design:

- "drive it" (l.16), "driven primarily by" (l.268)
- "responding substantially more to habitual diet" (l.22)
- "levers" and "delivered the largest population-wide shift" (l.20)
- "Antibiotic stewardship … if recent unnecessary exposure were avoided" (l.255): necessity is not observed
- "PPI deprescribing"
- "highest-leverage modifiable priorities"

The caveats are present but are contradicted by the framing. The antibiotic association cannot be separated from the infection or illness that prompted treatment.

### B13. Depth not reported or adjusted (minor)
Table S1: Dim1 vs log10 Bracken classified reads gives Spearman −0.206 (−0.24 and −0.27 within each batch). MS l.112 advertises "zero sequencing-batch leakage (|r| ≤ 0.009)" and omits this. No model adjusts for depth (LogDepth is built at 01:112 and never used). It is probably biological (more diverse samples have a lower classification rate), but it should be reported and handled in a sensitivity analysis.

### B14. Other code and method points (minor unless stated)

- **01:82-84, GMHI.** The comment says GMHI is "recomputed with Hungatella rename = 5/27", but the code uses the *saved original* GMHI (`gmhi_saved`). `f10` is loaded at 01:27 and never used. Table S1 labels it "GMHI (corrected 5/27 species)" and Methods l.52 claims the corrected version. The correlation with the corrected score is 0.9999, so the numbers barely change, but the label is false.
- **01:94, BMI reference.** The reference is "Normal / Underweight". Underweight is lumped with normal, and the figures and table label it "vs normal BMI".
- **01:104, PhysAct_SD.** Standardised on highly skewed METs (max 647). The spline test shows non-linearity (p = 0.002), but the models keep a linear term, and MS l.159 explains away the null linear term. A log transform or spline should be used.
- **Diet linearity.** The spline test also shows diet non-linearity (p = 0.018), yet G-comp assumes linearity in diet. The "steeper gains from low to moderate" shape claim (l.159) is not shown anywhere.
- **03:95, FDR family.** BH is applied per model × outcome over dummy-level coefficients. There is no correction across the 4 outcomes × 2 models. The GI "sensitivity" model is used for headline q-values. Type-II global q-values exist (Table 2b) but are not used in the text.
- **03:310, bootstrap scope.** The bootstrap does not propagate uncertainty from PCA/varimax construction or standardisation. diet_q67 is fixed rather than re-estimated, which is acceptable as a fixed target.
- **02:52-53, genus collapse.** Collapsing GTDB suffixes (`_A`, `_B`) merges polyphyletic genera, e.g. "Clostridium".
- **02:151-161, pathway themes.** Themes come from a crude regex (e.g. "nad", "tca"), and "Other" is the largest class. The theme counts quoted in the MS inherit this crudeness.
- **Hard-coded values in figures.** Figure 1 anchors and labels (04:52-56, 74), figure n labels (04:279-286, 236) and the "+5.7 pts" label (03:233) are hard-coded and will silently go stale.
- **Reproducibility.** `ROOT` in all scripts is the defunct path `/home/h501uvma/prj/GCATmb`, and the REDCap enriched CSV is missing. The analysis is not reproducible from the archive as stated in "Code availability" (l.275).

---

## C. Numbers in the text that do not match the CSVs

| # | Location | Manuscript | CSV / data | Severity |
|---|---|---|---|---|
| 1 | Abstract l.20 | "ΔAIC +33.0 Unhealthy, +32.7 GMHI, +27.1 diet, +26.2 PPI" | These are the *advantage* (2D − clusters). The ΔAIC values are 73.69, 147.11, 40.47, 41.31 (Table 1; Results l.116 is correct) | minor |
| 2 | l.116 | "Only Bristol Stool Scale favored the categorical cut *slightly*" | ΔAIC advantage −19.05 (decisive by AIC conventions); CV 0.0465 vs 0.0332 | minor |
| 3 | l.116 | "5 axes … further gains mainly for diet and digestive disease" | Largest 5D gains: Bristol +137.2, GMHI +85.1, Unhealthy +34.4, diet +34.2, digestive +13.5. Obesity CV *drops* (0.5866 to 0.5821) | minor |
| 4 | l.50, l.82, l.216, Table 4, Fig 4, 03:233 | Diet SD = 5.7 points ("+1 SD = +5.7 pts") | SD(Diet_raw) = 6.51 (full sample and GI subset). Median 8.6 and IQR 8.5 are correct | minor |
| 5 | l.48, l.97 | 100% of non-Abx medication = PPI/H2 | 198/226 PPI_3m = Yes (87.6%) | **MAJOR** |
| 6 | Table 2 l.174 | Diet, Dim2: −0.015 (−0.075, +0.045), q 0.87 | −0.015 (−0.074, 0.044), q 0.81 | minor |
| 7 | Table 2 l.175-176 | Abx 1m and 2-3m, Dim2: −0.032 (−0.269, 0.205) and −0.030 (−0.233, 0.172), q 0.93 | −0.033 (−0.270, 0.204) and −0.031 (−0.232, 0.171), q 0.91 | minor |
| 8 | Table 2 l.177 | Bristol, Dim2: +0.042 (−0.013, 0.097), p 0.13, q 0.31 | +0.043 (−0.014, 0.100), p 0.14, q 0.25 | minor |
| 9 | Table 2 l.178 | Obesity, Dim2: (+0.044, +0.377), p 0.013, q 0.088 | (0.047, 0.376), p 0.012, q 0.069 | minor |
| 10 | Table 2 l.180 | Digestive, Dim2: q 0.71 | q 0.62 | minor |
| 11 | Table 2 l.181 | Smoking, Dim2: +0.187 (−0.014, 0.388), q 0.20 | +0.188 (−0.014, 0.391), q 0.15 | minor |
| 12 | Table 2 l.182 | Overweight: Dim1 −0.135 (−0.258, −0.012), p 0.031, q 0.068; Dim2 −0.002 (−0.129, 0.125), p 0.98, q 0.99 | Dim1 −0.136 (−0.260, −0.011), p 0.032, q 0.071; Dim2 0.000 (−0.125, 0.126), p 1.0, q 1.0 | minor |
| 13 | Table 2 l.184 | Age: Dim1 (+0.013, +0.177), p 0.023; Dim2 −0.107 (−0.193, −0.022), p 0.014, q 0.088 | Dim1 (0.015, 0.175), p 0.020; Dim2 −0.109 (−0.195, −0.024), p 0.013, q 0.069 | minor |
| 14 | Table 2 l.185 | Physical activity: Dim1 +0.015 (−0.043, 0.072), p 0.62, q 0.74; **Dim2 −0.049 (−0.098, 0.000), p 0.051**, q 0.18 | Dim1 +0.013 (−0.042, 0.069), p 0.64, q 0.72; **Dim2 −0.050 (−0.096, −0.004), p 0.032**, q 0.13. Crosses p = 0.05 | minor |
| 15 | l.160 | Dim2 smoking "β +0.187-0.219, nominal p ≈ 0.04"; obesity p 0.013; age −0.107, p 0.014 | Smoking: primary 0.229 (p 0.023), GI 0.188 (p 0.068). Obesity GI p 0.012. Age GI −0.109, p 0.013 | minor |
| 16 | Table 3 l.193-197, Shannon column | 3.38 (28.8), 2.94 (25.0), 3.57 (30.4), 1.54 (13.1), 0.32 (2.7) | 3.41 (29.0), 2.99 (25.4), 3.54 (30.1), 1.57 (13.3), 0.25 (2.1) | minor |
| 17 | Table 4 pop CIs | quit (−0.002, 0.041); never (0.005, 0.050); obese→OW (−0.013, 0.044); obese→normal (0.013, 0.072); realistic (0.077, 0.176) | 0.042; 0.049; 0.043; 0.073; 0.174 | cosmetic |
| 18 | Abstract l.20, l.242 | "all 12 archaeal/methanogenesis pathways" | 14 pathways in that theme, 12 significant (Results l.143 correctly says "12 significant") | cosmetic |
| 19 | l.99 vs l.144/l.147 | Phocaeicola 6.5%, Prevotella 6.4% | LinDA table means 10.1% and 7.3% (raw-count vs genome-normalised abundances; not explained) | cosmetic |
| 20 | Table S1 label, Methods l.52 | GMHI "corrected 5/27" | Code uses the original saved GMHI (01:82-84) | minor |
| 21 | l.112 | "zero sequencing-batch leakage" | True for batch (|ρ| ≤ 0.009), but depth ρ = −0.206 is omitted | minor |
| 22 | l.80 | "six concrete shift scenarios" | 9 scenarios coded (6 groups) | cosmetic |
| 23 | l.156 | Cites "Table S7" for the regression models | S7 is the non-linearity table | cosmetic |
| 24 | Abstract l.20 | Lists smoking (GI −0.214) among factors that "independently predicted" Dim1 | GI q = 0.056 (not FDR-significant) | minor |

Pattern: the Dim2 column of Table 2, the Shannon column of Table 3, and several Table 4 CIs differ from the CSVs by small amounts. This is consistent with the text having been written from an earlier run (different data or seed) and never regenerated. All MS tables should be generated programmatically from the CSVs.

---

## D. Summary of required actions

1. **G-comp.** Remove or relabel G-computation as β × shift and drop the "largest population lever" ranking (B1, B2).
2. **Adjustment set.** Provide a DAG. Treat Bristol and BMI as potential mediators or consequences, with a model that excludes them as primary. Stop summing mutually adjusted coefficients into "packages" (B3).
3. **LinDA.** Replace taxon LinDA "significance" with loadings and present it descriptively. If kept, state the circularity and the violated LinDA sparsity assumption (B7).
4. **PPI claim.** Correct the "100% PPI" claim (B8).
5. **Shapley.** Report CIs and an adjusted-R² or permutation-null version. Reconsider the domain labels (BMI, medication as modifiable) (B9).
6. **Clusterability and RDA.** Rewrite the clusterability conclusion: the null is exceeded, so say "weak structure", not "no structure". Show the RDA code and acknowledge the third axis (B4, B5).
7. **Numbers.** Fix every number in section C by regenerating tables from the CSVs. Fix the diet SD (6.5) and the GMHI version.
8. **Language.** Tone down causal and public-health language. Name the alternatives for each association: reverse causation and confounding by indication for antibiotics and PPI (B12).
9. **Reproducibility.** Restore a reproducible path and the input covariate file.
