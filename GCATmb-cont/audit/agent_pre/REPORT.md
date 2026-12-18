# Agent report: metadata, preprocessing, diversity, Table 1 (verified item 1 in audit/06_verify_reads.R)
1 CRITICAL reads: manuscript "reads" = sample_sums of genome-length-normalised object (median 6,465,485; 896,951-10,118,737). Real Bracken classified reads median 18,989,452 (2,536,910-21,630,135). Excluded sample 321140523 had 2.54M reads (>2M threshold). "136,638 reads per species" also normalised units.
2 MAJOR rarefaction on normalised pseudo-counts, replace=TRUE; Chao1 on rounded normalised counts not meaningful.
3 MAJOR alpha "10 factors" = raw p; FDR on both indices -> 6 (BMI, smoking, antibiotics, digestive, CRC, cancer). Adenoma/HTA/alcohol q=0.076, Helicobacter Chao q=0.129. Urbanization, diet FDR-sig for Shannon but not mentioned.
4 MAJOR beta: 21 at raw p, 17 at FDR. Menarche, sedentary, cancer, rhinitis not FDR-sig; CVD p=0.346 listed; IBD omitted; diabetes listed twice; rhinitis p=0.046 contradicts "all p<0.04"; R2 medication 0.0067, diet 0.0052 correct.
5 MAJOR alpha regressions keep only coefficient[2] for multi-level factors (medication: non-antibiotic vs none p=0.98, antibiotic contrast p<1e-9 discarded).
6 heatmap coefficients divided by max abs across differently-scaled predictors -> not comparable.
7 MAJOR Table 1 rows from 1300 set (medication 891/231/178, probiotics, rhinitis, asthma, respiratory, HRT, BC, province, cancer 137 vs 133, obese/overweight). Text digestive 30% (25.7%), autoimmune 11% (8.3%); "Other¿?" row = any autoimmune 107.
8 PERMANOVA via vegan::adonis2 univariate 9999 perm, not RVAideMemoire.
9 ConQuR covariates age+sex only; batch associated with urbanization, med, studies, province; 1300 samples in ConQuR.
10 genome length: first genome per species from UHGG metadata (not necessarily representative) - unverifiable.
11 stripping GTDB _A/_B suffixes merges 110 lineages (4628->4518).
12 imputation VIM kNN k=3 on 1300, no microbiome; uses all columns incl IDs/dates; 4 diet scores hard-coded; NAs recoded to No.
13 hygiene: 1_metadata.R education off-by-one (fixed later); Cardiobascular var wrong in imputed rds (fixed in phyloseq creation).
Confirmed: most Table 1 numbers, age, diet median/IQR, etc.
