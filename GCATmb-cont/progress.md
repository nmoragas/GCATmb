# Progress

## 2026-12-04
- Extracted manuscript text, set up plan.
- audit/01-02: lineage + exact reproduction of clusters (done).
- audit/03 k-selection/null/bootstrap (running, bg); audit/04 sensitivity (running, bg); audit/05 DMM sbatch job 232701.
- Agents: preprocessing/metadata/diversity review -> .tmp/agent_pre ; cluster downstream review -> .tmp/agent_clu
- 03 rerun with fixed label matching; 03b null stability; DMM job 232703 done; figures (07) and HTML report (08) built.

## 2026-12-04 gradients
- genus CLR (219 genera, 0.8% zeros); PCA PC1 14%, varimax RC1-5 33%; balances 22%, pairwise LR 24% (5 axes)
- RPCA = CLR axes (cancor 1.00/0.99); UMAP/t-SNE continuous, HDBSCAN 50% noise, ARI 0.15
- RC1-5 carry more exposure info than clusters (diet dAIC 81 vs 13)

## 2026-12-04 report2 items folded into report
- New §4.6 (two varimax-rotated species scores, same-df AIC vs clusters, f16_two_scores.png; report2 points refuted: depth, RDA, "no clusters").
- Issues table: taxonomy counts/phyla shift (Major); FDR per stratum, adonis2 p.adjust.m, butyrate producers highest in LD, LDA ordinal coding, Fig 6 double scaling, 1_taxonomy.Rmd N=1300, 1300-7 arithmetic.
- Claims table: taxonomy counts (Error), HD/SCFA (Partial). Bottom line + recommendations point to 2-score framework.

## 2026-12-04 fixes phase set B finished
- f04 alpha reviewed: Shannon FDR set BMI, alcohol, smoking, digestive, cancer, antibiotics, medication, diet; Chao1 smoking, adenoma, digestive, antibiotics, medication. Lost vs v6: HTA, Helicobacter, CRC.
- f06b genus LinDA: 200 genera; LD vs HD 119 higher HD / 47 higher LD; 16/20 named directions hold.
- f08 pathways LinDA: 450 tested; LD vs ID 177/45, HD vs ID 130/68, HD vs LD 94/61; inflation median 1.36x. Methanogenesis highest HD; PWY-1269/6147 highest ID.
- fixes/impact_report.html built.

## 2026-12-09 phase C (agy audit + reanalysis + causal direction)
- Agent launched: independent code review of paper-revised scripts -> .tmp/agyaudit/review.md
- reanalysis/01_build.R (linkage, Bristol/meds, baseline/FU), 03_history.R (EHR timing) done
- 02_patterns.R running (triangle t-ratio, archetypes); PC1 not a zero artefact (cancor 0.996 with prev>=90% species)
- 04_associations.R, 05_temporal.R written, pending 02
- D: 02c/02d axes (3 reproducible gradients), 04 associations, 05 timing (+contact-adjusted, negative controls), 06 pathways/non-defining species, 07 representation comparison, 08 figures/tables
- paper-v8 manuscript md/docx (+tracked vs agy 2D), HTML report built; committed

## 2026-12-09 Phase E
- 09_diet.R written and run (FFQ food groups, aMED, MEDAS, plant score, prudent/western patterns; Table 5, Table S9).
- Manuscript v8 amended: methods (FFQ, planned genetics/MR), results (habitual diet + Table 5), discussion, limitations, abstract; docx + report rebuilt.
- Genotype linkage blocked: need EGAN key, .bed access, imputed location.
- 2026-12-09: user decided to leave the genetic analysis out (low power, high effort to link codes). Planned MR section removed from manuscript.
- 2026-12-09: dimensionality analyses (02e-02g), Figure S1, Tables S10-S12, manuscript (option A + minimal 4th axis); interactive 3D view and octant evaluation (10_explore3d.R); octants not yet in manuscript (user to decide).
- 2026-12-09: manuscript made standalone (no references to earlier cluster/2-axis versions); Fig 1 redrawn data-driven (density, archetype test, eigen gap, replication, invariance); Table 3 (representation comparison) removed; tables renumbered (3 diet, 4 timing); S5/S6 restricted to G1-G3.

## 2026-12-10
- Exploration gallery (12_explore_figs, build_brush, standalone single-file), applied interpretation (V4c-e), marker genes (13_), fermentation/gas (V8), functional axes (14_), H score (15_).
- Manuscript v8 updated: abstract, methods (applied and functional interpretation), results (applied reading + Table 5; function: Figs 5-6), discussion (transit/colonisation/disturbance), supplementary figures S2-S7, tables S13-S15, refs 38-46; docx and report rebuilt (13 figures each).

## 2026-12-10 REDCap export (redcap/GCATMbEnquesta_DATA_LABELS_2026-12-10_1615.csv)
- 17_redcap_screen.R: screen of unused variables; kept smoking at sampling, FIT, DNA yield; oral health, pets, household, pre-analytics null/weak.
- 01_build.R reads the export (cig_now, fit_ngml, dna_conc, 29 stool-q food items/day, sq_predimed); 00_covars: smoking = status at sampling (smoking_bl kept), fit, dna_log.
- All fC/model C formulas: + dna_log (technical) + fit (stool block); 05 smoking time-since-quit puts post-baseline quitters in quit<10y.
- 09b_diet_stool.R: MEDAS(sq), PDI/hPDI/uPDI, UPF proxy, fermented, fibre-rich plant foods -> Tables S16-S17.
- Reran 04,05,09,09b,02e,07,10,11,12,14,15,08,08b,16 (02e needs LD_LIBRARY_PATH=/share/apps/compilers/gcc/10.5.0/lib64). Manuscript v8 numbers updated, docx (system python3: lxml) and report rebuilt.

## 2026-12-11 H score: microbiome and function
- 18_H_microbiome.R: health signal on H vs D=(G1+G3)/sqrt2 and G2 (12/15 signals mainly on H; Bristol on D); composition, genus CLR, ecological groups, MetaCyc pathways (+ unmapped-share sensitivity), KO diversity, marker genes along H. Figures V10a-e; gallery section 10.
- 19_CAG170_signature.R: external check of da Silva 2026 CAG-170 signature (species, family balance, HMP2-style dysbiosis, co-abundance, B12 genes); V11, gallery section 11.
- 21_bimodal_genera.R: 19 bimodal genera (presence/absence vs two-level), carrier states vs gradients/host, Dialister-Phascolarctobacterium exclusion; V12, gallery section 12.

## 2026-12-11 Co-abundance networks (networks/)
- 00-04: networks at phylum..species (filter mean >= 0.05%, prev >= 50%); marginal CLR r vs permutation-renormalisation null + |r| >= 0.2 + bootstrap; direct = partial r from pseudo-inverse of full CLR covariance vs same null; Leiden communities, rewiring null, bootstrap stability; phylogenetic assortativity; cross-rank flows; interactive explorer + report.
- Communities beyond chance from order down (not class); genus communities = G1-/G1+H/G3+/G3- + butyrate producers; most negative edges indirect; Dialister-Phascolarctobacterium direct exclusion; positive edges phylogenetically assortative.
- Gotchas: CLR partials need the full composition (else near-singular, null pcor ~ -0.9); species within-genus edges partly Bracken read-splitting; ggalluvial geom_flow(colour = NA) draws nothing here.
- 2026-12-11 (b): networks coloured by G1-G3/H and 19 host/lifestyle/diet/gut factors (03_factors.R: partial r adj. age+sex, taxa and community scores; 04_factor_figures.R: N8-N10 with community hulls); shared community-aware layout saved in 01; interactive explorer rewritten (05_interactive.R: colour by community/phylum/dimension/factor, hulls, community x variable heatmap); scripts renumbered 03->05, 04->06.
- Findings: Bristol strongest factor (C1/C4 looser vs C2/C3); antibiotics, smoking, PPI, FIT, BMI towards C1/C3, away from C2/C5; fibre/MEDAS/prudent with C5/C2.
- 2026-12-11 (c): communities aligned to genus C1-C5 across ranks (species subdivisions C1a-c/C4a-e, coarse merges C1+4/C2+5/C3+4, N# unmatched; cmap in 01 rds); layouts seeded from genus positions + Procrustes so all ranks share orientation; figures, factors, interactive and report use aligned labels/colours.
- 2026-12-12: co-abundance heatmap for the gradients paper (reanalysis/22_coabundance_heatmap.R, V13, gallery section 13, out/22_coabundance_groups.csv); network-shape analysis kept in networks/ for a separate paper
- 2026-12-12: G2 = Prevotella copri-complex group, not Prevotella (P. rara loads on G3); origin/urbanisation/early life/SES/household vs G2 (23_G2_prevotella_origin.R, V14, gallery 14); IDESCAT municipal population
- 2026-12-12: Prevotella genomes (UHGG ANI + bac120 tree): G2 = P. copri complex + sister clades; P. rara branch -> G3 (24_*, V15, gallery 15). Genetic ancestry pending: SNP .bed not mounted, EGAN->MIC map missing
- 2026-12-12: exploration gallery now also holds the manuscript (part A: Results + figures/tables, Methods collapsed, overview of placement; generated by paper-v8/scripts/build_gallery_paper.py) and the candidates (part B)
