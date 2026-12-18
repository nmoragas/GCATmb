# Task plan: audit of GCATmb descriptive manuscript (v6)

## Goal
1. Check that code/pipeline used is correct (and matches Methods).
2. Check that data support the claims in Manuscript_descriptive_v6.docx.
3. Assess robustness of the 3 microbiome clusters (main claim).
Deliverable: HTML report with findings, robustness analyses, figures.

## Sources
- Manuscript: /mnt/nas-0/hydra/ubs/shared/projects/microbiome/GCATmb/article/1_descriptive/ (v6 docx, Tables xlsx, pptx) -> text in .tmp/ms/ms_v6.txt
- Code+data (read-only): /mnt/nas-0/hydra/ubs/shared/projects/microbiome/GCATmb/{0..8}_*  (dn/ = local copy of June 10)
- Working: analysis scripts in audit/, outputs in audit/out, scratch in .tmp

## Phases
1. [complete] Inventory code per step, map manuscript claims -> script/output
2. [complete] Code review per step (metadata/imputation, preprocessing/BEC/normalization, filtering/CLR, diversity, clustering, ANCOMBC, association models, HUMAnN, GMHI/scores)
3. [complete] Reproduce key numbers (N, Table 1/2, cluster sizes, ORs)
4. [complete] Cluster robustness: k selection indices (silhouette, gap, CH, prediction strength), bootstrap/subsample stability (Jaccard, ARI), alternative methods (PAM, DMM, hierarchical), distance/filter/BEC/adjustment sensitivity, continuum vs discrete (dip, PCA density)
5. [complete] HTML report + summary
6. [complete] Alternative groupings (user request 2): clusterability (SigClust/dip/M3C) done; DMM on counts running (232705); enterosignatures done; continuous scores vs covariates done
7. [complete] Explicable gradients (user request 3), genus-level compositional:
   a. Aitchison PCA (CLR) baseline; varimax-rotated PCs
   b. principal balances (coda.base) and greedy pairwise log-ratios (Greenacre criterion)
   c. robust Aitchison PCA (gemelli RPCA, rclr without imputation) as zero-handling sensitivity
   d. UMAP/t-SNE (visual only; HDBSCAN on UMAP to test for islands)
   e. compare: variance captured, taxa per axis, covariate associations, info about exposures
8. [complete] Report section 4 extended (DMM included) + rebuild HTML

## Decisions
- Never write into shared folder; all outputs in project.
- R from conda env 'vm'; extra libs into .tmp/Rlib if needed.

## Errors
| Error | Attempt | Resolution |
|---|---|---|
| pandoc missing | 1 | stdlib python docx extractor |
| module not found in sbatch job | 1 | absolute Rscript path |
| M3C fails on non-syntactic sample names | 1 | rename columns S1..Sn |
| Rcpp GLIBCXX in Slurm | 1 | export gcc 10.5 LD_LIBRARY_PATH in job |
| ~/.Rprofile resets .libPaths | 1 | R_PROFILE_USER=/dev/null + R_LIBS |
| gemelli: iow build needs numpy | 1 | tool.uv.extra-build-dependencies |
| bootstrap label matching used permutation not inverse (Jaccard/stability wrong; ARI ok) | 1 | order(p) inverse |

## Next Step
Phase 7 analyses (audit/15_gradients.R, 15b_rpca.py), then phase 8.
Previous: Done. Report: audit/GCATmb_audit_report.html. Possible next: rerun HUMAnN DA correctly; continuous-gradient analyses; supplementary robustness figure for manuscript.

---
# Phase set B: fix errors and assess impact on paper (user request 2026-12-04)

## Goal
Re-implement every flagged step correctly (in `fixes/`, never touching the shared folder), regenerate the affected
tables/figures, and produce `fixes/impact_report.html` mapping each manuscript item -> status
(unchanged / numbers change / conclusion changes / drop / new) with old vs new values.

## Phases
9.  [complete] Plan (this file + fixes/plan.html); install ANCOMBC in .tmp/Rlib
10. [complete] Descriptives: f01 Table 1 (N=1292), f02 Table 2 (labels, BMI, PA medians, FDR), f03 taxonomy counts/phyla/real reads (Fig 2A, Supp Fig 2B, text)
11. [complete] Diversity: f04 alpha (rarefy integer ConQuR counts w/o replacement; Shannon/richness/Chao1; age+sex adjusted, global F, single FDR) -> Fig 3A, Supp T2, Fig 4A-B; f05 beta (single FDR, correct list, Aitchison labels) -> Fig 3B, Supp T3
12. [complete] Clusters: f06 species ANCOMBC relabel (Supp T4-6), genus DA + relative-abundance heatmap (Fig 4D); f07 ORs/multinomial/LDA (Fig 5, Supp T7-8), drop circular PERMANOVA (Fig 4C)
13. [complete] Function: f08 HUMAnN unstratified-only rerun (Slurm) -> Fig 6, Supp T9, text
14. [complete] New: f09 two-score association analysis (proposed main table/figure) + supplementary robustness figure
15. [complete] f10 GMHI/unhealthy-score checks; impact report HTML; commit

## Decisions (B)
- Mirror the authors' code and covariates; change only what the error requires, so differences are attributable.
- Outputs: fixes/out (xlsx/tsv/rds), fixes/fig (png); scripts fixes/fNN_*.R.
- Integer counts for rarefaction/Chao1: ConQuR-corrected Bracken counts (0.2_taxa_corrected_0.rds), lineages collapsed as in phyloseq.

## Status (B) 2026-12-04
All phases complete. ANCOMBC not installable (clarabel needs Rust) -> genus (f06b) and pathway (f08) DA rerun with LinDA.
Report: fixes/impact_report.html (generator fixes/mk_impact.py).

---
# Phase set C: audit agy's 2D-spectrum revision + own reanalysis + causal direction (user request 2026-12-09)

## Goal
1. Audit paper-revised/ (agy): code + claims; agree or propose an alternative.
2. Population microbiome patterns: is "3 clusters" justified? alternative interpretation.
3. Explain patterns with epi data.
4. Direction of causality from cross-sectional data: use dated EHR history (epi/GCAT_EpiMb_Freeze_2025/EHR, ICD9/10 with dates),
   baseline 2014-17 / FU 2018 exposures vs stool date; propose other designs (MR with GCAT genotypes, resampling, causal discovery).
Deliverables: reanalysis/ (scripts, out, fig), HTML report, manuscript draft (md/docx).

## Phases
C1. [complete] Audit agy scripts (independent agent) + check key claims myself (RDA, Dim1 = zero/richness artifact?, LinDA circularity, G-comp/E-values, Shapley domains, PPI audit)
C2. [complete] Data build: link sample <-> id_icobiobanc <-> entity_id <-> MIC id; fecal_date; EHR history timing; baseline/FU exposures
C3. [complete] (superseded by D1) Patterns: triangle/archetype hypothesis (ParTI t-ratio vs null), archetype weights vs k-means, Bact2-like pole, robustness (genus, filters)
C4. [complete] (as D3) Epi explanation of patterns (archetype log-ratios / axes), Bristol as mediator vs confounder
C5. [complete] (as D4) Temporal/causal: EHR prior events (time since dx, dose-response with duration), incident-after-sampling, exposure change baseline->stool, antibiotic recency; proposals (MR, resampling, tiered causal discovery)
C6. [complete] (as D5) HTML report + manuscript draft; commit

## Decisions (C)
- Work in reanalysis/; never write to shared folder; R 4.5.1 at /share/apps/common/R/4.5.1 with R_LIBS=.tmp/Rlib, R_PROFILE_USER=/dev/null
- agy metadata file (GCATmb-2/.../metadata_redcap_enriched_1292.csv) no longer exists -> rebuild covariates from epi/ + phyloseq sample_data

## Next Step
C1 + C2 in parallel.

## Phase set D (user request 2026-12-09 b): robust patterns + explainability, regenerate tables/figs, amend manuscript
Output folder: paper-v8/ (agy's paper-revised/ untouched). Scripts reanalysis/NN_*.R, tables paper-v8/tables, figures paper-v8/figures.
D1. [complete] triangle/archetypes rejected (02); 3 reproducible axes (02c split-half); axes defined + robustness (02d)
D2. [complete] Characterisation without circularity: species loadings + bootstrap stability (descriptive, no p), pathways (HUMAnN, not used to build axes) LinDA vs coordinates, + rare species not in the 502
D3. [complete] Explainability: nested models A/B/C (+log depth), HC3, global FDR, block unique R2 with bootstrap CI and permutation null, splines diet/PA; Bristol & BMI as possible mediators (report with/without)
D4. [complete] Temporal/direction (05) + proposals
D5. [complete] Figures + tables (06), manuscript amend (methods/results/discussion) md + docx, HTML report, commit

## Status (D) 2026-12-09
All phases complete. Deliverables: paper-v8/Manuscript_v8_three_gradients.{md,docx}, _TRACKED_vs_2D.docx, Report_v8_three_gradients.html,
figures Fig1-4, tables 1-4 + S1-S8, audit_of_2D_revision_review.md. Builders: paper-v8/scripts/build_docx.py, build_report.py.
Errors (D): varimax()$rotation -> $rotmat; raw depth ids carry B/C suffix; md table cells with escaped pipes break docx parser -> reworded;
"rm -rf *" blocked by safety check -> unzip into new dir.
Possible next: EHR refresh + dispensing data request; MR with GCAT genotypes; repeat sampling design.

## Phase E: FFQ diet + genetics (request 3)
- E1 FFQ diet determinants: complete (09_diet.R, Table 5, S9, manuscript).
- E2 Genotype linkage: dropped by user decision (2026-12-09): effort to find ID keys and missing data not worth the low power.
- E3 Candidate loci / MR: dropped; only a one-line future-direction mention remains in the Discussion.

## Phase I: exploration visualisations (complete, 2026-12-09)
- 12_explore_figs.R: V1 trajectories, V2 effect vectors, V3 GAM surfaces, V4 composition/response curves, V6 RDA + varpart (genus CLR)
- build_brush.py: linked brushing; paper-v8/explore/index.html gallery
- Errors: GAM formula with S[ok, a] broke predict() -> plain data.frame columns; 95% ellipses hid vectors -> 1-SE ellipses
- Pending user: choose figures for the paper

## Phase K: G2 / Prevotella origin, genomes and genetic ancestry (2026-12-12)
- [x] Co-abundance heatmap for the paper (22_, V13, gallery 13); network analysis kept in networks/ for a separate paper
- [x] Prevotella species, origin, urbanisation (IDESCAT municipal population), early life, SES, household/pets vs G2 (23_, V14, gallery 14)
- [x] Prevotella genomes: UHGG ANI + bac120 tree; G2 = P. copri complex + sister clades, P. rara branch -> G3 (24_, V15, gallery 15)
- [ ] **PENDING (blocked): genetic ancestry PCs vs G2, carriage, dominant Prevotella species**
  - Blocker 1: `epi/SNP/GCATCoreSpain_V1.bed` -> /mnt/nas-0/typhon/data/GCAT/SNP not mounted; `ro` line added to .paths.local.conf (approve at relaunch)
  - Blocker 2: .fam IDs are EGA accessions (EGAN...); no EGAN -> GCAT entity_id / MIC map in epi/. User does not have it (2026-12-12): must be requested from GCAT data managers
  - When unblocked: plink 1.90b (`module load apps/plink/1.90b`, 2.00a also available), LD-pruned PCA on all 4,988 genotyped,
    PCs vs G2 / carriage / dominant species (models A/B of 23_), check whether ancestry explains the non-monotonic origin result
