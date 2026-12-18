# Data and reproducibility

This repository contains **code only**. To reproduce the analyses you need the inputs below.
Fill in every `___` before leaving the project — this is the part that is hardest to recover later.

## 1. Raw data

| Item | Value |
|---|---|
| Sequencing provider | BGI (protocol: `data/BGI_lab_protocol`, not included) |
| Batches | 1st delivery 2024-02-19; 2nd delivery 2024-04-15 |
| Number of samples (raw / after QC) | ___ / ~1,300 |
| Platform, read length, paired/single | ___ |
| Original location on the cluster | `/mnt/typhon/data/GCAT/` → ___ (subfolder) |
| Archived copy (if any) | ___ |
| Access procedure for external users | GCAT data access committee — ___ (URL / contact) |

## 2. Metadata

| Item | Value |
|---|---|
| Source | GCAT questionnaires / REDCap export of ___ (date) |
| Key variables used | age, sex, BMI, province, smoking, diet, medication, ___ |
| Sample ID ↔ participant ID linkage file | ___ (location; **never** in the repo) |

## 3. Reference databases (exact versions)

| Database | Version / date | Location |
|---|---|---|
| Kraken2 / Bracken DB | ___ | ___ |
| Host (human) reference for decontamination | ___ | ___ |
| HUMAnN 3: ChocoPhlAn / UniRef90 | ___ | ___ |
| HUMAnN utility mapping | `full_mapping_v201901b` | ___ |
| NCBI taxonomy (taxonomizr `accessionTaxa.sql`) | ___ | ___ |

## 4. Key intermediate files (to restart without reprocessing raw reads)

| File | Produced by | Location |
|---|---|---|
| Taxonomic count table (post-Kraken, tax_glom) | `1_preprocessing/6_post_kraken/` | ___ |
| phyloseq object (raw / rarefied) | `4_diversity_analysis/0_data_transformation/` | ___ |
| `GCATmb_1300_genefamilies_cpm_go_named_estrat.tsv` | HUMAnN 3 | `7_humann3_functionality/` |
| `GCATmb_1300_genefamilies_cpm_ko_named_orth_estrat.tsv` | HUMAnN 3 | `7_humann3_functionality/` |
| Final cluster assignment per sample | `6_clusters/` | ___ |
| Microbiome score per sample | `8_microbiome_score/` | ___ |

## 5. Parameters worth recording

- Read filtering / host removal thresholds: ___
- Prevalence / abundance filters for taxa: ___
- Rarefaction depth: ___ (seed: ___)
- Clustering method, distance and chosen k: ___
- Differential-abundance method, covariates and FDR cut-off: ___

## 6. Environment

- Cluster + scheduler: ___
- Conda env / `renv.lock` / `sessionInfo()` saved as: ___
