# GCATmb — Gut microbiome of the GCAT cohort

Analysis code for the gut microbiome sub-study of the GCAT | Genomes for Life cohort (Catalonia):
shotgun metagenomics of ~1,300 participants, covering taxonomic profiling, diversity, a "healthy microbiome"
reference, community clusters, functional profiling (HUMAnN 3) and a microbiome score.

> **Data are not included.** GCAT data are available under controlled access through the GCAT project.
> See [`DATA_AND_REPRODUCIBILITY.md`](DATA_AND_REPRODUCIBILITY.md).

## Repository structure

| Folder | Content |
|---|---|
| `0_metadata_preprocessing/` | Cleaning and harmonisation of participant metadata |
| `1_preprocessing/` | Read QC, depth, duplicates, Kraken2 post-processing, taxonomy (taxonomizr), tax_glom |
| `2_descriptive_analysis/` | Cohort description, geographic map |
| `3_taxonomy/` | Taxonomic composition |
| `4_diversity_analysis/` | Rarefaction / transformation, alpha and beta diversity |
| `5_healthy_mb/` | Definition and characterisation of a healthy-microbiome reference |
| `6_clusters/` | Community clustering (enterotype-like) |
| `7_humann3_functionality/` | HUMAnN 3: differential analysis of MetaCyc, GO and KEGG; GO–KEGG unification |
| `8_microbiome_score/` | Microbiome score |
| `GCATmb-cont/paper-revised/scripts/` | **Final scripts used for the revised manuscript** |
| `GCATmb-cont/networks/`, `reanalysis/`, `fixes/` | Co-abundance networks and post-review re-analyses |

## Running order

<!-- Edit to match the real order -->
1. `0_metadata_preprocessing/` → 2. `1_preprocessing/` → 3. `4_diversity_analysis/0_data_transformation/`
→ 4. analysis folders 2–8 → 5. `GCATmb-cont/paper-revised/scripts/` (figures and tables of the paper).

All scripts read input paths from `config.yml` / environment variable `GCATMB_DATA` (set it to your local data folder).

## Software

<!-- Fill in from sessionInfo() / conda env export -->
- Kraken2 + Bracken (database: ___ ), HUMAnN 3 (v___ , ChocoPhlAn ___ , UniRef90 ___ )
- R ___ : phyloseq, vegan, microbiome, taxonomizr, Maaslin2/ALDEx2/ANCOM-BC (whichever applies), ggplot2
- Python ___ (if applicable)

## Citation

<!-- Add the article once published -->

## Author

___ (bioinformatics & analysis), ___ group, ___ institute. Contact: ___
