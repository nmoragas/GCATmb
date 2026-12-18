#!/bin/bash
#SBATCH --job-name=rerefrec           # Nom del treball
#SBATCH --mem=350G                 # Mem?ria sol?licitada (150 GB)
#SBATCH --cpus-per-task=3
#SBATCH --output=log_ps_rarefied_species_BEC.txt         # Fitxer de sortida
#SBATCH --error=log_ps_rarefied_species_BEC.txt           # Redirigeix els errors al mateix fitxer que la sortida
#SBATCH --chdir=.                  # Executar el treball al directori actual

module load apps/R/4.5.1
Rscript /mnt/hydra/ubs/shared/projects/microbiome/GCATmb/4_diversity_analysis/0_data_transformation/0_rarefaction/GCAT_rarefied_ps_specie.R